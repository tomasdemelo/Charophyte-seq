#!/usr/bin/env Rscript
# Tests for --outputs lean|full and the tidy step. Needs only gzip, grep and cut.
.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
repo <- normalizePath(file.path(.sd, ".."))
assert_true <- function(cond, m) if (!isTRUE(cond)) stop("FAIL: ", m, call. = FALSE)
rs <- function(args) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),  # this R, not one put on PATH by prepend_conda_path
                                                   shQuote(args), stdout = TRUE, stderr = TRUE))
has <- function(out, pat) any(grepl(pat, out, fixed = TRUE))
gz_lines <- function(p) { con <- gzfile(p, "rt"); on.exit(close(con)); readLines(con) }
pl <- file.path(repo, "scripts", "02_pipeline.R"); ra <- file.path(repo, "run_all.R")
env <- new.env(); sys.source(pl, envir = env, chdir = FALSE)
tmp <- tempfile("lean"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
mode_as <- function(m) Sys.setenv(CHAROPHYTE_OUTPUTS = m, CHAROPHYTE_MANIFEST = file.path(tmp, paste0("manifest_", m, ".tsv")))

# 1. Mode parsing and path pick
Sys.unsetenv("CHAROPHYTE_OUTPUTS")
assert_true(output_mode() == "lean", "default is lean")
assert_true(output_mode("FULL") == "full", "mode is case-insensitive")
assert_true(inherits(try(output_mode("small"), silent = TRUE), "try-error"), "bad mode stops")
fq <- file.path(tmp, "x.fastq"); writeLines("a", paste0(fq, ".gz"))
assert_true(pick_fq(fq) == paste0(fq, ".gz"), "pick_fq uses .gz when plain is missing")
writeLines("a", fq); assert_true(pick_fq(fq) == fq, "pick_fq prefers the plain file")

# 2. lean_remove logs size and md5, dry run keeps the file
f <- file.path(tmp, "big.txt"); writeLines(rep("ACGT", 100), f); m5 <- unname(tools::md5sum(f)); mf <- file.path(tmp, "m.tsv")
invisible(capture.output(lean_remove(f, "note", mf, dry_run = TRUE))); assert_true(file.exists(f) && !file.exists(mf), "dry run changes nothing")
lean_remove(f, "note", mf); man <- read.delim(mf, colClasses = "character")
assert_true(!file.exists(f) && nrow(man) == 1L && man$md5 == m5 && man$action == "removed" && man$bytes == "500", "removal logged with md5 and bytes")

# 3. decontam_select: lean skips core, other outputs identical
rd <- file.path(tmp, "reads.fq"); writeLines(c("@r1", "AATTAATT", "+", "IIIIIIII", "@r2", "GGCCGGCC", "+", "IIIIIIII", "@r3", "ACGTACGT", "+", "IIIIIIII"), rd)
qf <- file.path(tmp, "q.fa"); writeLines(c(">r1", "AATTAATT", ">r2", "GGCCGGCC"), qf); og <- file.path(tmp, "org.ids"); writeLines("r3", og)
sel <- function(m, core) { d <- file.path(tmp, paste0("sel_", m)); dir.create(d); p <- function(x) file.path(d, x)
  capture.output(env$decontam_select(rd, qf, file.path(tmp, "none.tsv.gz"), og, p("l.tsv.gz"), if (core) p("core.fq") else "", p("ext.fq"), p("sum.txt"), p("rem.fq.gz")))
  list(ext = readLines(p("ext.fq")), rem = gz_lines(p("rem.fq.gz")), lab = gz_lines(p("l.tsv.gz")), core = file.exists(p("core.fq"))) }
sf <- sel("full", TRUE); sl <- sel("lean", FALSE)
assert_true(sf$core && !sl$core, "core written only when asked")
assert_true(identical(sf$ext, sl$ext) && identical(sf$rem, sl$rem) && identical(sf$lab, sl$lab), "extended, remaining and labels unchanged")
assert_true(identical(sf$ext[c(1L, 5L)], c("@r1", "@r3")), "extended = low-GC no-hit + organelle")

# 4. Read partition: lean gzips host FASTAs, keeps nuclear_mapped as ids, drops remaining FASTA
pd <- file.path(tmp, "part"); dir.create(pd)
writeLines("c1", file.path(pd, "nuclear_clean_ids.txt")); writeLines("c2", file.path(pd, "organelle_ids.txt")); writeLines("c3", file.path(pd, "remaining_ids.txt"))
prf <- file.path(tmp, "p.fq"); writeLines(c("@a x=1", "AAAA", "+", "IIII", "@b", "CCCC", "+", "IIII", "@c", "GGGG", "+", "IIII", "@d", "TTTT", "+", "IIII"), prf)
env$check_tools <- function(...) invisible(TRUE)
env$scan_bam_primary <- function(bam, threads) if (bam == "co") data.table::data.table(qname = c("a", "b", "c"), rname = c("c1", "c2", "c3")) else data.table::data.table(qname = character(), rname = character())
part <- function(m) { mode_as(m); d <- file.path(tmp, paste0("out_", m)); dir.create(d); capture.output(env$extract_reads(prf, "co", "org", pd, d)); d }
df <- part("full"); dl <- part("lean")
assert_true(identical(readLines(file.path(df, "nuclear_all_reads.fasta")), gz_lines(file.path(dl, "nuclear_all_reads.fasta.gz"))), "nuclear_all same reads, gzipped")
assert_true(identical(readLines(file.path(df, "organelle_reads.fasta")), gz_lines(file.path(dl, "organelle_reads.fasta.gz"))), "organelle same reads, gzipped")
assert_true(identical(readLines(file.path(df, "nuclear_mapped_reads.fasta")), c(">a x=1", "AAAA")) && identical(gz_lines(file.path(dl, "nuclear_mapped_ids.txt.gz")), "a"), "nuclear_mapped kept as ids")
assert_true(file.exists(file.path(df, "remaining_reads.fasta")) && !file.exists(file.path(dl, "remaining_reads.fasta")), "lean drops remaining FASTA")
assert_true(identical(gz_lines(file.path(df, "remaining_reads.fastq.gz")), gz_lines(file.path(dl, "remaining_reads.fastq.gz"))), "remaining FASTQ unchanged")
tab <- function(d) head(readLines(file.path(d, "stage1_read_partition_summary.txt")), -1L)[-3L]  # drop path lines
assert_true(identical(tab(df), tab(dl)), "read summary numbers identical")
man <- read.delim(file.path(tmp, "manifest_lean.tsv"), colClasses = "character")
assert_true(all(c("nuclear_mapped_reads.fasta", "remaining_reads.fasta") %in% basename(man$path[man$action == "not_written"])), "skipped files logged")
Sys.unsetenv(c("CHAROPHYTE_OUTPUTS", "CHAROPHYTE_MANIFEST"))
cat("All lean output tests passed.\n")

# 5. tidy turns a full run into a lean one; every change logged
w <- file.path(tmp, "work"); mk <- function(p, x = "ACGT") { dir.create(dirname(file.path(w, p)), recursive = TRUE, showWarnings = FALSE); writeLines(x, file.path(w, p)) }
mk("Clean/barcode01/barcode01_combined.fastq", c("@q1", "ACGT", "+", "IIII")); mk("Clean/pooled/pooled_combined.fastq")
mk("Decontam/pooled/pooled.query.fa"); mk("Decontam/pooled/pooled_core.fastq"); mk("Decontam/pooled/pooled_extended.fastq")
a <- "assembly_output/pooled/"; mk(paste0(a, "long_reads.fastq.gz")); mk(paste0(a, "polished_assembly.fasta"))
mk(paste0(a, "flye_draft/assembly.fasta")); mk(paste0(a, "flye_draft/00-assembly/draft.fasta")); mk(paste0(a, "flye_draft/assembly_info.txt"))
mk(paste0(a, "medaka_polish/consensus.fasta")); mk(paste0(a, "medaka_polish/calls_to_draft.bam")); mk(paste0(a, "merged_assembly.fasta.map-ont.mmi"))
s <- "stage1_partition/"; mk(paste0(s, "nuclear_mapped_reads.fasta"), c(">r9 len=4", "ACGT", ">r10", "GG")); mk(paste0(s, "remaining_reads.fasta"))
mk(paste0(s, "remaining_reads.fastq.gz")); mk(paste0(s, "nuclear_clean.bam")); mk(paste0(s, "nuclear_clean.fasta"))
before <- sort(list.files(w, recursive = TRUE, all.files = TRUE))
o <- rs(c(pl, "tidy", "-o", w, "--dry-run"))
assert_true(identical(sort(list.files(w, recursive = TRUE, all.files = TRUE)), before) && has(o, "would remove"), "tidy --dry-run changes nothing")
q_md5 <- unname(tools::md5sum(file.path(w, "Decontam/pooled/pooled.query.fa")))
invisible(rs(c(pl, "tidy", "-o", w))); left <- list.files(w, recursive = TRUE)
gone <- c("Clean/pooled/pooled_combined.fastq", "Decontam/pooled/pooled.query.fa", "Decontam/pooled/pooled_core.fastq", paste0(a, "long_reads.fastq.gz"),
          paste0(a, "flye_draft/00-assembly/draft.fasta"), paste0(a, "medaka_polish/calls_to_draft.bam"), paste0(a, "merged_assembly.fasta.map-ont.mmi"),
          paste0(s, c("nuclear_mapped_reads.fasta", "remaining_reads.fasta", "nuclear_clean.bam")), "Clean/barcode01/barcode01_combined.fastq")
kept <- c("Decontam/pooled/pooled_extended.fastq", paste0(a, c("polished_assembly.fasta", "flye_draft/assembly.fasta", "flye_draft/assembly_info.txt", "medaka_polish/consensus.fasta")),
          paste0(s, c("remaining_reads.fastq.gz", "nuclear_clean.fasta", "nuclear_mapped_ids.txt.gz")), "Clean/barcode01/barcode01_combined.fastq.gz")
assert_true(!any(gone %in% left), paste("tidy removes:", paste(intersect(gone, left), collapse = ", ")))
assert_true(all(kept %in% left), paste("tidy keeps:", paste(setdiff(kept, left), collapse = ", ")))
assert_true(identical(gz_lines(file.path(w, "Clean/barcode01/barcode01_combined.fastq.gz")), c("@q1", "ACGT", "+", "IIII")), "Clean reads gzipped losslessly")
assert_true(identical(gz_lines(file.path(w, s, "nuclear_mapped_ids.txt.gz")), c("r9", "r10")), "nuclear_mapped ids saved before removal")
man <- read.delim(file.path(w, "lean_manifest.tsv"), colClasses = "character")
assert_true(man$md5[basename(man$path) == "pooled.query.fa"] == q_md5, "manifest md5 matches removed file")
assert_true(sum(man$action == "compressed") == 1L && sum(man$action == "removed") == 10L, "manifest counts")
cat("All tidy tests passed.\n")

# 6. run_all wiring
dl <- rs(c(ra, "-i", tmp, "-o", file.path(tmp, "o"), "-m", "pooled", "--no-diamond", "--dry-run"))
assert_true(has(dl, "'--outputs' 'lean'") && has(dl, "Final (tidy)"), "lean is default and tidies last")
df <- rs(c(ra, "-i", tmp, "-o", file.path(tmp, "o"), "-m", "pooled", "--no-diamond", "--dry-run", "--outputs", "full"))
assert_true(has(df, "'--outputs' 'full'") && !has(df, "Final (tidy)"), "full keeps everything")
assert_true(has(rs(c(ra, "-i", tmp, "-o", file.path(tmp, "o"), "--dry-run", "--outputs", "tiny")), "must be 'lean' or 'full'"), "bad --outputs stops")
cat("All run_all output-mode tests passed.\n")
