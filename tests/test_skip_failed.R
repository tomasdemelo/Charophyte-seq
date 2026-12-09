#!/usr/bin/env Rscript
# Tests: a failed barcode is skipped and logged, the rest go on. Tools are stubbed.
.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
repo <- normalizePath(file.path(.sd, ".."))
assert_true <- function(cond, m) if (!isTRUE(cond)) stop("FAIL: ", m, call. = FALSE)
tmp <- tempfile("skipfail"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
read1 <- c("@r1", strrep("A", 50), "+", strrep("I", 50))

# --- 02_pipeline.R: barcode05 fails in Flye, barcode01/02 assemble ---
raw <- file.path(tmp, "fastq_pass")
for (bc in c("barcode01", "barcode02", "barcode05")) {
  dir.create(file.path(raw, bc), recursive = TRUE)
  con <- gzfile(file.path(raw, bc, "a.fastq.gz"), "w"); writeLines(read1, con); close(con)
}
env <- new.env(); sys.source(file.path(repo, "scripts", "02_pipeline.R"), envir = env, chdir = FALSE)
env$check_tools <- function(...) invisible(TRUE)
env$run_shell <- function(cmd, ...) {
  if (grepl("cutadapt", cmd)) { dst <- sub("^.* > '?([^']+)'?$", "\\1", cmd); writeLines(read1, dst); return(invisible(0L)) }
  if (system(cmd) != 0L) stop("shell failed: ", cmd); invisible(0L)
}
real_run_cmd <- get("run_cmd", envir = env)
env$run_cmd <- local({ real_run_cmd <- real_run_cmd; function(cmd, args = character(), ...) {
  if (cmd == "cksum") return("1 2 dcs")
  if (cmd == "flye") { od <- args[which(args == "--out-dir") + 1L]
    if (grepl("barcode05", od)) stop("flye: No disjointigs were assembled")
    dir.create(od, recursive = TRUE, showWarnings = FALSE); writeLines(c(">contig_1", strrep("A", 50)), file.path(od, "assembly.fasta")); return(invisible(0L)) }
  real_run_cmd(cmd, args, ...)
} })
out <- file.path(tmp, "out")
ok <- env$cmd_assemble(list(input = raw, outdir = out, mode = "barcoded", cutoff = "10", polisher = "none", threads = "1"))
assert_true(identical(sort(ok), c("barcode01", "barcode02")), "good barcodes returned")
assert_true(identical(sort(readLines(file.path(out, "assembly_output", ".last_samples"))), c("barcode01", "barcode02")), ".last_samples lists only good barcodes")
ff <- read.delim(file.path(out, "assembly_output", "failed_samples.tsv"))
assert_true(identical(ff$sample, "barcode05") && grepl("disjointigs", ff$reason), "failed_samples.tsv has barcode05 and reason")
assert_true(all(file.exists(file.path(out, "assembly_output", c("barcode01", "barcode02"), "polished_assembly.fasta"))), "good barcodes polished")

# All barcodes fail: still stops
env$run_cmd <- local({ real_run_cmd <- real_run_cmd; function(cmd, args = character(), ...) if (cmd == "cksum") "1 2 dcs" else if (cmd == "flye") stop("flye broke") else real_run_cmd(cmd, args, ...) })
e <- tryCatch({ env$cmd_assemble(list(input = raw, outdir = file.path(tmp, "out_all"), mode = "barcoded", cutoff = "10", polisher = "none", threads = "1")); "" }, error = conditionMessage)
assert_true(grepl("failed for all samples", e), "stops when every barcode fails")
cat("All assembly skip tests passed.\n")

# --- 03_organelles.R compare: barcode05 fails, others make consensus ---
owd <- setwd(repo); env3 <- new.env(); sys.source(file.path(repo, "scripts", "03_organelles.R"), envir = env3, chdir = FALSE); setwd(owd)
env3$check_tools <- function(...) invisible(TRUE)
env3$prepare_org_refs <- function(...) list(org_fa = "ref.fa", mito_seq = "AAAA", chloro_seq = "CCCC")
env3$filter_paf_coverage <- function(...) data.frame(id = "r1")
env3$stream_filter_fastq <- function(src, dst, ids, ...) writeLines(read1, dst)
env3$run_cmd <- function(cmd, args = character(), stdout = FALSE, ...) { if (cmd == "mafft") file.copy(args[length(args)], stdout, overwrite = TRUE); invisible(0L) }
env3$run_shell <- function(cmd, ...) {
  d <- dirname(sub("^.* > '?([^']+consensus\\.fa)'?$", "\\1", cmd))
  if (grepl("barcode05", cmd)) { writeLines(">partial", file.path(d, "consensus.fa")); stop("medaka: no reads") }
  writeLines(c(sprintf(">mito_x_%s", basename(d)), "AAAA", sprintf(">chloro_x_%s", basename(d)), "CCCC"), file.path(d, "consensus.fa")); writeLines(sprintf("%s\tmito\t50.0", basename(d)), file.path(d, "mean_depth.tsv")); invisible(0L)
}
cl <- file.path(tmp, "Clean")
for (bc in c("barcode01", "barcode02", "barcode05")) { dir.create(file.path(cl, bc), recursive = TRUE); writeLines(read1, file.path(cl, bc, paste0(bc, "_combined.fastq"))) }
oc <- file.path(tmp, "oc")
env3$stage1_consensus(cl, oc, "m.fa", "c.fa", 5, 20, 1)
assert_true(!file.exists(file.path(oc, "barcode05", "consensus.fa")), "partial consensus removed")
fb <- readLines(file.path(oc, "failed_barcodes.tsv"))
assert_true(length(fb) == 1L && startsWith(fb, "barcode05\t"), "failed_barcodes.tsv has barcode05")
al <- readLines(file.path(oc, "mito_all.fa"))
assert_true(sum(startsWith(al, ">")) == 3L && !any(grepl("barcode05", al)), "alignment has reference + 2 good barcodes")
cat("All organelle compare skip tests passed.\n")

# --- run_all.R: per-barcode step fails, run still finishes with summary ---
o <- file.path(tmp, "ra"); dir.create(file.path(o, "assembly_output"), recursive = TRUE)
writeLines(c("barcode01", "barcode05"), file.path(o, "assembly_output", ".last_samples"))
writeLines(c("sample\treason", "barcode09\tflye failed"), file.path(o, "assembly_output", "failed_samples.tsv"))
cfgf <- file.path(tmp, "cfg.R")
writeLines("CONFIG <- modifyList(CONFIG, list(setup_db = FALSE, run_core_pipeline = FALSE, run_organelle_150x = TRUE, run_organelle_compare = FALSE, run_genome_size = FALSE, run_nuclear_bins = FALSE, no_diamond = TRUE))", cfgf)
# Use this R, not a conda R put first on PATH by the sourced scripts
res <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(file.path(repo, "run_all.R"), "--config", cfgf, "-i", raw, "-o", o, "-m", "barcoded")), stdout = TRUE, stderr = TRUE))
st <- attr(res, "status"); if (is.null(st)) st <- 0L
assert_true(st == 0L, paste("run_all exits 0 after skips; got", st, paste(tail(res, 5), collapse = "\n")))
assert_true(any(grepl("organelle_150x:barcode01", res)) && any(grepl("organelle_150x:barcode05", res)), "both barcodes attempted")
assert_true(any(grepl("some barcodes were skipped", res)) && any(grepl("failed_samples.tsv", res)), "summary lists skips and failed file")
assert_true(any(grepl("run_all.R finished", res)), "run_all finishes")
cat("All run_all skip tests passed.\n")
