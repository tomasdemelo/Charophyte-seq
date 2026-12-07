#!/usr/bin/env Rscript
# Unit tests for scripts/helpers.R
.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
.hp <- c(file.path(.sd, "..", "scripts", "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
source(.hp[file.exists(.hp)][1L])

assert_eq <- function(a, b, m) if (!identical(a, b)) stop("FAIL: ", m, call. = FALSE)
assert_true <- function(cond, m) if (!isTRUE(cond)) stop("FAIL: ", m, call. = FALSE)

tmp <- tempfile("helpers_test "); dir.create(tmp, recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

assert_eq(NULL %||% 0L, 0L, "%||%")
assert_eq("" %nz% "x", "x", "%nz%")
assert_true(dir.exists(file.path(get_repo_root(), "references")), "get_repo_root")

o <- parse_cli(c("decontam", "-i", "in.fq", "-o", "out", "--min-id=0.3", "--no-diamond", "--org-bams", "a.bam,b.bam", "c.bam"),
               aliases = c(i = "input", o = "outdir"), bool_flags = "no-diamond", multi_flags = "org-bams", has_subcmd = TRUE)
assert_eq(o$cmd, "decontam", "cli subcmd")
assert_eq(o$input, "in.fq", "cli short alias")
assert_eq(o$min_id, "0.3", "cli =")
assert_eq(o$no_diamond, TRUE, "cli bool")
assert_eq(o$org_bams, c("a.bam", "b.bam", "c.bam"), "cli multi")

sp <- file.path(tmp, "my space dir"); dir.create(sp)
sf <- file.path(sp, "hello.txt"); writeLines("ok", sf)
assert_eq(run_cmd("cat", sf, stdout = TRUE), "ok", "run_cmd spaces")

fa <- file.path(tmp, "t.fa")
write_fasta_record("c1 desc", "ATGC", fa)
write_fasta_record("c2", "GGGG", fa, append = TRUE)
lg <- read_fasta_lens_gc(fa)
assert_eq(lg$contig_id, c("c1", "c2"), "fasta ids")
assert_eq(lg$gc_bases, c(2L, 4L), "fasta gc")

fq_in <- file.path(tmp, "in.fq.gz"); fq_keep <- file.path(tmp, "keep.fq"); fq_drop <- file.path(tmp, "drop.fq.gz")
con <- gzfile(fq_in, "wt"); writeLines(c("@r1 x", "AAAA", "+", "IIII", "@r2", "GGGGGG", "+", "IIIIII"), con); close(con)
s1 <- stream_filter_fastq(fq_in, fq_keep, "r1")
s2 <- stream_filter_fastq(fq_in, fq_drop, "r1", invert = TRUE)
assert_eq(s1$kept_reads, 1, "fastq keep")
assert_eq(s2$kept_bases, 6, "fastq invert")

paf <- file.path(tmp, "a.paf")
writeLines(c(
  paste(c("r1", 100, 0, 50, "+", "ctg", 500, 0, 50, 45, 50, 60, "tp:A:P"), collapse = "\t"),
  paste(c("r1", 100, 30, 80, "+", "ctg", 500, 0, 50, 45, 50, 60, "tp:A:P"), collapse = "\t"),
  paste(c("r2", 100, 0, 90, "+", "contam|meta|1", 500, 0, 90, 88, 90, 60, "tp:A:P"), collapse = "\t"),
  paste(c("r3", 100, 0, 90, "+", "ctg", 500, 0, 90, 88, 90, 60, "tp:A:S"), collapse = "\t")
), paf)
p_dt <- filter_paf_coverage(paf, 0.5, 0.8, primary_only = TRUE, exclude_target_re = "^contam\\|meta\\|")
assert_eq(p_dt$id, "r1", "paf filter")
assert_eq(p_dt$covered_bp, 80L, "paf union")
assert_eq(merge_intervals_span(c(0, 20, 60), c(30, 50, 80)), 70L, "merge_intervals_span")
assert_eq(compute_seq_stats(c(100, 200, 300, 400))$n50, 300, "compute_seq_stats")

td <- file.path(tmp, "td"); dir.create(td)
writeLines(c("1\t|\t1\t|\tno rank\t|", "2\t|\t131567\t|\tsuperkingdom\t|", "2759\t|\t131567\t|\tsuperkingdom\t|", "33090\t|\t2759\t|\tkingdom\t|", "3136\t|\t33090\t|\tspecies\t|", "562\t|\t2\t|\tspecies\t|"), file.path(td, "nodes.dmp"))
writeLines("99\t|\t3136\t|", file.path(td, "merged.dmp"))
tl <- build_tax_side_lookup(c(3136L, 99L, 562L), td)
assert_eq(tl[taxid == 99L, side], "plant", "tax lookup merged")
assert_eq(tl[taxid == 562L, side], "nonplant", "tax lookup bacteria")

cat("ALL helpers.R TESTS PASSED\n")
