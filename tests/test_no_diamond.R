#!/usr/bin/env Rscript
# Tests for an empty DIAMOND hits file (--no-diamond or zero hits). No tools needed.
.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
repo <- normalizePath(file.path(.sd, ".."))
assert_true <- function(cond, m) if (!isTRUE(cond)) stop("FAIL: ", m, call. = FALSE)
gz_lines <- function(p) { con <- gzfile(p, "rt"); on.exit(close(con)); readLines(con) }
env <- new.env(); sys.source(file.path(repo, "scripts", "02_pipeline.R"), envir = env, chdir = FALSE)
tmp <- tempfile("nodmnd"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
p <- function(x) file.path(tmp, x)

# has_rows: an empty .gz file is not 0 bytes
close(gzfile(p("empty.tsv.gz"), "wt")); file.create(p("empty.tsv"))
con <- gzfile(p("one.tsv.gz"), "wt"); writeLines("a", con); close(con)
assert_true(file.size(p("empty.tsv.gz")) > 0 && !has_rows(p("empty.tsv.gz")), "empty .gz has no rows")
assert_true(!has_rows(p("empty.tsv")) && !has_rows(p("missing.tsv")), "empty or missing file has no rows")
assert_true(has_rows(p("one.tsv.gz")), "one line found")

# decontam_select with the empty .gz that --no-diamond writes: runs, every query read no_hit
writeLines(c("@r1", "AATTAATT", "+", "IIIIIIII", "@r2", "GGCCGGCC", "+", "IIIIIIII", "@r3", "ACGTACGT", "+", "IIIIIIII"), p("reads.fq"))
writeLines(c(">r1", "AATTAATT", ">r2", "GGCCGGCC"), p("q.fa")); writeLines("r3", p("org.ids"))
sel <- function(dm, tag) { o <- function(x) p(paste0(tag, x))
  capture.output(env$decontam_select(p("reads.fq"), p("q.fa"), dm, p("org.ids"), o("labels.tsv.gz"), o("core.fq"), o("ext.fq"), o("sum.txt"), o("rem.fq.gz")))
  list(lab = read.delim(o("labels.tsv.gz"), colClasses = "character"), ext = readLines(o("ext.fq")), sum = readLines(o("sum.txt"))) }
r <- sel(p("empty.tsv.gz"), "nd_")
assert_true(all(r$lab$group == "no_hit") && nrow(r$lab) == 2L, "all query reads no_hit")
assert_true(identical(r$ext[c(1L, 5L)], c("@r1", "@r3")), "low-GC no-hit read and organelle read kept")
assert_true(any(grepl("fallback cutoff 0.575", r$sum, fixed = TRUE)), "GC fallback cutoff used")

# Real hits are still read
con <- gzfile(p("hits.tsv.gz"), "wt"); writeLines("r2\tplant|x\t90\t50\t1e-10\t80\t1\t8\t8\tplant", con); close(con)
r2 <- sel(p("hits.tsv.gz"), "h_")
assert_true(r2$lab$group[r2$lab$id == "r2"] == "plant" && r2$lab$group[r2$lab$id == "r1"] == "no_hit", "hits still used")
cat("All no-DIAMOND tests passed.\n")
