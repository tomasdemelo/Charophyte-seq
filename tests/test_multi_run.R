#!/usr/bin/env Rscript
# Tests for multi-run input (-i run1,run2). No tools or data needed.
.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
repo <- normalizePath(file.path(.sd, ".."))
assert_true <- function(cond, m) if (!isTRUE(cond)) stop("FAIL: ", m, call. = FALSE)
rs <- function(args) suppressWarnings(system2("Rscript", shQuote(args), stdout = TRUE, stderr = TRUE))
has <- function(out, pat) any(grepl(pat, out, fixed = TRUE))

tmp <- tempfile("multirun"); dir.create(file.path(tmp, "r1"), recursive = TRUE); dir.create(file.path(tmp, "r2"))
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
r1 <- file.path(tmp, "r1"); r2 <- file.path(tmp, "r2"); out <- file.path(tmp, "out")
ra <- file.path(repo, "run_all.R"); pl <- file.path(repo, "scripts", "02_pipeline.R")

# run_all dry run: two runs give one pooled run, per-run organelle BAMs and per-run compare
o <- rs(c(ra, "-i", paste(r1, r2, sep = ","), "-o", out, "-m", "pooled", "--no-diamond", "--dry-run"))
assert_true(has(o, paste0("'-i' '", r1, ",", r2, "'")), "core step gets both runs")
assert_true(has(o, "org_run1.bam,") && has(o, "org_run2.bam"), "organelle step gets per-run BAMs")
assert_true(has(o, "organelle_compare:run1") && has(o, "organelle_compare:run2"), "compare runs per run")
assert_true(has(o, file.path(out, "runs", "run2", "Clean")), "compare reads run2 Clean")
assert_true(has(o, "pooled_combined.fastq"), "genome size uses joined clean reads")

# single input dry run is unchanged
o1 <- rs(c(ra, "-i", r1, "-o", out, "-m", "pooled", "--no-diamond", "--dry-run"))
assert_true(has(o1, "org_reads.bam") && !has(o1, "org_run1.bam"), "single run keeps org_reads.bam")
assert_true(has(o1, "Step 4/6 (organelle_compare)"), "single run compare unchanged")

# several runs need pooled mode
assert_true(has(rs(c(ra, "-i", paste(r1, r2, sep = ","), "-o", out, "-m", "barcoded", "--no-diamond", "--dry-run")), "need mode"), "run_all rejects barcoded multi-run")
assert_true(has(rs(c(pl, "run", "-i", paste(r1, r2, sep = ","), "-o", out, "--mode", "barcoded")), "need --mode pooled"), "pipeline rejects barcoded multi-run")
assert_true(has(rs(c(pl, "run", "-i", paste(r1, file.path(tmp, "nope"), sep = ","), "-o", out, "--mode", "pooled")), "Input folder not found"), "pipeline checks input folders")
cat("All multi-run tests passed.\n")

# Wiring of cmd_run with tools stubbed: checks the files each step gets
env <- new.env(); sys.source(pl, envir = env, chdir = FALSE); calls <- list()
env$cmd_assemble <- function(opts) { calls[[length(calls) + 1L]] <<- list(step = "assemble", opts = opts)
  if (isTRUE(opts$stop_after_decontam)) { for (sub in c("Decontam", "Clean")) { d <- file.path(opts$outdir, sub, "pooled"); dir.create(d, recursive = TRUE)
      writeLines(c("@x", "A", "+", "I"), file.path(d, if (sub == "Decontam") "pooled_extended.fastq" else "pooled_combined.fastq")) }
    return(invisible("pooled")) }
  d <- file.path(opts$outdir, "assembly_output", opts$asm_name); dir.create(d, recursive = TRUE); writeLines(c(">c", "A"), file.path(d, "polished_assembly.fasta")) }
for (f in c("cmd_align", "cmd_classify", "cmd_partition")) local({ nm <- f; env[[nm]] <- function(opts) calls[[length(calls) + 1L]] <<- list(step = nm, opts = opts) })
env$cmd_run(list(input = paste(r1, r2, sep = ","), outdir = out, mode = "pooled", no_diamond = TRUE, threads = "2"))
st <- vapply(calls, `[[`, "", "step"); asm <- calls[st == "assemble"]
assert_true(length(asm) == 3L && isTRUE(asm[[1L]]$opts$stop_after_decontam) && asm[[2L]]$opts$input == r2, "each run screened alone")
assert_true(identical(asm[[3L]]$opts$reads, file.path(out, "Decontam", "pooled", "pooled_extended.fastq")) && asm[[3L]]$opts$asm_name == "pooled" && is.null(asm[[3L]]$opts$input), "one co-assembly on joined reads")
assert_true(length(readLines(file.path(out, "Decontam", "pooled", "pooled_extended.fastq"))) == 8L, "extended reads joined")
al <- calls[[which(st == "cmd_align")]]$opts; pt <- calls[[which(st == "cmd_partition")]]$opts
assert_true(al$org_reads == paste(file.path(out, "runs", c("run1", "run2"), "Decontam", "pooled", "pooled_extended.fastq"), collapse = ","), "align gets per-run organelle reads")
assert_true(identical(basename(pt$org_bams), c("org_run1.bam", "org_run2.bam")), "partition gets per-run BAMs")
assert_true(identical(pt$preasm_remaining, file.path(out, "runs", c("run1", "run2"), "Decontam", "pooled", "pooled_remaining.fastq.gz")), "partition gets every run's pre-assembly remaining reads")
cat("All multi-run wiring tests passed.\n")

# Run label: the cleaning step tags each read with barcode= and run=
env2 <- new.env(); sys.source(pl, envir = env2, chdir = FALSE); cmds <- character()
env2$check_tools <- function(...) invisible(TRUE)
env2$run_cmd <- function(cmd, args = character(), stdout = FALSE, ...) if (identical(cmd, "cksum")) "1 2 dcs" else invisible(0L)
env2$run_shell <- function(cmd, ...) { cmds <<- c(cmds, cmd); invisible(0L) }
raw_d <- file.path(tmp, "raw", "barcode01"); dir.create(raw_d, recursive = TRUE); writeLines("x", file.path(raw_d, "a.fastq.gz"))
label <- function(tag) { cmds <<- character()
  env2$cmd_assemble(list(input = file.path(tmp, "raw"), outdir = file.path(tmp, paste0("lab_", tag)), mode = "pooled", run_tag = tag, stop_after_decontam = TRUE))
  aw <- sub(" \\| gzip -1$", "", sub("^.*\\| (awk -v bc=.*) > [^>]*$", "\\1", grep("chopper", cmds, value = TRUE)[1L]))  # lean adds | gzip -1
  fq <- file.path(tmp, "lab_in.fq"); writeLines(c("@r1 runid=abc", "ACGT", "+", "IIII", "@r2 barcode=barcode01 run=run9", "GG", "+", "II"), fq)
  system(paste(aw, shQuote(fq)), intern = TRUE) }
lb <- label("run2")
assert_true(identical(lb[c(1L, 5L)], c("@r1 runid=abc barcode=barcode01 run=run2", "@r2 barcode=barcode01 run=run9")), "reads get barcode= and run= once")
assert_true(identical(lb[c(2L, 4L)], c("ACGT", "IIII")), "sequence lines unchanged")
assert_true(identical(label("")[1L], "@r1 runid=abc barcode=barcode01"), "single run: no run= tag")
cat("All run-label tests passed.\n")
