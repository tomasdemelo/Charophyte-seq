#!/usr/bin/env Rscript
# Single-entrypoint runner for the entire Charophyte-seq pipeline.
# Edit the CONFIG block below (or pass --config my_run.R / CLI flags) and run:
#   Rscript run_all.R

# ==============================================================================
# 1. USER CONFIGURATION — Edit settings here, or override via --config / flags
# ==============================================================================
CONFIG <- list(
  # --- Input & Output (set input_dir OR input_reads, not both) ---
  # Raw ONT fastq_pass folder with barcodeXX/ subfolders. Options: a path, or several runs as "run1/fastq_pass,run2/fastq_pass" (pooled only)
  input_dir            = "",
  # One already-cleaned read file, used instead of input_dir. Options: a .fastq or .fastq.gz path
  input_reads          = "",
  # Where all results go. Options: any folder path with NO spaces (Flye fails on spaces); keep it outside input_dir
  out_dir              = "~/charophyte_work/run1",
  # How barcodes are assembled. Options: "pooled" (one co-assembly of all barcodes) | "barcoded" (one assembly per barcode)
  mode                 = "pooled",
  # CPU threads for every tool. Options: whole number, e.g. 8 (12 on an M4 Pro)
  threads              = 8L,
  # Also use reads with no barcode (pooled mode only). Options: TRUE | FALSE
  include_unclassified = TRUE,
  # Which files to keep. Options: "lean" (one copy of each read set; removed files logged in lean_manifest.tsv)
  #   | "full" (keep every intermediate file, for audits; needs several times more disk)
  outputs              = "lean",

  # --- Databases & Decontamination ---
  # Build the light DIAMOND database on the first run (skipped if already built). Options: TRUE | FALSE
  setup_db             = TRUE,
  # Where databases are stored. Options: a folder path (relative paths are from the repo folder)
  db_dir               = "./databases",
  # Also download the zebra mussel genome (~550 MB) as a contaminant reference. Options: TRUE | FALSE
  with_dreissena       = FALSE,
  # Also download full UniRef50 + NCBI taxdump (~35 GB; legacy, slow). Options: TRUE | FALSE
  with_uniref          = FALSE,
  # Skip downloads and DIAMOND; screen with bundled references and GC only. Options: TRUE | FALSE
  no_diamond           = FALSE,
  # Your own contaminant genomes. Options: "" (bundled set) | "a.fa,b.fa.gz" (comma list of FASTA files)
  contam_genomes       = "",
  # NCBI taxdump folder, only needed with UniRef50. Options: "" | a folder path
  taxdump              = "",

  # --- Assembly & Partitioning (02_pipeline.R) ---
  # Step 2: clean -> decontaminate -> assemble -> polish -> partition. Options: TRUE | FALSE
  run_core_pipeline    = TRUE,
  # Read length split (bp): longer reads build the main assembly; shorter reads not on it are assembled and added. Options: whole number, e.g. 8000
  length_cutoff        = 8000L,
  # Flye --genome-size estimate. Options: number with k/m/g, e.g. "150m"
  genome_size          = "150m",
  # Assembly polisher. Options: "medaka" (best; GPU if found) | "racon" (needs racon installed) | "none"
  polisher             = "medaka",

  # --- Downstream Modules (03_organelles.R & 04_qc_and_plots.R) ---
  # Step 3: assemble cpDNA and mtDNA from reads downsampled to a fixed depth. Options: TRUE | FALSE
  run_organelle_150x   = TRUE,
  # Read depth used for Step 3. Options: whole number, e.g. 150
  organelle_depth      = 150L,
  # Polish the Step 3 organelle assemblies with medaka. Options: TRUE | FALSE
  polish_organelles    = TRUE,
  # Step 4: per-barcode cpDNA/mtDNA variants and NJ trees (needs input_dir). Options: TRUE | FALSE
  run_organelle_compare = TRUE,
  # Step 5: genome size from single-copy probe depth (pooled mode or input_reads only). Options: TRUE | FALSE
  run_genome_size      = TRUE,
  # Kraken2 database used to drop bacteria, archaea, virus, fungi and human reads in Step 5. Options: "" (off) | a Kraken2 DB folder
  kraken_db            = "",
  # Step 6: sort nuclear contigs into functional bins (needs DIAMOND, so off with no_diamond). Options: TRUE | FALSE
  run_nuclear_bins     = TRUE
)
# ==============================================================================

.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
.hp <- c(file.path(.sd, "scripts", "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
if (!any(file.exists(.hp))) stop("Cannot locate scripts/helpers.R")
source(.hp[file.exists(.hp)][1L])
prepend_conda_path()

usage <- paste(
  "Usage: Rscript run_all.R [options]",
  "  --config <file.R>    Optional R script overriding CONFIG list",
  "  -i, --input <dir>    Raw ONT fastq_pass directory (several runs: dir1,dir2; pooled only)",
  "  -r, --reads <fq>     Pre-cleaned FASTQ(.gz) (alternative to -i)",
  "  -o, --outdir <dir>   Output directory (no spaces when assembling)",
  "  -m, --mode <str>     pooled | barcoded (default: pooled)",
  "  -t, --threads <int>  CPU threads (default: 8)",
  "      --no-diamond     Skip DB download & DIAMOND (refs + GC only)",
  "      --with-dreissena Download Dreissena genome during setup_db",
  "      --outputs <str>  lean | full (default: lean; full keeps every intermediate file)",
  "      --dry-run        Print planned commands without executing",
  "  -h, --help           Show this help",
  sep = "\n"
)

apply_overrides <- function(cfg, argv) {
  opts <- parse_cli(
    argv,
    aliases = c(i = "input", o = "outdir", out_dir = "outdir", r = "reads", m = "mode", t = "threads"),
    bool_flags = c("no-diamond", "with-dreissena", "with-uniref", "dry-run")
  )
  if (isTRUE(opts$help)) { cat(usage, "\n"); quit(status = 0L) }
  if (!is.null(opts$config) && nzchar(opts$config)) {
    if (!file.exists(opts$config)) stop("Config file not found: ", opts$config)
    env <- new.env(parent = globalenv())
    env$CONFIG <- cfg
    sys.source(opts$config, envir = env)
    cfg <- modifyList(cfg, env$CONFIG)
  }
  map <- list(input = "input_dir", reads = "input_reads", outdir = "out_dir", mode = "mode",
              threads = "threads", no_diamond = "no_diamond", with_dreissena = "with_dreissena",
              with_uniref = "with_uniref", outputs = "outputs")
  for (k in names(map)) if (!is.null(opts[[k]])) cfg[[map[[k]]]] <- opts[[k]]
  cfg$threads <- as.integer(cfg$threads); cfg$outputs <- output_mode(cfg$outputs %||% "lean")
  cfg$dry_run <- isTRUE(opts$dry_run)
  cfg
}

main <- function() {
  cfg <- apply_overrides(CONFIG, commandArgs(trailingOnly = TRUE))
  repo <- get_repo_root(.sd)
  sdir <- file.path(repo, "scripts")
  inp <- if (nzchar(cfg$input_dir)) path.expand(cfg$input_dir) else ""
  rds <- if (nzchar(cfg$input_reads)) path.expand(cfg$input_reads) else ""
  out <- path.expand(cfg$out_dir)
  if (!nzchar(inp) && !nzchar(rds)) stop("Set input_dir or input_reads in CONFIG (or pass -i / -r).\n", usage)
  if (nzchar(inp) && nzchar(rds)) stop("Specify either input_dir (-i) OR input_reads (-r), not both.")
  inputs <- Filter(nzchar, trimws(strsplit(inp, ",", fixed = TRUE)[[1L]])); multi <- length(inputs) > 1L
  if (multi) { inp <- paste(path.expand(inputs), collapse = ","); if (tolower(cfg$mode) != "pooled") stop("Several runs in -i need mode = \"pooled\".") }
  runs <- sprintf("run%d", seq_along(inputs))
  if (!nzchar(out)) stop("Set out_dir in CONFIG (or pass -o).")
  if ((isTRUE(cfg$run_core_pipeline) || isTRUE(cfg$run_organelle_150x)) && grepl(" ", out, fixed = TRUE)) {
    stop("Flye does not allow spaces in out_dir: ", out)
  }

  db_dir <- if (startsWith(cfg$db_dir, "/")) cfg$db_dir else file.path(repo, cfg$db_dir)
  light_db <- file.path(db_dir, "light", "plant_vs_nonplant.dmnd")
  drei_fa <- file.path(db_dir, "dreissena", "GCA_020536995.1_UMN_Dpol_1.0_genomic.fna.gz")
  uniref_db <- file.path(db_dir, "uniref50", "uniref50.dmnd")
  if (!isTRUE(cfg$dry_run)) dir.create(out, recursive = TRUE, showWarnings = FALSE)
  logf <- file.path(out, "run_all.log")
  exec_r <- function(label, script, args) {
    cmd_str <- paste(c("Rscript", shQuote(file.path(sdir, script)), shQuote(args)), collapse = " ")
    line <- sprintf("[%s] %s: %s", format(Sys.time(), "%F %T"), label, cmd_str)
    cat(line, "\n")
    if (!isTRUE(cfg$dry_run)) {
      cat(line, "\n", file = logf, append = TRUE)
      run_cmd("Rscript", c(file.path(sdir, script), args))
    }
  }
  # Per-barcode step: on error, log and go on to the next barcode
  skipped <- character()
  exec_r_sample <- function(label, script, args) {
    if (!per_sample) return(exec_r(label, script, args))
    tryCatch(exec_r(label, script, args), error = function(e) {
      msg <- sprintf("%s: %s", label, gsub("[\t\n]+", " ", conditionMessage(e)))
      message("WARNING: skipped ", msg); skipped <<- c(skipped, msg)
      if (!isTRUE(cfg$dry_run)) cat("SKIPPED", msg, "\n", file = logf, append = TRUE) })
  }

  # 1. Database setup
  need_light <- isTRUE(cfg$setup_db) && !isTRUE(cfg$no_diamond) && !file_nonempty(light_db)
  need_extra <- isTRUE(cfg$setup_db) && ((isTRUE(cfg$with_dreissena) && !file_nonempty(drei_fa)) ||
                                         (isTRUE(cfg$with_uniref) && !file_nonempty(uniref_db)))
  if (need_light || need_extra) {
    a1 <- c("-d", db_dir, "-t", as.character(cfg$threads))
    if (isTRUE(cfg$with_dreissena)) a1 <- c(a1, "--with-dreissena")
    if (isTRUE(cfg$with_uniref)) a1 <- c(a1, "--with-uniref")
    exec_r("Step 1/6 (setup_db)", "01_setup_db.R", a1)
  } else {
    cat("[setup_db] Skipped (already present or disabled).\n")
  }

  # 2. Core pipeline (trim -> decontam -> assemble -> align -> classify -> partition)
  if (isTRUE(cfg$run_core_pipeline)) {
    a2 <- c("run", if (nzchar(inp)) c("-i", inp) else c("-r", rds), "-o", out,
            "--mode", cfg$mode, "-c", as.character(cfg$length_cutoff),
            "-g", cfg$genome_size, "-p", cfg$polisher, "-t", as.character(cfg$threads), "--outputs", cfg$outputs)
    if (isTRUE(cfg$include_unclassified) && tolower(cfg$mode) == "pooled" && nzchar(inp)) a2 <- c(a2, "-u")
    if (isTRUE(cfg$no_diamond)) a2 <- c(a2, "--no-diamond") else if (file_nonempty(light_db) || (isTRUE(cfg$dry_run) && need_light)) a2 <- c(a2, "-d", light_db)  # dry run: DB not built yet
    if (nzchar(cfg$contam_genomes)) a2 <- c(a2, "-G", cfg$contam_genomes)
    if (nzchar(cfg$taxdump)) a2 <- c(a2, "-x", cfg$taxdump)
    exec_r("Step 2/6 (core_pipeline)", "02_pipeline.R", a2)
  }

  # Determine sample layout produced by 02_pipeline.R
  samples <- if (nzchar(inp)) {
    if (tolower(cfg$mode) == "pooled") "pooled" else {
      ls_f <- file.path(out, "assembly_output", ".last_samples")
      if (file_nonempty(ls_f)) setdiff(readLines(ls_f, warn = FALSE), c("", "pooled")) else "<barcode>"
    }
  } else sub("\\.(fastq|fq)(\\.gz)?$", "", basename(rds))
  per_sample <- nzchar(inp) && tolower(cfg$mode) == "barcoded"
  sub_d <- function(base, s) if (per_sample) file.path(out, base, s) else file.path(out, base)

  # 3. 150x Organelle assembly
  if (isTRUE(cfg$run_organelle_150x)) {
    for (s in samples) {
      ext_fq <- if (nzchar(inp)) file.path(out, "Decontam", s, paste0(s, "_extended.fastq")) else rds
      org_bam <- if (multi) paste(file.path(sub_d("analysis", s), sprintf("org_%s.bam", runs)), collapse = ",") else file.path(sub_d("analysis", s), "org_reads.bam")
      a3 <- c("assemble", "-r", ext_fq, "--org-bams", org_bam, "-o", sub_d(paste0("organelle_", cfg$organelle_depth, "x"), s),
              "-d", as.character(cfg$organelle_depth), "-t", as.character(cfg$threads))
      if (!isTRUE(cfg$polish_organelles)) a3 <- c(a3, "--no-polish")
      exec_r_sample(paste0("Step 3/6 (organelle_150x:", s, ")"), "03_organelles.R", a3)
    }
  }

  # 4. Per-barcode organelle comparison
  if (isTRUE(cfg$run_organelle_compare) && nzchar(inp)) {
    if (multi) for (r in runs) {  # barcodes repeat across runs, so compare each run alone
      exec_r(paste0("Step 4/6 (organelle_compare:", r, ")"), "03_organelles.R",
             c("compare", "-i", file.path(out, "runs", r, "Clean"), "-o", file.path(out, "organelle_compare", r),
               "-t", as.character(cfg$threads)))
    } else exec_r("Step 4/6 (organelle_compare)", "03_organelles.R",
           c("compare", "-i", file.path(out, "Clean"), "-o", file.path(out, "organelle_compare"),
             "-t", as.character(cfg$threads)))
  }

  # 5. Genome size probe-depth estimation
  if (isTRUE(cfg$run_genome_size)) {
    mito_ref <- file.path(repo, "references", "Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta")
    chlo_ref <- file.path(repo, "references", "Nitellopsis_obtusa_chloroplast_MW556321.1.fasta")
    gs_fq <- if (nzchar(inp)) pick_fq(file.path(out, "Clean", if (per_sample) "<barcode>" else "pooled",
                                        if (per_sample) "<barcode>_combined.fastq" else "pooled_combined.fastq")) else rds
    if (!per_sample || isTRUE(cfg$dry_run)) {
      a5 <- c("genome-size", "-r", gs_fq, "-m", mito_ref, "-c", chlo_ref,
              "-o", file.path(out, "genome_size"), "-t", as.character(cfg$threads))
      if (nzchar(cfg$kraken_db)) a5 <- c(a5, "--kraken-db", path.expand(cfg$kraken_db))
      exec_r("Step 5/6 (genome_size)", "04_qc_and_plots.R", a5)
    }
  }

  # 6. Nuclear functional binning (requires DIAMOND hits)
  if (isTRUE(cfg$run_nuclear_bins) && !isTRUE(cfg$no_diamond)) {
    for (s in samples) {
      nuc_fa <- file.path(sub_d("stage1_partition", s), "nuclear_clean.fasta")
      dmnd_tsv <- file.path(sub_d("analysis", s), "coasm_contigs.diamond.tsv")
      a6 <- c("nuclear-bins", "-i", nuc_fa, "--diamond-tsv", dmnd_tsv,
              "-o", sub_d("nuclear_bins", s), "-t", as.character(cfg$threads))
      exec_r_sample(paste0("Step 6/6 (nuclear_bins:", s, ")"), "04_qc_and_plots.R", a6)
    }
  } else if (isTRUE(cfg$run_nuclear_bins)) {
    cat("[nuclear_bins] Skipped (--no-diamond enabled; functional binning requires DIAMOND hits).\n")
  }
  # Lean: remove redundant or rebuildable files last (each logged with size and md5 in lean_manifest.tsv)
  if (cfg$outputs == "lean" && isTRUE(cfg$run_core_pipeline)) exec_r("Final (tidy)", "02_pipeline.R", c("tidy", "-o", out))
  # Report everything that was skipped
  fails <- c(file.path(out, "assembly_output", "failed_samples.tsv"),
             Sys.glob(file.path(out, "organelle_compare", c("failed_barcodes.tsv", "*/failed_barcodes.tsv"))))
  fails <- fails[file.exists(fails)]
  if (length(skipped) || length(fails)) {
    cat("\n>>> WARNING: some barcodes were skipped.\n")
    for (m in skipped) cat("  ", m, "\n")
    for (f in fails) cat("   see", f, "\n")
  }
  cat(">>> run_all.R finished.\n")
}

if (sys.nframe() == 0L) main()
