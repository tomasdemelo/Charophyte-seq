#!/usr/bin/env Rscript
# Download lightweight curated protein DB (Chara braunii + UniProtKB/Swiss-Prot
# pre-tagged >plant| and >nonplant|, ~115 MB) with optional Dreissena or UniRef50.

.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
})
.hp <- c(file.path(.sd, "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
source(.hp[file.exists(.hp)][1L])
prepend_conda_path()

UR_BASE <- "https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref50"
SP_BASE <- "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete"
SP_TAX_BASE <- "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions"
TAX_URL <- "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
DREISSENA_ACC <- "GCA_020536995.1_UMN_Dpol_1.0"
CHARA_ACC <- "GCA_003427395.1_Cbr_1.0"

usage_setup <- function() {
  cat("Usage: Rscript 01_setup_db.R [-d db_dir] [-t threads] [options]\n",
      "  -d, --db-dir          Destination folder (default: ./databases)\n",
      "  -t, --threads         Threads for diamond makedb (default: 8)\n",
      "      --lightweight     Download Chara + Swiss-Prot -> light/plant_vs_nonplant.dmnd (default)\n",
      "      --with-dreissena  Also download Dreissena polymorpha (", DREISSENA_ACC, ")\n",
      "      --with-uniref     Also download full UniRef50 + NCBI taxdump (~35 GB)\n",
      "  -h, --help            Show this help\n", sep = "")
}

calc_md5 <- function(path) {
  if (nzchar(Sys.which("md5"))) trimws(run_cmd("md5", c("-q", path), stdout = TRUE)[1L])
  else if (nzchar(Sys.which("md5sum"))) sub("\\s.*$", "", run_cmd("md5sum", path, stdout = TRUE)[1L])
  else unname(tools::md5sum(path))
}
verify_md5 <- function(path, want) {
  got <- calc_md5(path)
  if (!identical(got, want)) stop("MD5 mismatch for ", basename(path), " (", got, " vs ", want, ")")
  message("MD5 OK: ", basename(path), " (", got, ")")
}

download_ncbi <- function(acc, suffix, dest_dir) {
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  id <- sub("\\..*$", "", acc); num <- sub("^[^_]*_", "", id); pfx <- sub("_.*$", "", id)
  base <- sprintf("https://ftp.ncbi.nlm.nih.gov/genomes/all/%s/%s/%s/%s/%s", pfx, substr(num, 1L, 3L), substr(num, 4L, 6L), substr(num, 7L, 9L), acc)
  fname <- paste0(acc, "_", suffix); fpath <- file.path(dest_dir, fname); md5p <- file.path(dest_dir, "md5checksums.txt")
  run_cmd("curl", c("-sSf", "-o", md5p, paste0(base, "/md5checksums.txt")))
  if (!file_nonempty(fpath)) run_cmd("curl", c("-sSfC", "-", "-o", fpath, paste0(base, "/", fname)))
  ln <- grep(paste0(" ./", fname, "$"), readLines(md5p, warn = FALSE), value = TRUE)
  if (!length(ln)) stop("MD5 entry not found for ", fname)
  verify_md5(fpath, sub("\\s.*$", "", ln[1L]))
}

download_uniprot <- function(base_url, fname, dest_dir) {
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  mlp <- file.path(dest_dir, "RELEASE.metalink"); fpath <- file.path(dest_dir, fname)
  run_cmd("curl", c("-sSf", "-o", mlp, paste0(base_url, "/RELEASE.metalink")))
  ml <- readLines(mlp, warn = FALSE); i <- grep(paste0('name="', fname, '"'), ml, fixed = TRUE)[1L]
  if (is.na(i)) stop("Metalink entry not found for ", fname)
  win <- ml[i:min(length(ml), i + 15L)]
  want <- sub('.*>([^<]+)<.*', "\\1", win[grep('type="md5"', win, fixed = TRUE)[1L]])
  if (!file_nonempty(fpath) || !identical(calc_md5(fpath), want)) run_cmd("curl", c("-sSfC", "-", "-o", fpath, paste0(base_url, "/", fname)))
  verify_md5(fpath, want)
}

build_light_db <- function(db_dir, threads) {
  message(">>> Downloading Chara braunii proteome (", CHARA_ACC, ") & Swiss-Prot...")
  download_ncbi(CHARA_ACC, "protein.faa.gz", file.path(db_dir, "chara_braunii"))
  sp_dir <- file.path(db_dir, "swissprot"); download_uniprot(SP_BASE, "uniprot_sprot.fasta.gz", sp_dir)
  vp_ids <- file.path(sp_dir, "viridiplantae_ids.txt")
  if (!file_nonempty(vp_ids)) {
    download_uniprot(SP_TAX_BASE, "uniprot_sprot_plants.dat.gz", sp_dir)
    dat <- file.path(sp_dir, "uniprot_sprot_plants.dat.gz"); tmp <- paste0(vp_ids, ".tmp")
    run_shell(sprintf("gzip -dc %s | awk '/^ID   /{c=$2;v=0} /^OC   / && /Viridiplantae;/{v=1} /^\\/\\//{if(v&&c!=\"\")print c}' > %s", shQuote(dat), shQuote(tmp)))
    n_vp <- length(readLines(tmp, warn = FALSE))
    if (n_vp < 10000L) { unlink(tmp); stop("Expected >= 10000 Viridiplantae IDs, got ", n_vp) }
    file.rename(tmp, vp_ids); unlink(dat)
  }
  dir.create(file.path(db_dir, "light"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(db_dir, "curated"), recursive = TRUE, showWarnings = FALSE)
  light_dmnd <- file.path(db_dir, "light", "plant_vs_nonplant.dmnd")
  if (!file_nonempty(light_dmnd)) {
    tmp_faa <- file.path(db_dir, "light", "plant_vs_nonplant.faa.tmp"); on.exit(unlink(tmp_faa), add = TRUE)
    run_shell(sprintf("gzip -dc %s | awk '/^>/{sub(/^>/,\">plant|chara|\")} {print}' > %s", shQuote(file.path(db_dir, "chara_braunii", paste0(CHARA_ACC, "_protein.faa.gz"))), shQuote(tmp_faa)))
    run_shell(sprintf("gzip -dc %s | awk -v f=%s 'BEGIN{while((getline k<f)>0)vp[k]=1;close(f)} /^>/{split($1,p,\"|\"); if(p[3] in vp) sub(/^>/,\">plant|\"); else sub(/^>/,\">nonplant|\")} {print}' >> %s",
                      shQuote(file.path(sp_dir, "uniprot_sprot.fasta.gz")), shQuote(vp_ids), shQuote(tmp_faa)))
    run_shell(sprintf("diamond makedb --in %s -d %s -p %s > %s 2>&1", shQuote(tmp_faa), shQuote(sub("\\.dmnd$", "", light_dmnd)), shQuote(threads), shQuote(file.path(db_dir, "light", "makedb.log"))))
  }
  sym <- file.path(db_dir, "curated", "chara_plus_swissprot.dmnd"); unlink(sym); file.symlink("../light/plant_vs_nonplant.dmnd", sym)
  run_cmd("diamond", c("dbinfo", "-d", light_dmnd))
}

setup_uniref <- function(db_dir, threads) {
  ur_dir <- file.path(db_dir, "uniref50"); download_uniprot(UR_BASE, "uniref50.fasta.gz", ur_dir)
  run_cmd("curl", c("-sSf", "-o", file.path(ur_dir, "uniref50.release_note"), paste0(UR_BASE, "/uniref50.release_note")))
  td_tgz <- file.path(ur_dir, "taxdump.tar.gz"); td_md5 <- paste0(td_tgz, ".md5"); td_dir <- file.path(ur_dir, "taxdump")
  run_cmd("curl", c("-sSf", "-o", td_tgz, TAX_URL)); run_cmd("curl", c("-sSf", "-o", td_md5, paste0(TAX_URL, ".md5")))
  verify_md5(td_tgz, sub("\\s.*$", "", readLines(td_md5, n = 1L, warn = FALSE))); dir.create(td_dir, recursive = TRUE, showWarnings = FALSE)
  run_cmd("tar", c("-xzf", td_tgz, "-C", td_dir, "nodes.dmp", "names.dmp", "merged.dmp"))
  ur_dmnd <- file.path(ur_dir, "uniref50.dmnd")
  if (!file_nonempty(ur_dmnd)) run_shell(sprintf("diamond makedb --in %s -d %s -p %s > %s 2>&1", shQuote(file.path(ur_dir, "uniref50.fasta.gz")), shQuote(file.path(ur_dir, "uniref50")), shQuote(threads), shQuote(file.path(ur_dir, "makedb.log"))))
  run_cmd("diamond", c("dbinfo", "-d", ur_dmnd))
}

main <- function() {
  opts <- parse_cli(commandArgs(trailingOnly = TRUE), aliases = c(d = "db_dir", t = "threads"), bool_flags = c("lightweight", "with-dreissena", "with-uniref"))
  if (isTRUE(opts$help)) { usage_setup(); return(invisible(NULL)) }
  check_tools(c("curl", "diamond", "tar", "gzip", "awk"))
  db_dir <- opts$db_dir %nz% "./databases"; threads <- as.integer(opts$threads %nz% "8")
  dir.create(db_dir, recursive = TRUE, showWarnings = FALSE); db_dir <- normalizePath(db_dir, mustWork = TRUE)
  build_light_db(db_dir, threads)
  if (isTRUE(opts$with_uniref)) setup_uniref(db_dir, threads)
  if (isTRUE(opts$with_dreissena)) download_ncbi(DREISSENA_ACC, "genomic.fna.gz", file.path(db_dir, "dreissena"))
  message(">>> Done. External databases ready under: ", db_dir)
}

if (sys.nframe() == 0L) main()
