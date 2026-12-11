# Shared bioinformatics helpers for Charophyte-seq (base R + data.table).
suppressPackageStartupMessages(library(data.table))

`%||%` <- function(x, y) if (is.null(x)) y else x
`%nz%` <- function(x, y) if (is.null(x) || !length(x) || (is.character(x) && (is.na(x[1L]) || !nzchar(x[1L])))) y else x
file_nonempty <- function(p) !is.null(p) && nzchar(p) && file.exists(p) && isTRUE(file.info(p)$size > 0)

get_script_dir <- function() {
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    if (!is.null(frames[[i]]$ofile)) return(dirname(normalizePath(frames[[i]]$ofile, mustWork = FALSE)))
  }
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
}

get_repo_root <- function(sd = get_script_dir()) {
  cur <- normalizePath(sd, mustWork = FALSE)
  for (i in 1:4) {
    if (dir.exists(file.path(cur, "references")) && dir.exists(file.path(cur, "scripts"))) return(cur)
    p <- dirname(cur); if (identical(p, cur)) break; cur <- p
  }
  if (basename(sd) == "scripts") normalizePath(file.path(sd, ".."), mustWork = FALSE) else sd
}

parse_cli <- function(argv, aliases = NULL, bool_flags = character(), multi_flags = character(), has_subcmd = FALSE) {
  opts <- list(help = FALSE)
  if (!length(argv)) return(modifyList(opts, list(help = TRUE)))
  i <- 1L
  if (has_subcmd && !startsWith(argv[1L], "-")) { opts$cmd <- argv[1L]; i <- 2L }
  norm <- function(k) { k <- gsub("-", "_", sub("^--?", "", k), fixed = TRUE); if (k %in% names(aliases)) aliases[[k]] else k }
  bool_norm <- gsub("-", "_", bool_flags, fixed = TRUE)
  multi_norm <- gsub("-", "_", multi_flags, fixed = TRUE)
  while (i <= length(argv)) {
    a <- argv[i]
    if (a %in% c("-h", "--help")) { opts$help <- TRUE; i <- i + 1L; next }
    if (!startsWith(a, "-")) stop("Unexpected argument: ", a)
    has_eq <- grepl("=", a, fixed = TRUE)
    raw_k <- if (has_eq) sub("=.*$", "", a) else a
    k <- norm(raw_k)
    if (has_eq) {
      val <- sub("^[^=]*=", "", a)
      opts[[k]] <- if (k %in% multi_norm) strsplit(val, ",", fixed = TRUE)[[1L]] else val
      i <- i + 1L
    } else if (k %in% bool_norm) {
      opts[[k]] <- TRUE; i <- i + 1L
    } else if (k %in% multi_norm) {
      vals <- character(); i <- i + 1L
      while (i <= length(argv) && !startsWith(argv[i], "-")) {
        vals <- c(vals, strsplit(argv[i], ",", fixed = TRUE)[[1L]]); i <- i + 1L
      }
      if (!length(vals)) stop("Missing value(s) for ", raw_k)
      opts[[k]] <- vals[nzchar(vals)]
    } else {
      if (i == length(argv)) stop("Missing value for ", raw_k)
      opts[[k]] <- argv[i + 1L]; i <- i + 2L
    }
  }
  opts
}

prepend_conda_path <- function(env_bin = c(
  "/opt/homebrew/Caskroom/miniforge/base/envs/charophyte-seq/bin",
  "/opt/homebrew/Caskroom/miniforge/base/envs/ont_assembly/bin"
)) {
  hit <- env_bin[dir.exists(env_bin)][1L]
  if (!is.na(hit)) {
    cur <- Sys.getenv("PATH", "")
    if (!(hit %in% strsplit(cur, .Platform$path.sep, fixed = TRUE)[[1L]])) {
      Sys.setenv(PATH = if (nzchar(cur)) paste0(hit, .Platform$path.sep, cur) else hit)
    }
  }
}

run_cmd <- function(cmd, args = character(), stdout = "", stderr = "") {
  res <- system2(cmd, shQuote(args), stdout = stdout, stderr = stderr)
  st <- if (isTRUE(stdout) || isTRUE(stderr)) attr(res, "status") else res
  if (!is.null(st) && st != 0L) stop(cmd, " failed (exit ", st, ")")
  res
}

run_shell <- function(cmd_str) {
  st <- system2("bash", c("-c", shQuote(paste("set -euo pipefail;", cmd_str))))
  if (st != 0L) stop("Shell command failed (exit ", st, "): ", cmd_str)
}

check_tools <- function(tools) {
  miss <- tools[!nzchar(Sys.which(tools))]
  if (length(miss)) stop("Missing required tools on PATH: ", paste(miss, collapse = ", "))
}

open_maybe_gz <- function(path, mode = "rt") if (endsWith(path, ".gz")) gzfile(path, open = mode) else file(path, open = mode)
# TRUE if the file has at least one line (works for .gz: an empty .gz file is not 0 bytes)
has_rows <- function(p) {
  if (!file_nonempty(p)) return(FALSE)
  con <- open_maybe_gz(p, "rt"); on.exit(close(con), add = TRUE)
  length(readLines(con, n = 1L, warn = FALSE)) > 0L
}

read_id_set <- function(path) {
  if (!file_nonempty(path)) return(character(0))
  con <- open_maybe_gz(path, "rt"); on.exit(close(con), add = TRUE)
  ln <- trimws(readLines(con, warn = FALSE)); ln <- ln[nzchar(ln)]
  unique(trimws(sub("[\t ].*$", "", ln)))
}

read_fasta_seq <- function(path) {
  con <- open_maybe_gz(path, "rt"); on.exit(close(con), add = TRUE)
  ln <- readLines(con, warn = FALSE)
  paste(ln[!startsWith(ln, ">")], collapse = "")
}

read_fasta_lens_gc <- function(path) {
  con <- open_maybe_gz(path, "rt"); on.exit(close(con), add = TRUE)
  ln <- readLines(con, warn = FALSE)
  hdr <- which(startsWith(ln, ">"))
  if (!length(hdr)) return(data.table(contig_id = character(), length = integer(), gc_bases = integer()))
  ends <- c(hdr[-1L] - 1L, length(ln))
  cids <- sub("\\s.*$", "", substring(ln[hdr], 2L))
  seqs <- vapply(seq_along(hdr), function(k) if (hdr[k] < ends[k]) paste(ln[(hdr[k] + 1L):ends[k]], collapse = "") else "", "")
  data.table(contig_id = cids, length = nchar(seqs), gc_bases = nchar(gsub("[^GCgc]", "", seqs)))
}

write_fasta_record <- function(header, seq, path, append = FALSE) cat(paste0(">", header, "\n", seq, "\n"), file = path, append = append)

stream_filter_fastq <- function(in_fq, out_fq, ids, invert = FALSE, chunk_records = 10000L) {
  fin <- open_maybe_gz(in_fq, "rt"); fout <- open_maybe_gz(out_fq, "wt")
  on.exit({ close(fin); close(fout) }, add = TRUE)
  tot_r <- 0; kept_r <- 0; tot_b <- 0; kept_b <- 0
  repeat {
    ln <- readLines(fin, n = as.integer(chunk_records) * 4L, warn = FALSE)
    if (!length(ln)) break
    if (length(ln) %% 4L != 0L) stop("Truncated FASTQ record in ", in_fq)
    i1 <- seq.int(1L, length(ln), by = 4L)
    rids <- sub("\\s.*$", "", substring(ln[i1], 2L))
    slens <- as.numeric(nchar(ln[i1 + 1L]))
    keep <- if (invert) is.na(chmatch(rids, ids)) else !is.na(chmatch(rids, ids))
    tot_r <- tot_r + length(rids); tot_b <- tot_b + sum(slens)
    if (any(keep)) { kept_r <- kept_r + sum(keep); kept_b <- kept_b + sum(slens[keep]); writeLines(ln[rep(keep, each = 4L)], fout) }
  }
  list(total_reads = tot_r, kept_reads = kept_r, total_bases = tot_b, kept_bases = kept_b)
}

merge_intervals_span <- function(qs, qe) {
  n <- length(qs); if (!n) return(0L)
  ord <- order(qs, qe); qs <- as.integer(qs[ord]); qe <- as.integer(qe[ord])
  tot <- 0L; cs <- qs[1L]; ce <- qe[1L]
  if (n > 1L) for (i in 2:n) {
    if (qs[i] > ce) { tot <- tot + (ce - cs); cs <- qs[i]; ce <- qe[i] }
    else if (qe[i] > ce) ce <- qe[i]
  }
  tot + (ce - cs)
}

filter_paf_coverage <- function(paf_path, min_cov = 0.5, min_id = 0, primary_only = FALSE, exclude_target_re = NULL) {
  empty <- data.table(id = character(), qlen = integer(), covered_bp = integer(), frac_cov = numeric(), approx_id = numeric())
  if (!file_nonempty(paf_path)) return(empty)
  sel <- if (primary_only) NULL else c(1L, 2L, 3L, 4L, 6L, 10L, 11L)
  dt <- suppressWarnings(fread(paf_path, sep = "\t", header = FALSE, fill = Inf, quote = "", select = sel, colClasses = list(character = c(1L, 6L)), showProgress = FALSE))
  if (!nrow(dt) || ncol(dt) < (if (primary_only) 13L else 7L)) return(empty)
  if (primary_only) {
    tcols <- seq.int(13L, ncol(dt))
    dt <- dt[Reduce(`|`, lapply(dt[, ..tcols], function(c) !is.na(c) & c == "tp:A:P")), .(V1, V2, V3, V4, V6, V10, V11)]
  }
  setnames(dt, c("id", "qlen", "qs", "qe", "tname", "nmatch", "alnlen"))
  if (!is.null(exclude_target_re) && nzchar(exclude_target_re)) dt <- dt[!grepl(exclude_target_re, tname)]
  if (!nrow(dt)) return(empty)
  dt[, `:=`(qlen = as.integer(qlen), qs = as.integer(qs), qe = as.integer(qe), nmatch = as.numeric(nmatch), alnlen = as.numeric(alnlen))]
  setorderv(dt, c("id", "qs", "qe"))
  dt[, prev_end := shift(cummax(qe), 1L, fill = -1L), by = id]
  dt[, add_bp := pmax(0L, qe - pmax(qs, prev_end))]
  out <- dt[, .(qlen = qlen[1L], covered_bp = as.integer(sum(add_bp)), m_sum = sum(nmatch), a_sum = sum(alnlen)), by = id]
  out[, `:=`(frac_cov = ifelse(qlen > 0L, covered_bp / qlen, 0), approx_id = ifelse(a_sum > 0, m_sum / a_sum, 0))]
  out[covered_bp >= min_cov * qlen & (min_id <= 0 | approx_id >= min_id), .(id, qlen, covered_bp, frac_cov, approx_id)][]
}

compute_n50 <- function(lengths) {
  x <- sort(as.numeric(lengths[!is.na(lengths) & lengths > 0]), decreasing = TRUE)
  if (!length(x)) return(0)
  x[which(cumsum(x) >= 0.5 * sum(x))[1L]]
}

compute_seq_stats <- function(lengths) {
  x <- as.numeric(lengths[!is.na(lengths) & lengths > 0])
  if (!length(x)) return(list(n = 0L, total_bp = 0, mean_len = 0, n50 = 0))
  list(n = length(x), total_bp = sum(x), mean_len = mean(x), n50 = compute_n50(x))
}

build_tax_side_lookup <- function(taxids, taxdump_dir) {
  taxids <- unique(as.integer(taxids[!is.na(taxids)]))
  if (!length(taxids)) return(data.table(taxid = integer(), side = character()))
  nodes <- fread(file.path(taxdump_dir, "nodes.dmp"), sep = "|", header = FALSE, select = list(integer = 1:2), quote = "", showProgress = FALSE)
  merged <- fread(file.path(taxdump_dir, "merged.dmp"), sep = "|", header = FALSE, select = list(integer = 1:2), quote = "", showProgress = FALSE)
  mx <- max(c(nodes$V1, nodes$V2, merged$V1, merged$V2, taxids), na.rm = TRUE)
  pv <- integer(mx); pv[nodes$V1] <- nodes$V2
  mv <- integer(mx); mv[merged$V1] <- merged$V2
  cur <- taxids; v <- cur >= 1L & cur <= mx; r <- mv[cur[v]]; cur[v] <- ifelse(r > 0L, r, cur[v])
  dom <- rep(NA_character_, length(taxids)); is_p <- rep(FALSE, length(taxids))
  d_ids <- c(2L, 2157L, 10239L, 2759L); d_vals <- c("nonplant", "nonplant", "nonplant", "Eukaryota")
  for (s in 1:100) {
    dm <- match(cur, d_ids); hd <- !is.na(dm); if (any(hd)) dom[hd] <- d_vals[dm[hd]]
    is_p <- is_p | (cur == 33090L)
    ib <- cur >= 1L & cur <= mx; nxt <- integer(length(cur)); nxt[ib] <- pv[cur[ib]]
    cont <- nxt > 0L & nxt != cur; if (!any(cont)) break
    cur[cont] <- nxt[cont]; cur[!cont] <- 0L
  }
  data.table(taxid = taxids, side = ifelse(is_p, "plant", ifelse(!is.na(dom), "nonplant", NA_character_)))
}

# --- Output mode: "lean" (default) drops redundant files; "full" keeps all ---
output_mode <- function(x = NULL) {
  m <- tolower(x %nz% Sys.getenv("CHAROPHYTE_OUTPUTS", "lean"))
  if (!(m %in% c("lean", "full"))) stop("--outputs must be 'lean' or 'full' (got '", m, "')")
  m
}
is_lean <- function() output_mode() == "lean"
# Use the .gz copy when the plain FASTQ is not there.
pick_fq <- function(p) if (!file.exists(p) && file.exists(paste0(p, ".gz"))) paste0(p, ".gz") else p
manifest_for <- function(dir) Sys.getenv("CHAROPHYTE_MANIFEST") %nz% file.path(dir, "lean_manifest.tsv")
log_manifest <- function(action, path, bytes, md5, note, manifest) {
  dir.create(dirname(manifest), recursive = TRUE, showWarnings = FALSE)
  hdr <- if (!file.exists(manifest)) "time\taction\tpath\tbytes\tmd5\tnote\n" else ""
  cat(hdr, paste(format(Sys.time(), "%F %T"), action, path, format(bytes, scientific = FALSE), md5, note, sep = "\t"), "\n", sep = "", file = manifest, append = TRUE)
}
# Delete files or folders; log path, size and md5 first so the removal can be audited.
lean_remove <- function(paths, note, manifest, dry_run = FALSE) {
  paths <- unique(paths[nzchar(paths) & file.exists(paths)])
  for (p in paths) {
    isd <- dir.exists(p); fs <- if (isd) list.files(p, recursive = TRUE, full.names = TRUE, all.files = TRUE) else p
    bytes <- sum(as.numeric(file.info(fs)$size), na.rm = TRUE); md5 <- if (isd) "-" else unname(tools::md5sum(p))
    if (dry_run) { cat(sprintf("would remove %s (%.1f MB): %s\n", p, bytes / 1e6, note)); next }
    log_manifest("removed", p, bytes, md5, note, manifest); unlink(p, recursive = TRUE)
  }
  invisible(paths)
}
