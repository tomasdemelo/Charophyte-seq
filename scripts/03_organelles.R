#!/usr/bin/env Rscript
# Organelle workflow: assemble (downsample cpDNA/mtDNA + Flye + Medaka) & compare (consensus + MAFFT + SNP/indel/NJ).

.sd <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)))
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(dirname(normalizePath(fr$ofile, mustWork = FALSE)))
  getwd()
})
.hp <- c(file.path(.sd, "helpers.R"), file.path(getwd(), "scripts", "helpers.R"))
source(.hp[file.exists(.hp)][1L], local = FALSE)
prepend_conda_path()

usage <- function(sub = NULL) {
  if (identical(sub, "assemble")) cat(
    "Usage: Rscript 03_organelles.R assemble -r <reads.fastq> --org-bams <bam...> -o <outdir> [options]\n",
    "  -r, --reads           Extended/cleaned FASTQ (plain or .gz) | --org-bams  Sorted organelle BAM(s)\n",
    "  -o, --outdir          Output dir (no spaces unless --downsample-only) | -d, --depth (150)\n",
    "      --min-aln-frac    Min aligned read fraction (0.5) | -t, --threads (8)\n",
    "      --cp-ref / --mt-ref  Organelle reference FASTAs\n",
    "      --no-polish / --downsample-only / -h, --help\n", sep = "")
  else if (identical(sub, "compare")) cat(
    "Usage: Rscript 03_organelles.R compare -o <outdir> [options]\n",
    "  -i, --clean           Clean dir with barcode*/barcode*_combined.fastq (omit for Stage 2 only)\n",
    "  -o, --outdir          Output dir | -m, --mito / -c, --chloro  Organelle reference FASTAs\n",
    "  -d, --min-depth (10) | -q, --min-qual (10) | -t, --threads (8) | -h, --help\n", sep = "")
  else cat(
    "Usage: Rscript 03_organelles.R <assemble|compare> [options]\n",
    "  assemble   Downsample cpDNA/mtDNA reads and assemble/polish with Flye + Medaka\n",
    "  compare    Build per-barcode organelle consensuses and compare SNPs/indels/trees\n",
    "Run `Rscript 03_organelles.R <subcommand> --help` for subcommand options.\n", sep = "")
}

phred_mean_q <- function(q) -10.0 * log10(mean(10.0 ^ (-(utf8ToInt(q) - 33L) / 10.0)))

scan_org_bam <- function(bam_path, min_frac, threads) {
  tmp_tsv <- tempfile(fileext = ".tsv"); on.exit(unlink(tmp_tsv), add = TRUE)
  awk_prog <- 'BEGIN{OFS="\t"} {q=$1; r=$3; c=$6; l=length($10); if(c=="*"||l==0)next; a=0; t=c; while(match(t,/^[0-9]+[MIDNSHP=X]/)){k=substr(t,RSTART,RLENGTH); o=substr(k,length(k)); v=substr(k,1,length(k)-1)+0; if(o=="M"||o=="="||o=="X"||o=="I")a+=v; t=substr(t,RLENGTH+1);} if(a/l>=min_frac) print q, r, l, a;}'
  run_shell(sprintf("samtools view -@ %d -F 2308 %s | awk -F'\\t' -v min_frac=%.6f %s > %s", threads, shQuote(bam_path), min_frac, shQuote(awk_prog), shQuote(tmp_tsv)))
  if (!file_nonempty(tmp_tsv)) return(data.table(qname = character(), rname = character(), read_len = integer(), aln_len = integer()))
  fread(tmp_tsv, sep = "\t", header = FALSE, colClasses = c("character", "character", "integer", "integer"), col.names = c("qname", "rname", "read_len", "aln_len"), quote = "", showProgress = FALSE)
}

downsample_organelles <- function(reads_fq, org_bams, outdir, cp_ref, mt_ref, depth, min_aln_frac, threads) {
  cp_info <- read_fasta_lens_gc(cp_ref); mt_info <- read_fasta_lens_gc(mt_ref)
  ref_lens <- c(cpDNA = sum(cp_info$length), mtDNA = sum(mt_info$length))
  dt <- rbindlist(lapply(org_bams, scan_org_bam, min_frac = min_aln_frac, threads = threads))
  if (!nrow(dt)) stop("No organelle alignments passed min_aln_frac threshold")
  setorderv(dt, c("qname", "aln_len"), c(1L, -1L)); dt <- dt[!duplicated(qname)]
  dt[, organelle := fifelse(rname %in% cp_info$contig_id, "cpDNA", fifelse(rname %in% mt_info$contig_id, "mtDNA", NA_character_))]
  dt <- dt[!is.na(organelle)]
  if (!nrow(dt)) stop("No alignments matched cpDNA or mtDNA reference contig IDs")

  raw_stats <- list(); cand_ids <- character()
  for (org in c("cpDNA", "mtDNA")) {
    sub_dt <- dt[organelle == org][order(-read_len)]; tot_bp <- sum(as.numeric(sub_dt$read_len)); target_bp <- depth * ref_lens[[org]]
    l_cut <- if (tot_bp <= target_bp) 0L else sub_dt$read_len[which(cumsum(as.numeric(sub_dt$read_len)) >= target_bp)[1L]]
    cand_ids <- c(cand_ids, if (l_cut == 0L) sub_dt$qname else sub_dt[read_len >= l_cut, qname])
    raw_stats[[org]] <- list(raw_reads = nrow(sub_dt), raw_bp = tot_bp, raw_depth = tot_bp / ref_lens[[org]], target_bp = target_bp, l_cut = l_cut)
  }

  cand_dt <- dt[!is.na(chmatch(qname, cand_ids)), .(qname, organelle, read_len)]
  cand_dt[, `:=`(hdr = NA_character_, seq = NA_character_, plus = NA_character_, qual = NA_character_, mean_q = NA_real_)]
  fin <- open_maybe_gz(reads_fq, "rt")
  tryCatch(repeat {
    ln <- readLines(fin, n = 400000L, warn = FALSE); if (!length(ln)) break
    if (length(ln) %% 4L != 0L) stop("Truncated FASTQ record detected in ", reads_fq)
    i1 <- seq.int(1L, length(ln), by = 4L); m <- chmatch(sub("\\s.*$", "", substring(ln[i1], 2L)), cand_dt$qname); hit <- !is.na(m)
    if (any(hit)) {
      ti <- m[hit]; hi <- i1[hit]; qs <- ln[hi + 3L]
      cand_dt[ti, `:=`(hdr = ln[hi], seq = ln[hi + 1L], plus = ln[hi + 2L], qual = qs, mean_q = vapply(qs, phred_mean_q, numeric(1L), USE.NAMES = FALSE))]
    }
  }, finally = close(fin))
  if (anyNA(cand_dt$seq)) stop(sum(is.na(cand_dt$seq)), " organelle candidate reads were not found in ", reads_fq)

  depth_tag <- if (depth == floor(depth)) sprintf("%dx", as.integer(depth)) else sprintf("%gx", depth)
  sum_lines <- c("Nitellopsis obtusa — Organelle Read Downsampling Summary", "========================================================",
                 sprintf("Target depth: %gx | Selection priority: longest reads first, ONT Phred mean Q-score tie-breaker | min_aln_frac=%.2f", depth, min_aln_frac), "")
  for (org in c("cpDNA", "mtDNA")) {
    sub_c <- cand_dt[organelle == org][order(-read_len, -mean_q)]
    if (!nrow(sub_c)) next
    cum <- cumsum(as.numeric(sub_c$read_len)); target_bp <- raw_stats[[org]]$target_bp
    sel <- if (tail(cum, 1L) <= target_bp) sub_c else sub_c[seq_len(which(cum >= target_bp)[1L])]
    fq_out <- file.path(outdir, sprintf("%s_%s.fastq", org, depth_tag)); fa_out <- file.path(outdir, sprintf("%s_%s.fasta", org, depth_tag))
    writeLines(paste0(sel$hdr, "\n", sel$seq, "\n", sel$plus, "\n", sel$qual), fq_out)
    writeLines(paste0(">", sel$qname, "\n", sel$seq), fa_out)
    sel_bp <- sum(as.numeric(sel$read_len)); rs <- raw_stats[[org]]
    sum_lines <- c(sum_lines,
      sprintf("[%s] Reference: %s bp | Raw: %s reads (%.2f Mb, %.1fx)", org, format(ref_lens[[org]], big.mark = ","), format(rs$raw_reads, big.mark = ","), rs$raw_bp / 1e6, rs$raw_depth),
      sprintf("  Downsampled: %s reads | %.2f Mb | Achieved depth: %.1fx (cut >= %d bp)", format(nrow(sel), big.mark = ","), sel_bp / 1e6, sel_bp / ref_lens[[org]], rs$l_cut),
      sprintf("  Length range: %s – %s bp (median %s bp) | Mean Q: %.2f (min %.2f, max %.2f)", format(min(sel$read_len), big.mark = ","), format(max(sel$read_len), big.mark = ","), format(as.integer(stats::median(sel$read_len)), big.mark = ","), mean(sel$mean_q), min(sel$mean_q), max(sel$mean_q)),
      sprintf("  Outputs: %s , %s", fq_out, fa_out), "")
  }
  writeLines(sum_lines, file.path(outdir, "organelle_downsample_summary.txt"))
  cat(paste(sum_lines, collapse = "\n"), "\n"); depth_tag
}

assemble_one <- function(org, gsize, ref, fq, outdir, depth_tag, threads, no_polish) {
  flye_dir <- file.path(outdir, paste0("flye_", org)); med_dir <- file.path(outdir, paste0("medaka_", org))
  final_fa <- file.path(outdir, sprintf("%s_%s_polished.fasta", org, depth_tag))
  message(sprintf(">>> [%s] Running Flye (--genome-size %s) on %s reads...", org, gsize, depth_tag))
  run_cmd("flye", c("--nano-hq", fq, "--out-dir", flye_dir, "--genome-size", gsize, "--threads", as.character(threads)))
  if (!no_polish) {
    message(sprintf(">>> [%s] Polishing with Medaka...", org)); unlink(med_dir, recursive = TRUE)
    run_cmd("medaka_consensus", c("-i", fq, "-d", file.path(flye_dir, "assembly.fasta"), "-o", med_dir, "-t", as.character(threads)))
    file.copy(file.path(med_dir, "consensus.fasta"), final_fa, overwrite = TRUE)
  } else file.copy(file.path(flye_dir, "assembly.fasta"), final_fa, overwrite = TRUE)
  run_cmd("minimap2", c("-x", "asm5", "-t", as.character(threads), ref, final_fa), stdout = file.path(outdir, paste0(org, "_vs_ref.paf")))
  message(sprintf(">>> [%s] Assembly info:", org)); cat(readLines(file.path(flye_dir, "assembly_info.txt"), warn = FALSE), sep = "\n")
}

cmd_assemble <- function(opts) {
  for (r in c("reads", "org_bams", "outdir")) if (is.null(opts[[r]]) || !length(opts[[r]])) stop("Missing required option: --", gsub("_", "-", r))
  if (!file_nonempty(opts$reads)) stop("Missing or empty reads FASTQ: ", opts$reads)
  for (b in opts$org_bams) if (!file_nonempty(b)) stop("Missing or empty BAM: ", b)
  repo <- get_repo_root(.sd)
  cp_ref <- opts$cp_ref %nz% file.path(repo, "references", "Nitellopsis_obtusa_chloroplast_MW556321.1.fasta")
  mt_ref <- opts$mt_ref %nz% file.path(repo, "references", "Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta")
  depth <- as.numeric(opts$depth %nz% "150"); min_frac <- as.numeric(opts$min_aln_frac %nz% "0.5")
  threads <- as.integer(opts$threads %nz% "8"); no_polish <- isTRUE(opts$no_polish); ds_only <- isTRUE(opts$downsample_only)
  abs_out <- if (startsWith(opts$outdir, "/")) opts$outdir else file.path(getwd(), opts$outdir)
  if (!ds_only && grepl(" ", abs_out, fixed = TRUE)) stop("Flye cannot use output paths with spaces: ", abs_out)
  check_tools(c("samtools", if (!ds_only) c("flye", "minimap2", if (!no_polish) "medaka_consensus")))
  dir.create(opts$outdir, recursive = TRUE, showWarnings = FALSE)
  depth_tag <- downsample_organelles(opts$reads, opts$org_bams, opts$outdir, cp_ref, mt_ref, depth, min_frac, threads)
  if (!ds_only) {
    assemble_one("cpDNA", "192k", cp_ref, file.path(opts$outdir, sprintf("cpDNA_%s.fastq", depth_tag)), opts$outdir, depth_tag, threads, no_polish)
    assemble_one("mtDNA", "60k", mt_ref, file.path(opts$outdir, sprintf("mtDNA_%s.fastq", depth_tag)), opts$outdir, depth_tag, threads, no_polish)
    message(">>> Done! Organelle ", depth_tag, " assemblies saved under: ", opts$outdir)
  }
}

prepare_org_refs <- function(mito, chloro, ref_dir) {
  dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
  blast <- run_cmd("blastn", c("-query", chloro, "-subject", chloro, "-outfmt", "6 qstart qend sstart send length"), stdout = TRUE)
  blast <- blast[nzchar(blast)]; chloro_seq <- read_fasta_seq(chloro); mito_seq <- read_fasta_seq(mito)
  ir <- if (length(blast)) fread(text = paste(blast, collapse = "\n"), sep = "\t", header = FALSE, col.names = c("qs", "qe", "ss", "se", "len"))[ss > se & len >= 1000L & qs > se][order(-len)] else data.table()
  if (nrow(ir)) { message(sprintf("Chloroplast: second inverted repeat starts at %d; keeping 1-%d.", ir$qs[1L], ir$qs[1L] - 1L)); chloro_seq <- substr(chloro_seq, 1L, ir$qs[1L] - 1L) } else message("Chloroplast: no inverted repeat found; using the whole genome.")
  write_fasta_record("mito", mito_seq, file.path(ref_dir, "mito.fa")); write_fasta_record("chloro", chloro_seq, file.path(ref_dir, "chloro.fa"))
  org_fa <- file.path(ref_dir, "organelles.fa"); write_fasta_record("mito", mito_seq, org_fa); write_fasta_record("chloro", chloro_seq, org_fa, append = TRUE)
  run_cmd("samtools", c("faidx", org_fa)); list(org_fa = org_fa, mito_seq = mito_seq, chloro_seq = chloro_seq)
}

stage1_consensus <- function(clean_dir, outdir, mito, chloro, min_depth, min_qual, threads) {
  check_tools(c("minimap2", "medaka_consensus", "medaka", "samtools", "bcftools", "bgzip", "blastn", "mafft"))
  refs <- prepare_org_refs(mito, chloro, file.path(outdir, "ref"))
  fqs <- sort(Sys.glob(file.path(clean_dir, "barcode*", "barcode*_combined.fastq*")))
  fqs <- fqs[grepl("\\.fastq(\\.gz)?$", fqs)]
  if (!length(fqs)) stop("No barcode*/barcode*_combined.fastq files found in: ", clean_dir)
  unlink(file.path(outdir, "failed_barcodes.tsv"))
  for (fq in fqs) {
    bc <- sub("_combined\\.fastq(\\.gz)?$", "", basename(fq)); d <- file.path(outdir, bc)
    if (file_nonempty(file.path(d, "consensus.fa"))) { message(bc, ": done in an earlier run, skipping."); next }
    dir.create(d, recursive = TRUE, showWarnings = FALSE); message(">>> ", bc)
    err <- tryCatch({
    paf <- tempfile(fileext = ".paf")
    run_cmd("minimap2", c("-x", "map-ont", "-t", as.character(threads), refs$org_fa, fq), stdout = paf, stderr = FALSE)
    kept <- filter_paf_coverage(paf, min_cov = 0.5, primary_only = TRUE); unlink(paf)
    writeLines(kept$id, file.path(d, "organelle_ids.txt"))
    org_fq <- file.path(d, "organelle_reads.fastq"); stream_filter_fastq(fq, org_fq, kept$id)
    message(sprintf("  %d organelle reads", nrow(kept)))
    bam <- file.path(d, "medaka", "calls_to_draft.bam"); vcf <- file.path(d, "variants.vcf"); vgz <- paste0(vcf, ".gz")
    pvgz <- file.path(d, "variants_pass.vcf.gz"); bed <- file.path(d, "low_depth.bed"); mlog <- file.path(d, "medaka.log")
    run_shell(paste(
      sprintf("medaka_consensus -i %s -d %s -o %s -t %d > %s 2>&1", shQuote(org_fq), shQuote(refs$org_fa), shQuote(file.path(d, "medaka")), threads, shQuote(mlog)),
      sprintf("medaka vcf %s %s %s >> %s 2>&1", shQuote(file.path(d, "medaka", "consensus_probs.hdf")), shQuote(refs$org_fa), shQuote(vcf), shQuote(mlog)),
      sprintf("bcftools sort -Oz -o %s %s 2>/dev/null && bcftools index -f %s", shQuote(vgz), shQuote(vcf), shQuote(vgz)),
      sprintf("samtools depth -a -J %s | awk -v min=%d '$3 < min { print $1 \"\\t\" $2 - 1 \"\\t\" $2 }' > %s", shQuote(bam), min_depth, shQuote(bed)),
      sprintf("samtools depth -a -J %s | awk -v bc=%s '{ n[$1]++; s[$1]+=$3 } END { for (c in n) printf \"%%s\\t%%s\\t%%.1f\\n\", bc, c, s[c]/n[c] }' > %s", shQuote(bam), shQuote(bc), shQuote(file.path(d, "mean_depth.tsv"))),
      sprintf("bcftools view -H -e 'QUAL>=%g' %s | awk '{ print $1 \"\\t\" $2 - 1 \"\\t\" $2 - 1 + length($4) }' >> %s", min_qual, shQuote(vgz), shQuote(bed)),
      sprintf("bcftools view -i 'QUAL>=%g' -Oz -o %s %s && bcftools index -f %s", min_qual, shQuote(pvgz), shQuote(vgz), shQuote(pvgz)),
      sprintf("bcftools consensus -f %s -m %s %s 2>%s | awk -v bc=%s '/^>/ { print $0 \"_\" bc; next } { print }' > %s", shQuote(refs$org_fa), shQuote(bed), shQuote(pvgz), shQuote(file.path(d, "consensus.log")), shQuote(bc), shQuote(file.path(d, "consensus.fa"))),
      sep = " && "))
    unlink(org_fq); NULL
    }, error = function(e) conditionMessage(e))
    # Failed barcode: drop partial consensus, log, go on
    if (!is.null(err)) { unlink(file.path(d, c("consensus.fa", "organelle_reads.fastq"))); message("WARNING: ", bc, " skipped: ", err)
      cat(sprintf("%s\t%s\n", bc, gsub("[\t\n]+", " ", err)), file = file.path(outdir, "failed_barcodes.tsv"), append = TRUE) }
  }
  cfas <- sort(Sys.glob(file.path(outdir, "barcode*", "consensus.fa")))
  if (!length(cfas)) stop("No barcode consensus built (see ", file.path(outdir, "failed_barcodes.tsv"), ")")
  for (org in c("mito", "chloro")) {
    all_fa <- file.path(outdir, paste0(org, "_all.fa"))
    write_fasta_record("reference", refs[[paste0(org, "_seq")]], all_fa)
    for (cf in cfas) {
      ln <- readLines(cf, warn = FALSE); hdr <- which(startsWith(ln, ">")); hit <- hdr[startsWith(ln[hdr], paste0(">", org, "_"))]
      if (length(hit)) { nxt <- c(hdr[-1L] - 1L, length(ln))[match(hit[1L], hdr)]; cat(c(sub(paste0("^>", org, "_"), ">", ln[hit[1L]]), ln[(hit[1L] + 1L):nxt]), sep = "\n", file = all_fa, append = TRUE) }
    }
    message(">>> Aligning ", org, "...")
    run_cmd("mafft", c("--auto", "--thread", as.character(threads), "--quiet", all_fa), stdout = file.path(outdir, paste0(org, "_aligned.fa")))
  }
  writeLines(sort(unlist(lapply(Sys.glob(file.path(outdir, "barcode*", "mean_depth.tsv")), readLines, warn = FALSE))), file.path(outdir, "mean_depth.tsv"))
}

read_aln <- function(f) {
  ln <- readLines(f, warn = FALSE); hdr <- grep("^>", ln)
  seqs <- mapply(function(s, e) paste(ln[s:e], collapse = ""), hdr + 1L, c(hdr[-1L] - 1L, length(ln)))
  m <- do.call(rbind, strsplit(toupper(seqs), "")); rownames(m) <- sub("^>", "", ln[hdr]); m
}

compare_organelle <- function(org, outdir) {
  m <- read_aln(file.path(outdir, paste0(org, "_aligned.fa"))); ref <- m["reference", ]
  ref_pos <- cumsum(ref != "-"); s_ref <- ref[ref != "-"]
  run_lens <- if (length(s_ref)) { r <- rle(s_ref); rep(r$lengths, r$lengths) } else integer(0)
  run_near <- function(j) { p <- ref_pos[j]; if (!length(s_ref)) 0L else max(run_lens[max(1L, p - 1L):min(length(s_ref), p + 1L)]) }
  var_cols <- which(apply(m, 2L, function(x) length(unique(x[x %in% c("A", "C", "G", "T", "-")])) > 1L))
  events <- list()
  for (j in var_cols) {
    is_indel <- any(m[, j] == "-"); last <- if (length(events)) events[[length(events)]] else NULL
    if (is_indel && !is.null(last) && last$type == "indel" && j == max(last$cols) + 1L) events[[length(events)]]$cols <- c(last$cols, j)
    else events[[length(events) + 1L]] <- list(type = if (is_indel) "indel" else "SNP", cols = j)
  }
  side <- function(row, cols) { b <- row[cols][row[cols] != "-"]; if (length(b)) b[1L] else "N" }
  tab <- do.call(rbind, lapply(events, function(e) {
    left <- apply(m, 1L, side, cols = rev(seq_len(min(e$cols) - 1L)))
    right <- apply(m, 1L, side, cols = seq(max(e$cols) + 1L, length.out = min(50L, ncol(m) - max(e$cols))))
    alleles <- apply(m[, e$cols, drop = FALSE], 1L, function(x) if (any(x == "N")) "N" else { a <- paste(x[x != "-"], collapse = ""); if (a == "") "-" else a })
    if (e$type == "indel") alleles[left == "N" | right == "N"] <- "N"
    flag <- if (e$type == "indel" && run_near(min(e$cols)) >= 4L) "homopolymer" else ""
    data.frame(organelle = org, ref_position = ref_pos[min(e$cols)], type = e$type, flag = flag, t(alleles), check.names = FALSE)
  }))
  if (is.null(tab)) tab <- data.frame()
  write.table(tab, file.path(outdir, paste0(org, "_variable_sites.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  samples <- rownames(m); n <- length(samples); snp <- indel <- matrix(0, n, n, dimnames = list(samples, samples))
  if (nrow(tab) > 0L) for (a in seq_len(n)) for (b in seq_len(n)) {
    ok <- tab[[samples[a]]] != "N" & tab[[samples[b]]] != "N" & tab[[samples[a]]] != tab[[samples[b]]]
    snp[a, b] <- sum(ok & tab$type == "SNP"); indel[a, b] <- sum(ok & tab$type == "indel")
  }
  write.table(snp, file.path(outdir, paste0(org, "_snp_differences.tsv")), sep = "\t", quote = FALSE, col.names = NA)
  write.table(indel, file.path(outdir, paste0(org, "_indel_differences.tsv")), sep = "\t", quote = FALSE, col.names = NA)
  total <- snp + indel
  if (sum(total) > 0 && n >= 3L) {
    png(file.path(outdir, paste0(org, "_tree.png")), width = 800, height = 600)
    plot(ape::nj(as.dist(total)), type = "unrooted", main = paste(org, "- SNP + indel differences"), cex = 1.1)
    ape::add.scale.bar(); invisible(dev.off())
  }
  list(org = org, sites = nrow(tab), snps = sum(tab$type == "SNP"), indels = sum(tab$type == "indel"),
       homopolymer = sum(tab$flag == "homopolymer"), trusted = rowSums(m %in% c("A", "C", "G", "T") | m == "-") / ncol(m))
}

cmd_compare <- function(opts) {
  if (is.null(opts$outdir) || !nzchar(opts$outdir)) stop("Missing required option: -o/--outdir")
  repo <- get_repo_root(.sd)
  mito <- opts$mito %nz% file.path(repo, "references", "Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta")
  chloro <- opts$chloro %nz% file.path(repo, "references", "Nitellopsis_obtusa_chloroplast_MW556321.1.fasta")
  min_depth <- as.integer(opts$min_depth %nz% "10"); min_qual <- as.numeric(opts$min_qual %nz% "10"); threads <- as.integer(opts$threads %nz% "8")
  if (!is.null(opts$clean) && nzchar(opts$clean)) stage1_consensus(opts$clean, opts$outdir, mito, chloro, min_depth, min_qual, threads)
  res <- lapply(c("mito", "chloro"), compare_organelle, outdir = opts$outdir)
  depth <- read.delim(file.path(opts$outdir, "mean_depth.tsv"), header = FALSE, col.names = c("barcode", "organelle", "depth"))
  lines_out <- c(vapply(res, function(r) sprintf("%s: %d variable sites (%d SNPs, %d indels; %d indels next to homopolymers)", r$org, r$sites, r$snps, r$indels, r$homopolymer), ""),
                 "", "Mean depth and share of sequence trusted (not N):")
  for (bc in sort(unique(depth$barcode))) { d <- depth[depth$barcode == bc, ]; lines_out <- c(lines_out, sprintf("  %s  mito %5.0fx %5.1f%%   chloro %5.0fx %5.1f%%", bc, d$depth[d$organelle == "mito"], 100 * res[[1L]]$trusted[bc], d$depth[d$organelle == "chloro"], 100 * res[[2L]]$trusted[bc])) }
  cat(paste0(lines_out, "\n"), sep = ""); writeLines(lines_out, file.path(opts$outdir, "summary.txt")); cat("Tables and trees saved in", opts$outdir, "\n")
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  if (!length(argv) || argv[1L] %in% c("-h", "--help")) { usage(); quit(status = 0L) }
  cmd <- argv[1L]
  if (cmd == "assemble") {
    opts <- parse_cli(argv[-1L], aliases = c(r = "reads", reads_fastq = "reads", o = "outdir", out_dir = "outdir", d = "depth", target_depth = "depth", t = "threads"),
                      bool_flags = c("no_polish", "downsample_only"), multi_flags = "org_bams")
    if (isTRUE(opts$help)) { usage("assemble"); quit(status = 0L) } else cmd_assemble(opts)
  } else if (cmd == "compare") {
    opts <- parse_cli(argv[-1L], aliases = c(i = "clean", o = "outdir", m = "mito", c = "chloro", d = "min_depth", q = "min_qual", t = "threads"))
    if (isTRUE(opts$help)) { usage("compare"); quit(status = 0L) } else cmd_compare(opts)
  } else stop("Unknown subcommand: ", cmd, " (expected 'assemble' or 'compare')")
}

if (sys.nframe() == 0L) main()
