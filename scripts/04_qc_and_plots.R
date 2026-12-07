#!/usr/bin/env Rscript
# QC, genome size estimation, read-type/GC profiling, and nuclear functional binning.
suppressWarnings(suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales); library(patchwork)
}))

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  sd <- if (length(f)) dirname(normalizePath(gsub("~+~", " ", f[1L], fixed = TRUE), mustWork = FALSE)) else getwd()
  hp <- file.path(sd, "helpers.R")
  if (!file.exists(hp)) hp <- file.path(sd, "scripts", "helpers.R")
  suppressWarnings(source(hp, local = FALSE))
})
prepend_conda_path()

usage <- function() {
  cat(
    "Usage: Rscript 04_qc_and_plots.R <genome-size|read-types|nuclear-bins> [options]\n\n",
    "Subcommands:\n",
    "  genome-size   Probe depth + optional Kraken2 filter + peak-based genome size estimate\n",
    "    -r/--reads <fq(.gz)>  -m/--mito <fa>  -c/--chloro <fa>  -o/--outdir <dir>\n",
    "    -t/--threads <8>  -n/--n-nuclear <3000>  --n-mito <200>  -s/--seed <42>  --window <200>\n",
    "    --kraken-db <dir>  -C/--confidence <0.1>  -w/--clean-fastq <fq(.gz)>\n",
    "    --repeat-fold <2.5>  --max-repeat-frac <0.2>  --estimate-only  -h/--help\n",
    "  read-types    Aggregate organelle BAMs + Run1/Run2 DIAMOND labels and plot counts/%GC\n",
    "    -d/--data-dir <dir> (default: $CHAROPHYTE_DATA_DIR or '.')  -o/--outdir <dir>  --plot-only  -h/--help\n",
    "  nuclear-bins  Functional binning of nuclear contigs/reads + summary figure\n",
    "    -i/--input <fa(.gz)>  --diamond-tsv <tsv(.gz)> | --diamond-db <dmnd>\n",
    "    -o/--outdir <dir>  --min-pident <30>  -t/--threads <8>  -h/--help\n",
    sep = ""
  )
}

run_probe_depth_and_kraken <- function(opts) {
  od <- opts$outdir %nz% stop("Missing -o/--outdir")
  reads <- opts$reads %nz% stop("Missing -r/--reads"); mito <- opts$mito %nz% stop("Missing -m/--mito"); chloro <- opts$chloro %nz% stop("Missing -c/--chloro")
  for (p in c(reads, mito, chloro)) if (!file_nonempty(p)) stop("Missing/empty input: ", p)
  check_tools(c("minimap2", "awk", "sort", "gzip"))
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  threads <- as.integer(opts$threads %||% "8"); n_nuc <- as.integer(opts$n_nuclear %||% "3000")
  n_mito <- as.integer(opts$n_mito %||% "200"); seed <- as.integer(opts$seed %||% "42"); win <- as.integer(opts$window %||% "200")
  rd <- paste(if (endsWith(reads, ".gz")) "gzip -dc" else "cat", shQuote(reads))
  org_fa <- file.path(od, "organelles.fa"); rl_tsv <- file.path(od, "read_lengths.tsv"); org_tsv <- file.path(od, "organelle_reads.tsv")
  pr_tsv <- file.path(od, "probes.tsv"); pr_fa <- file.path(od, "probes.fa"); ov_gz <- file.path(od, "probe_overlaps.tsv.gz")
  ph_tsv <- file.path(od, "probe_hits.tsv"); pw_tsv <- file.path(od, "probe_windows.tsv")
  pd_tsv <- file.path(od, "probe_depth.tsv"); sm_tsv <- file.path(od, "summary.tsv")

  run_shell(sprintf("awk '/^>/{print \">mito_\" substr($1,2); next} {print}' %s > %s && awk '/^>/{print \">chloro_\" substr($1,2); next} {print}' %s >> %s",
                    shQuote(mito), shQuote(org_fa), shQuote(chloro), shQuote(org_fa)))
  mito_len <- sum(nchar(read_fasta_seq(mito)))
  run_shell(sprintf("%s | awk 'NR%%4==1{id=substr($1,2)} NR%%4==2{print id\"\\t\"length($0)}' > %s", rd, shQuote(rl_tsv)))
  run_shell(sprintf("minimap2 -x map-ont -t %d %s <(%s) 2> %s | awk -F'\\t' '$0~/tp:A:P/{a[$1]+=$4-$3; l[$1]=$2; t[$1]=($6~/^mito_/)?\"mito\":\"chloro\"; if($6~/^mito_/) ms[$1]+=$9-$8} END{for(r in a) if(a[r]>=0.5*l[r]) print r\"\\t\"l[r]\"\\t\"t[r]\"\\t\"(ms[r]+0)}' > %s",
                    threads, shQuote(org_fa), rd, shQuote(file.path(od, "minimap2_organelle.log")), shQuote(org_tsv)))
  run_shell(sprintf("awk -F'\\t' -v seed=%d -v mn=5000 -v mx=15000 'BEGIN{srand(seed)} FILENAME==ARGV[1]{o[$1]=$3; next} $2>=mn&&$2<=mx{c=($1 in o)?o[$1]:\"nuclear\"; if(c!=\"chloro\") print rand()\"\\t\"$1\"\\t\"c}' %s %s | sort -k1,1g | awk -F'\\t' -v nn=%d -v nm=%d '$3==\"nuclear\"&&n<nn{print $2\"\\tnuclear\"; n++} $3==\"mito\"&&m<nm{print $2\"\\tmito\"; m++}' > %s",
                    seed, shQuote(org_tsv), shQuote(rl_tsv), n_nuc, n_mito, shQuote(pr_tsv)))
  run_shell(sprintf("%s | awk -v ids=%s 'BEGIN{while((getline l<ids)>0){split(l,f,\"\\t\"); w[f[1]]=1}} NR%%4==1{id=substr($1,2); k=(id in w)} NR%%4==2&&k{print \">\"id; print}' > %s",
                    rd, shQuote(pr_tsv), shQuote(pr_fa)))
  run_shell(sprintf("minimap2 -x ava-ont --dual=yes -t %d %s <(%s) 2> %s | awk -F'\\t' '{print $6\"\\t\"$8\"\\t\"$9}' | gzip > %s",
                    threads, shQuote(pr_fa), rd, shQuote(file.path(od, "minimap2_probes.log")), shQuote(ov_gz)))
  run_shell(sprintf("gzip -dc %s | awk -F'\\t' '{s[$1]+=$3-$2; n[$1]++} END{for(t in s) print t\"\\t\"s[t]\"\\t\"n[t]}' > %s", shQuote(ov_gz), shQuote(ph_tsv)))
  run_shell(sprintf("gzip -dc %s | awk -F'\\t' -v w=%d -v lens=%s -v ids=%s 'BEGIN{while((getline l<ids)>0){split(l,f,\"\\t\"); c[f[1]]=f[2]} while((getline l<lens)>0){split(l,f,\"\\t\"); if(f[1] in c) len[f[1]]=f[2]}} {for(i=int($2/w); i*w<$3; i++){s=(i*w>$2)?i*w:$2; e=((i+1)*w<$3)?(i+1)*w:$3; cov[$1 SUBSEP i]+=e-s}} END{print \"probe\\tclass\\twindow\\twidth\\tdepth\"; for(p in len) for(i=0; i*w<len[p]; i++){wd=((i+1)*w<len[p])?w:len[p]-i*w; printf \"%%s\\t%%s\\t%%d\\t%%d\\t%%.3f\\n\", p, c[p], i, wd, cov[p SUBSEP i]/wd}}' > %s",
                    shQuote(ov_gz), win, shQuote(rl_tsv), shQuote(pr_tsv), shQuote(pw_tsv)))
  run_shell(sprintf("awk -F'\\t' 'FILENAME==ARGV[1]{s[$1]=$2; n[$1]=$3; next} FILENAME==ARGV[2]{c[$1]=$2; next} ($1 in c){printf \"%%s\\t%%s\\t%%d\\t%%d\\t%%d\\t%%.4f\\n\", $1, c[$1], $2, s[$1]+0, n[$1]+0, (s[$1]+0)/$2}' %s %s %s | awk 'BEGIN{print \"probe\\tclass\\tlength\\taligned_bases\\toverlaps\\tdepth\"}{print}' > %s",
                    shQuote(ph_tsv), shQuote(pr_tsv), shQuote(rl_tsv), shQuote(pd_tsv)))
  run_shell(sprintf("awk -F'\\t' -v mlen=%d 'FILENAME==ARGV[1]{if($3==\"mito\"){mb+=$2; ms+=$4} else cb+=$2; next} {tb+=$2; nr++} END{printf \"total_reads\\t%%d\\ntotal_bases\\t%%d\\nmito_bases\\t%%d\\nchloro_bases\\t%%d\\nnuclear_bases\\t%%d\\nmito_length\\t%%d\\nmito_true_depth\\t%%.4f\\n\", nr, tb, mb, cb, tb-mb-cb, mlen, ms/mlen}' %s %s > %s",
                    mito_len, shQuote(org_tsv), shQuote(rl_tsv), shQuote(sm_tsv)))

  kdb <- opts$kraken_db %||% ""
  if (nzchar(kdb)) {
    if (!file_nonempty(file.path(kdb, "hash.k2d"))) stop("No Kraken2 database in ", kdb)
    check_tools("kraken2")
    krep <- file.path(od, "kraken_report.txt"); kcls <- file.path(od, "kraken_classified.tsv")
    ctaxa <- file.path(od, "contaminant_taxa.tsv"); creads <- file.path(od, "contaminant_reads.tsv")
    run_shell(sprintf("kraken2 --db %s --threads %d --confidence %s --report %s %s 2> %s | awk -F'\\t' '$1==\"C\"{print $2\"\\t\"$3\"\\t\"$4}' > %s",
                      shQuote(kdb), threads, shQuote(opts$confidence %||% "0.1"), shQuote(krep), shQuote(reads), shQuote(file.path(od, "kraken2.log")), shQuote(kcls)))
    run_shell(sprintf("awk -F'\\t' 'BEGIN{b[\"Bacteria\"]=b[\"Archaea\"]=b[\"Viruses\"]=b[\"Fungi\"]=b[\"Homo sapiens\"]=1} {nm=$6; match(nm,/^ */); d=RLENGTH/2; sub(/^ +/,\"\",nm); g[d]=(nm in b)?nm:(d>0?g[d-1]:\"\"); if(g[d]!=\"\") print $5\"\\t\"g[d]}' %s > %s",
                      shQuote(krep), shQuote(ctaxa)))
    run_shell(sprintf("awk -F'\\t' 'FILENAME==ARGV[1]{o[$1]=1; next} FILENAME==ARGV[2]{g[$1]=$2; next} ($2 in g)&&!($1 in o){print $1\"\\t\"$3\"\\t\"g[$2]}' %s %s %s | awk 'BEGIN{print \"read\\tlength\\tgroup\"}{print}' > %s",
                      shQuote(org_tsv), shQuote(ctaxa), shQuote(kcls), shQuote(creads)))
    run_shell(sprintf("awk -F'\\t' 'NR>1{n[$3]++; b[$3]+=$2} END{for(g in n) printf \"%%s\\t%%d reads\\t%%.1f Mb\\n\", g, n[g], b[g]/1e6}' %s | sort -t$'\\t' -k3,3gr > %s",
                      shQuote(creads), shQuote(file.path(od, "contaminant_summary.txt"))))
    cfq <- opts$clean_fastq %||% ""
    if (nzchar(cfq)) run_shell(sprintf("%s | awk -v ids=%s 'BEGIN{while((getline l<ids)>0){split(l,f,\"\\t\"); bad[f[1]]=1}} NR%%4==1{k=!(substr($1,2) in bad)} k' %s > %s",
                                       rd, shQuote(creads), if (endsWith(cfq, ".gz")) "| gzip" else "", shQuote(cfq)))
  }
}

estimate_genome_size <- function(od, repeat_fold = 2.5, max_repeat_frac = 0.2) {
  win <- fread(file.path(od, "probe_windows.tsv"), sep = "\t", header = TRUE, data.table = FALSE, showProgress = FALSE)
  simple <- fread(file.path(od, "probe_depth.tsv"), sep = "\t", header = TRUE, data.table = FALSE, showProgress = FALSE)
  sm <- fread(file.path(od, "summary.tsv"), sep = "\t", header = FALSE, col.names = c("key", "value"), data.table = FALSE, showProgress = FALSE)
  val <- function(k) as.numeric(sm$value[sm$key == k])
  nuclear_bases <- val("nuclear_bases"); mito_true_depth <- val("mito_true_depth")
  cont_file <- file.path(od, "contaminant_reads.tsv")
  cont_bases <- 0; cont_probes <- character(0)
  if (file.exists(cont_file)) {
    cont <- fread(cont_file, sep = "\t", header = TRUE, data.table = FALSE, showProgress = FALSE)
    cont_bases <- sum(as.numeric(cont$length)); nuclear_bases <- nuclear_bases - cont_bases
    cont_probes <- intersect(unique(win$probe[win$class == "nuclear"]), cont$read)
    win <- win[!(win$probe %in% cont_probes), ]; simple <- simple[!(simple$probe %in% cont_probes), ]
  }
  peak_depth <- function(d) { d <- d[d > 0]; dens <- density(log(d)); exp(dens$x[which.max(dens$y)]) }
  nuc_win <- win[win$class == "nuclear", ]
  probe_median <- tapply(nuc_win$depth, nuc_win$probe, median)
  mito_median <- tapply(win$depth[win$class == "mito"], win$probe[win$class == "mito"], median)
  nuc_win$is_repeat <- nuc_win$depth > repeat_fold * peak_depth(probe_median)
  repeat_frac <- tapply(nuc_win$is_repeat, nuc_win$probe, mean)
  clean <- names(repeat_frac)[repeat_frac <= max_repeat_frac]
  clean_depth <- probe_median[clean]
  repeat_share <- sum(nuc_win$width[nuc_win$is_repeat]) / sum(nuc_win$width)
  detection <- function(m) median(m) / mito_true_depth
  genome_size <- function(nuc_d, mito_d) nuclear_bases / (peak_depth(nuc_d) / detection(mito_d))
  est <- genome_size(clean_depth, mito_median)
  set.seed(1)
  boot <- replicate(1000, genome_size(sample(clean_depth, replace = TRUE), sample(mito_median, replace = TRUE)))
  ci <- quantile(boot, c(0.025, 0.975))
  fmt <- function(x) if (x >= 1e9) sprintf("%.2f Gb", x / 1e9) else sprintf("%.1f Mb", x / 1e6)
  est_simple <- nuclear_bases / (peak_depth(simple$depth[simple$class == "nuclear"]) / detection(mito_median))
  est_window <- genome_size(probe_median, mito_median); pk <- peak_depth(clean_depth)
  lines_out <- c(
    if (file.exists(cont_file)) c(paste("Contaminant bases removed:       ", fmt(cont_bases)), sprintf("Contaminant probes removed:       %d", length(cont_probes))),
    paste("Nuclear bases:                   ", fmt(nuclear_bases)), sprintf("Nuclear probes:                   %d", length(probe_median)),
    sprintf("  left out as repeat-rich:        %d (>%.0f%% of windows above %.1fx single-copy)", length(probe_median) - length(clean), 100 * max_repeat_frac, repeat_fold),
    sprintf("  clean probes used:              %d", length(clean)), sprintf("Single-copy depth (clean peak):   %.2fx", pk),
    sprintf("True mito depth:                  %.1fx", mito_true_depth), sprintf("Mito probe depth (median):        %.1fx", median(mito_median)),
    sprintf("Detection rate:                   %.2f", detection(mito_median)), sprintf("Corrected single-copy depth:      %.2fx", pk / detection(mito_median)),
    sprintf("High-copy repeat share (rough):   %.0f%%", 100 * repeat_share), "",
    sprintf("ESTIMATED GENOME SIZE:            %s (95%% interval %s to %s)", fmt(est), fmt(ci[1]), fmt(ci[2])),
    if (pk < 3) "WARNING: single-copy depth is below 3x (no clear peak). Do not trust this estimate.", "",
    "Comparison (usually smaller, because repeats inflate depth there):",
    paste("  whole-probe depth method:      ", fmt(est_simple)), paste("  window median, no flagging:    ", fmt(est_window))
  )
  cat(paste0(lines_out, "\n"), sep = ""); writeLines(lines_out, file.path(od, "genome_size_estimate.txt"))
  all_d <- probe_median[probe_median > 0]; lim <- quantile(all_d, 0.98)
  p_df <- rbind(data.table(depth = all_d[all_d <= lim], grp = "All probes"),
                data.table(depth = clean_depth[clean_depth > 0 & clean_depth <= lim], grp = "Clean probes"))
  p <- ggplot(p_df, aes(depth, fill = grp)) + geom_histogram(bins = 120, position = "identity", color = "white", linewidth = 0.15) +
    geom_vline(xintercept = pk, color = "#DC2626", linewidth = 0.9) + scale_fill_manual(values = c("All probes" = "grey85", "Clean probes" = "steelblue"), name = NULL) +
    annotate("text", x = pk, y = Inf, label = sprintf("Single-copy peak %.2fx", pk), hjust = -0.08, vjust = 1.6, color = "#DC2626", size = 3.5) +
    labs(title = "Median window depth of nuclear probe reads", x = "Depth (x)", y = "Probes") + theme_minimal(base_size = 11) + theme(legend.position = "top")
  ggsave(file.path(od, "nuclear_probe_depth.png"), p, width = 9, height = 5.5, dpi = 120, bg = "white")
}

hist_quantile <- function(counts, n_tot, q) {
  if (n_tot <= 0) return(0)
  tgt <- q * (n_tot - 1); lo <- floor(tgt); hi <- min(lo + 1, n_tot - 1); frac <- tgt - lo
  nz <- which(counts > 0); cs <- cumsum(counts[nz])
  ((nz[which(cs > lo)[1L]] - 1L) / 10) + frac * (((nz[which(cs > hi)[1L]] - 1L) / 10) - ((nz[which(cs > lo)[1L]] - 1L) / 10))
}

summarize_read_types <- function(data_dir, out_tsv) {
  check_tools(c("samtools", "awk", "gzip"))
  r1_org <- file.path(data_dir, "angel_assembly_pooled/genome_size/organelle_reads.tsv")
  r2_org <- file.path(data_dir, "angel_run2_pooled/Decontam/pooled/pooled.organelle.ids")
  r1_bam <- file.path(data_dir, "angel_coassembly_r1_r2/analysis/org_r1.bam")
  r2_bam <- file.path(data_dir, "angel_coassembly_r1_r2/analysis/org_r2.bam")
  r2_lbl <- file.path(data_dir, "angel_run2_pooled/Decontam/pooled/pooled.labels.tsv.gz")
  r1_lbls <- sort(Sys.glob(file.path(data_dir, "nuclear_blast/labels/barcode*.labels.tsv.gz")))
  for (p in c(r1_org, r2_org, r1_bam, r2_bam, r2_lbl)) if (!file_nonempty(p)) stop("Missing input: ", p)
  if (!length(r1_lbls)) stop("No Run 1 label files under ", data_dir)

  tmp_agg <- tempfile(fileext = ".tsv"); on.exit(unlink(tmp_agg), add = TRUE)
  bam_awk <- paste0(
    "FILENAME==ARGV[1]{split($0,f,\"\\t\"); a[f[1]]=1; next} ",
    "{q=$1; r=$3; if(!(q in a)||(q in s)) next; ",
    "l=(r==\"MW556321.1\")?\"Chloroplast (cpDNA)\":((r==\"MW556320.1\")?\"Mitochondrion (mtDNA)\":\"\"); if(l==\"\") next; ",
    "sq=toupper($10); gc=gsub(/[GC]/,\"\",sq); acgt=gc+gsub(/[AT]/,\"\",sq); if(!acgt) next; s[q]=1; ",
    "idx=int((gc/acgt)*1000+0.5); if(idx<0)idx=0; if(idx>1000)idx=1000; rd[l]++; bp[l]+=acgt; gcb[l]+=gc; h[l,idx]++} ",
    "END{for(l in rd) printf \"S\\t%s\\t%d\\t%.0f\\t%.0f\\n\",l,rd[l],bp[l],gcb[l]; for(k in h){split(k,p,SUBSEP); printf \"H\\t%s\\t%d\\t%d\\n\",p[1],p[2],h[k]}}"
  )
  lbl_awk <- paste0(
    "NR==1{for(i=1;i<=NF;i++) c[$i]=i; cg=c[\"group\"]; cgc=c[\"gc\"]; cl=c[\"length\"]; ck=c[\"kept_as\"]; next} ",
    "$cg==\"group\"&&$cgc==\"gc\"{next} ",
    "{g=$cg; if(g==\"too_short\") next; gc=$cgc+0; ln=$cl+0; ka=(ck>0)?$ck:\"\"; ",
    "if(g==\"no_hit\") l=(r2?(ka==\"nohit_kept\"||(ka==\"\"&&gc<0.55)):(gc<0.575))?\"Plant nuclear (unannotated, low GC)\":\"Unclassified high-GC (no_hit)\"; ",
    "else if(g==\"Viridiplantae\") l=\"Plant nuclear (Viridiplantae)\"; else if(g==\"Other_eukaryote\") l=\"Other eukaryotes\"; ",
    "else if(g==\"Eukaryota_mixed\"||g==\"mixed\") l=\"Mixed / ambiguous\"; else l=g; ",
    "idx=int(gc*1000+0.5); if(idx<0)idx=0; if(idx>1000)idx=1000; rd[l]++; bp[l]+=ln; gcb[l]+=ln*gc; h[l,idx]++} ",
    "END{for(l in rd) printf \"S\\t%s\\t%d\\t%.0f\\t%.6f\\n\",l,rd[l],bp[l],gcb[l]; for(k in h){split(k,p,SUBSEP); printf \"H\\t%s\\t%d\\t%d\\n\",p[1],p[2],h[k]}}"
  )
  for (bm in list(list(r1_bam, r1_org), list(r2_bam, r2_org)))
    run_shell(sprintf("samtools view -F 2308 %s | awk -F'\\t' %s %s - >> %s", shQuote(bm[[1L]]), shQuote(bam_awk), shQuote(bm[[2L]]), shQuote(tmp_agg)))
  run_shell(sprintf("gzip -dc %s | awk -F'\\t' -v r2=0 %s >> %s", paste(shQuote(r1_lbls), collapse = " "), shQuote(lbl_awk), shQuote(tmp_agg)))
  run_shell(sprintf("gzip -dc %s | awk -F'\\t' -v r2=1 %s >> %s", shQuote(r2_lbl), shQuote(lbl_awk), shQuote(tmp_agg)))

  raw <- fread(tmp_agg, sep = "\t", header = FALSE, fill = TRUE, quote = "", showProgress = FALSE)
  s_dt <- raw[V1 == "S", .(reads = sum(as.numeric(V3)), total_bp = sum(as.numeric(V4)), gc_bp = sum(as.numeric(V5))), by = .(type = V2)][order(-reads)]
  h_dt <- raw[V1 == "H", .(cnt = sum(as.numeric(V4))), by = .(type = V2, bin = as.integer(V3))]
  bmap <- c("Plant nuclear (unannotated, low GC)" = "Host nuclear", "Plant nuclear (Viridiplantae)" = "Host nuclear",
            "Chloroplast (cpDNA)" = "Host organelle", "Mitochondrion (mtDNA)" = "Host organelle",
            "Bacteria" = "Bacteria & high-GC", "Unclassified high-GC (no_hit)" = "Bacteria & high-GC",
            "Metazoa" = "Other taxa", "Other eukaryotes" = "Other taxa", "Mixed / ambiguous" = "Other taxa",
            "Archaea" = "Other taxa", "Fungi" = "Other taxa", "Viruses" = "Other taxa")
  tot_r <- sum(s_dt$reads)
  qs <- rbindlist(lapply(seq_len(nrow(s_dt)), function(i) {
    v <- numeric(1001L); sub <- h_dt[type == s_dt$type[i]]; v[sub$bin + 1L] <- sub$cnt; nr <- s_dt$reads[i]
    data.table(med = hist_quantile(v, nr, 0.5), q25 = hist_quantile(v, nr, 0.25), q75 = hist_quantile(v, nr, 0.75))
  }))
  out <- data.table(
    type = s_dt$type, broad_group = unname(bmap[s_dt$type]), reads = as.integer(s_dt$reads),
    pct_reads = sprintf("%.3f", s_dt$reads / tot_r * 100), total_bp = sprintf("%.0f", s_dt$total_bp), mb = sprintf("%.3f", s_dt$total_bp / 1e6),
    mean_gc_pct = sprintf("%.2f", ifelse(s_dt$total_bp > 0, s_dt$gc_bp / s_dt$total_bp * 100, 0)),
    median_gc_pct = sprintf("%.2f", qs$med), q25_gc_pct = sprintf("%.2f", qs$q25), q75_gc_pct = sprintf("%.2f", qs$q75)
  )
  dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  fwrite(out, out_tsv, sep = "\t", quote = FALSE)
  cat(sprintf("Wrote %s (%s classified reads)\n", out_tsv, comma(tot_r)))
}

plot_read_types <- function(in_tsv, out_png) {
  df <- fread(in_tsv, sep = "\t", header = TRUE, showProgress = FALSE)[order(reads)]
  df[, `:=`(type = factor(type, levels = type), broad_group = factor(broad_group, levels = c("Host nuclear", "Host organelle", "Bacteria & high-GC", "Other taxa")),
            count_label = fifelse(reads >= 1e6, sprintf("%.2fM", reads / 1e6), fifelse(reads >= 1e3, sprintf("%.1fk", reads / 1e3), comma(reads))),
            gc_label = sprintf("%.1f%%", mean_gc_pct))]
  pal <- c("Host nuclear" = "#2E7D32", "Host organelle" = "#66BB6A", "Bacteria & high-GC" = "#D95F02", "Other taxa" = "#7570B3")
  bt <- theme_minimal(base_size = 11) + theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#E5E7EB", linewidth = 0.4), plot.title = element_text(face = "bold", size = 11.5, hjust = 0),
    axis.title.x = element_text(size = 10, margin = margin(t = 6)), axis.text = element_text(color = "#1F2937", size = 9.5))
  p1 <- ggplot(df, aes(reads, type, fill = broad_group)) + geom_col(width = 0.72, alpha = 0.92) +
    geom_text(aes(label = count_label), hjust = -0.12, size = 3.2, color = "#111827") + scale_fill_manual(values = pal, name = "Category") +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale()), expand = expansion(mult = c(0, 0.22))) +
    scale_y_discrete(expand = expansion(add = c(0.6, 0.95))) + labs(title = "Number of Reads", x = "Read count", y = NULL) + bt +
    theme(axis.text.y = element_text(size = 9.8, color = "#111827"), plot.margin = margin(6, 10, 6, 6))
  p2 <- ggplot(df, aes(y = type, color = broad_group)) + annotate("rect", xmin = 55, xmax = 57.5, ymin = -Inf, ymax = Inf, fill = "#9CA3AF", alpha = 0.16) +
    geom_vline(xintercept = 55, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
    geom_segment(aes(x = q25_gc_pct, xend = q75_gc_pct, yend = type), linewidth = 1.6, alpha = 0.65) + geom_point(aes(x = mean_gc_pct), size = 3.0) +
    geom_label(aes(x = mean_gc_pct, label = gc_label), vjust = -0.55, size = 3.1, color = "#111827", fill = alpha("white", 0.85), linewidth = 0, label.padding = unit(0.08, "lines"), show.legend = FALSE) +
    annotate("text", x = 58.2, y = as.character(df$type[1L]), label = "GC cutoff\n(55–57.5%)", hjust = 0, vjust = 0.5, size = 2.8, color = "#4B5563", lineheight = 0.95) +
    scale_color_manual(values = pal, guide = "none") + scale_y_discrete(expand = expansion(add = c(0.6, 0.95))) +
    scale_x_continuous(limits = c(15, 74), breaks = seq(20, 70, by = 10), labels = function(x) paste0(x, "%")) +
    labs(title = "GC Content (%GC)", x = "Base-weighted mean %GC (bar = read IQR)", y = NULL) + bt +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(6, 8, 6, 6))
  comb <- (p1 + p2) + plot_layout(widths = c(1.35, 1), guides = "collect") + plot_annotation(
    title = "Nitellopsis obtusa (Run 1 + Run 2): Read Counts and %GC by Type",
    subtitle = paste0("Pooled Nanopore reads across ", comma(sum(df$reads)), " classified reads (organelle BAMs + DIAMOND UniRef50 query labels)"),
    caption = "Note: Pre-filtered reference contaminants (Kraken2/mussel/contam DB) and short fragments (<200 bp / <500 bp) are excluded.\nno_hit reads are split at each run's calibrated GC cutoff (57.5% in Run 1, 55.0% in Run 2).",
    theme = theme(plot.title = element_text(face = "bold", size = 13.5, color = "#111827"), plot.subtitle = element_text(size = 10, color = "#374151", margin = margin(b = 8)),
                  plot.caption = element_text(size = 8.5, color = "#4B5563", hjust = 0, margin = margin(t = 8)), legend.position = "bottom",
                  legend.title = element_text(face = "bold", size = 9.5), legend.text = element_text(size = 9.5)))
  ggsave(out_png, comb, width = 11.5, height = 6.2, dpi = 300, bg = "white"); cat("Saved plot to", out_png, "\n")
}

run_nuclear_bins <- function(opts) {
  inp <- opts$input %nz% stop("Missing -i/--input"); od <- opts$outdir %nz% stop("Missing -o/--outdir")
  if (!file_nonempty(inp)) stop("Missing/empty input: ", inp)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  min_pid <- as.numeric(opts$min_pident %||% "30"); threads <- as.integer(opts$threads %||% "8")
  seq_dt <- read_fasta_lens_gc(inp)[!duplicated(contig_id)]
  if (!nrow(seq_dt)) stop("No sequences found in ", inp)
  setnames(seq_dt, "contig_id", "id"); seq_dt[, gc_pct := 100 * gc_bases / pmax(1L, length)]
  dm_tsv <- opts$diamond_tsv %||% file.path(od, "diamond_hits.tsv.gz")
  if (is.null(opts$diamond_tsv) && !file_nonempty(dm_tsv)) {
    db <- opts$diamond_db %nz% stop("Provide --diamond-tsv or --diamond-db"); check_tools("diamond")
    tmp_out <- tempfile(fileext = ".tsv"); on.exit(unlink(tmp_out), add = TRUE)
    run_cmd("diamond", c("blastx", "-d", db, "-q", inp, "--long-reads", "--evalue", "1e-5", "-p", as.character(threads),
                         "-b", "2", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qstart", "qend", "qlen", "stitle", "-o", tmp_out))
    run_shell(sprintf("gzip -c %s > %s", shQuote(tmp_out), shQuote(dm_tsv)))
  }
  dm <- if (file_nonempty(dm_tsv)) fread(dm_tsv, sep = "\t", header = FALSE, quote = "", fill = TRUE, showProgress = FALSE)[!startsWith(V1, "#")] else data.table()
  seq_dt[, `:=`(pident = NA_real_, best_hit = "")]
  if (nrow(dm)) {
    dm[, row_ord := .I]; setorderv(dm, c("V1", "V6", "row_ord"), c(1L, -1L, 1L)); dm <- dm[!duplicated(V1)]
    st <- trimws(sub(" \\[[^\\]]+\\]$", "", sub(" (n|OS|OX|GN|PE|SV)=.*$", "", if (ncol(dm) >= 10L) as.character(dm$V10) else as.character(dm$V2)), perl = TRUE))
    sid <- as.character(dm$V2); has_pref <- startsWith(st, paste0(sid, " "))
    st[has_pref] <- trimws(substring(st[has_pref], nchar(sid[has_pref]) + 2L))
    m <- chmatch(seq_dt$id, as.character(dm$V1)); hit <- !is.na(m)
    seq_dt$pident[hit] <- as.numeric(dm$V3[m[hit]]); seq_dt$best_hit[hit] <- st[m[hit]]
  }
  has_hit <- nzchar(seq_dt$best_hit); low <- tolower(seq_dt$best_hit)
  rules <- list(
    c("Gene", "Gene_Metabolism_Other", ""), c("Uncharacterized", "Uncharacterized_Plant", "uncharacterized|hypothetical|unnamed|duf|domain of unknown function"),
    c("Gene", "Gene_Signaling_Protease", "kinase|phosphatase|ubiquitin|protease|peptidase|proteasome|calmodulin|gtpase"),
    c("Gene", "Gene_Transcription_Epigenetic", "myb|wrky|zinc finger|transcription factor|dna methylase|methyltransferase|piwi|argonaute|helicase|chromatin|swim-type|homeobox|bzip|bhlh"),
    c("Transposon", "TE_Other_Mobile", "transpos|endonuclease|polyprotein|cchc-type"), c("Transposon", "TE_DNA_Transposon", "transposase|mutator|mariner|hat |hat-|dde |dde_|en/spm|helitron"),
    c("Transposon", "TE_LTR_Gypsy_Copia", "reverse transcriptase|rna-directed dna polymerase|retrotranspos|retroelement|copia|gypsy|gag|pol |integrase|pepsin|aspartic"),
    c("Gene", "Gene_Core_Histone", "histone")
  )
  seq_dt[, `:=`(major_group = "Non_coding", sub_category = "Non_coding_NoHit")]
  for (r in rules) { idx <- has_hit & (if (nzchar(r[3])) grepl(r[3], low) else TRUE); if (any(idx)) seq_dt[idx, `:=`(major_group = r[1], sub_category = r[2])] }
  seq_dt[has_hit & !is.na(pident) & pident < min_pid, `:=`(major_group = "Divergent", sub_category = "Low_ID_Divergent_Hit")]
  tot_n <- nrow(seq_dt); tot_bp <- sum(as.numeric(seq_dt$length))
  sum_dt <- seq_dt[, .(sequences = .N, total_bp = sum(as.numeric(length)), mb = round(sum(as.numeric(length)) / 1e6, 3),
    pct_sequences = round(100 * .N / tot_n, 2), pct_bases = round(100 * sum(as.numeric(length)) / tot_bp, 2),
    mean_len = round(mean(as.numeric(length)), 1), mean_gc_pct = round(mean(gc_pct), 2)), by = .(major_group, sub_category)][order(-total_bp)]
  fwrite(sum_dt, file.path(od, "nuclear_category_summary.tsv"), sep = "\t", quote = FALSE)
  cols <- c("Non_coding_NoHit" = "#94A3B8", "TE_LTR_Gypsy_Copia" = "#D97706", "TE_DNA_Transposon" = "#EA580C", "TE_Other_Mobile" = "#F59E0B",
            "Gene_Core_Histone" = "#7C3AED", "Gene_Transcription_Epigenetic" = "#2563EB", "Gene_Signaling_Protease" = "#0891B2",
            "Gene_Metabolism_Other" = "#059669", "Uncharacterized_Plant" = "#6366F1", "Low_ID_Divergent_Hit" = "#DC2626")
  sum_dt[, sub_category := factor(sub_category, levels = sub_category)]
  abund <- rbind(sum_dt[, .(Metric = "Sequences (%)", sub_category, Pct = pct_sequences)], sum_dt[, .(Metric = "Bases (%)", sub_category, Pct = pct_bases)])
  p1 <- ggplot(abund, aes(Metric, Pct, fill = sub_category)) + geom_col(width = 0.58) + scale_fill_manual(values = cols, name = "Category") +
    theme_minimal(base_size = 11) + labs(title = "A. Nuclear Composition", x = NULL, y = "Percentage (%)")
  p2 <- ggplot(seq_dt, aes(reorder(major_group, -gc_pct, FUN = median), gc_pct, fill = major_group)) +
    geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.25, show.legend = FALSE) + scale_fill_brewer(palette = "Set2") +
    theme_bw(base_size = 11) + labs(title = "B. GC% by Functional Group", x = NULL, y = "GC Content (%)")
  ggsave(file.path(od, "nuclear_bins_summary.png"), (p1 | p2) + plot_layout(guides = "collect"), width = 12, height = 5.5, dpi = 300, bg = "white")
}

main <- function() {
  aliases <- list(r = "reads", m = "mito", c = "chloro", o = "outdir", t = "threads", n = "n_nuclear", s = "seed", C = "confidence", w = "clean_fastq", d = "data_dir", i = "input")
  opts <- parse_cli(commandArgs(trailingOnly = TRUE), aliases = aliases, bool_flags = c("estimate-only", "plot-only"), has_subcmd = TRUE)
  if (isTRUE(opts$help) || is.null(opts$cmd)) { usage(); quit(status = 0L) }
  if (opts$cmd == "genome-size") {
    if (!isTRUE(opts$estimate_only)) run_probe_depth_and_kraken(opts)
    estimate_genome_size(opts$outdir %nz% stop("Missing -o/--outdir"), as.numeric(opts$repeat_fold %||% "2.5"), as.numeric(opts$max_repeat_frac %||% "0.2"))
  } else if (opts$cmd == "read-types") {
    od <- opts$outdir %||% file.path("results", "coassembly_r1_r2", "figures"); tsv <- file.path(od, "read_types_gc_summary.tsv")
    if (!isTRUE(opts$plot_only)) summarize_read_types(opts$data_dir %||% Sys.getenv("CHAROPHYTE_DATA_DIR", "."), tsv)
    plot_read_types(tsv, file.path(od, "read_types_count_and_gc.png"))
  } else if (opts$cmd == "nuclear-bins") {
    run_nuclear_bins(opts)
  } else { usage(); stop("Unknown subcommand: ", opts$cmd) }
}

if (sys.nframe() == 0L) main()
