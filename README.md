# Charophyte-seq

### *Nitellopsis obtusa* Decontamination, Co-Assembly & Read Partitioning Pipeline

A compact 5-script R pipeline for extracting nuclear and organellar DNA from charophytes and pooling all remaining non-host reads. Developed for *Nitellopsis obtusa* using sequencing data provided by **Angel (Xin yi) Su** of the [CLEAR Lab at Ontario Tech University](https://kirkwoodlab.weebly.com).

> **New to the command line?** [Don't know where to start?](GETTING_STARTED.md) — Step-by-step Terminal setup guide for Windows (WSL2) and macOS.

Oxford Nanopore pipeline to go from raw basecalled ONT reads through lightweight decontamination, long- then short-read Flye + Medaka assembly, 3-way contig sorting (`nuclear`, `organelle`, `remaining`), and partitioning into mutually exclusive host read FASTAs plus a pooled non-host read set:

1. **`nuclear_all_reads.fasta`** — All clean nuclear-associated reads (`nuclear_mapped` + unassembled low-copy nuclear reads; organelles and `remaining` excluded).
2. **`nuclear_mapped_reads.fasta`** — Subset of nuclear reads whose primary alignment maps directly to `nuclear_clean.fasta` contigs.
3. **`organelle_reads.fasta`** — All *Nitellopsis obtusa* chloroplast (`MW556321.1`) and mitochondrial (`MW556320.1`) reads.
4. **`remaining_reads.fastq.gz` & `remaining_reads.fasta`** — All non-host reads pooled across post-assembly `remaining.fasta` contigs and pre-assembly screened reads (`<sample>_remaining.fastq.gz`), ready for metagenomics (`flye --meta`, `Kraken2`, `SemiBin2`, etc.).

---

## Contents

```text
Charophyte-seq/
├── LICENSE
├── README.md
├── GETTING_STARTED.md                     # Beginner Terminal setup guide (macOS & Windows WSL2)
├── .gitignore
├── environment.yml
├── run_all.R                              # One-command configurable runner (DB setup -> pipeline -> organelles -> QC)
├── example_outputs/                       # Compressed Run 1+2 outputs (< 50 MB)
│   ├── cpDNA_150x_polished.fasta.gz       # 150x downsampled cpDNA assembly (195.2 kb + 24.5 kb SSC alt edge)
│   ├── mtDNA_150x_polished.fasta.gz       # 150x downsampled closed circular mtDNA (58.7 kb, circ=Y) + 5.6 kb alt edge
│   ├── polished_assembly.fasta.gz         # Full 8,355-contig Medaka-polished co-assembly (39.22 Mb)
│   ├── nuclear_clean_contigs.fasta.gz     # Clean nuclear contigs
│   ├── organelle_contigs.fasta.gz         # Assembled organelle contigs
│   ├── residual_nonplant_contigs.fasta.gz # Non-plant contigs from co-assembly
│   ├── sample_*_500.fasta.gz              # 500-read samples (nuclear_all, nuclear_mapped, organelle)
│   ├── coasm_summary.txt / organelle_downsample_summary.txt / stage1_*_summary.txt
│   └── lightweight_example/               # Real Run 1+2 co-assembly run using plant_vs_nonplant.dmnd (1.1 MB)
├── references/                            # Bundled organelle, Lambda DCS & decontamination references (< 30 MB)
│   ├── Nitellopsis_obtusa_chloroplast_MW556321.1.fasta
│   ├── Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta
│   ├── lambda_phage_NC_001416.1.fasta
│   ├── annotations/                       # GenBank cpDNA & mtDNA feature tables (.ft)
│   └── decontamination/                   # run2_epiphytes.fa.gz (18 MB), run1_contam.fa.gz (8.7 MB), 228-taxa FASTA, Read Until TOML, catalog
├── tests/
│   └── test_helpers.R                     # Unit tests for scripts/helpers.R
└── scripts/                               # 5-script R suite (~1,370 lines total)
    ├── helpers.R                          # Shared CLI, system2(), FASTA/FASTQ, PAF interval-union & taxdump helpers
    ├── 01_setup_db.R                      # Download Chara braunii + Swiss-Prot -> databases/light/plant_vs_nonplant.dmnd
    ├── 02_pipeline.R                      # End-to-end & modular pipeline: run | decontam | assemble | align | classify | partition
    ├── 03_organelles.R                    # Organelle downsampling + Flye/Medaka (assemble) & barcode comparison (compare)
    └── 04_qc_and_plots.R                  # Genome size estimation (genome-size), read-types/%GC (read-types) & nuclear-bins
```

### Excluded Large Files (Downloaded Externally When Needed)
- **Raw ONT reads** (`*.fastq` / `*.fastq.gz`) and **BAM/assembly intermediates** are excluded via `.gitignore`.
- **Full read-level output FASTAs** exceed GitHub's `100 MB` file limit; `example_outputs/` provides `500`-read sample subsets alongside compressed contigs.
- **Lightweight Protein DB (`databases/light/plant_vs_nonplant.dmnd`, `~115 MB`):** Built by `scripts/01_setup_db.R` from *Chara braunii* (`~13 MB`) + `UniProtKB/Swiss-Prot` (`~90 MB`), pre-tagged `>plant|` vs `>nonplant|` so **no 35 GB `UniRef50` and no `NCBI taxdump` are required**. Pass `--no-diamond` to run using only bundled `references/`.

---

## Setup

### 1. Clone Repository & Create Conda Environment
```bash
git clone https://github.com/tomasdemelo/Charophyte-seq.git
cd Charophyte-seq
conda env create -f environment.yml
conda activate charophyte-seq
Rscript tests/test_helpers.R
```

### 2. Download Lightweight Reference Database (`~115 MB`, Recommended Default)
```bash
# Default: Chara braunii + Swiss-Prot -> databases/light/plant_vs_nonplant.dmnd (~115 MB, no taxdump)
Rscript scripts/01_setup_db.R -d ./databases -t 8

# Optional extras: zebra mussel genome (--with-dreissena, auto-detected by 02_pipeline.R) or legacy UniRef50+taxdump (--with-uniref)
Rscript scripts/01_setup_db.R -d ./databases -t 8 --with-dreissena
```
*(Or skip downloads and pass `--no-diamond` to `02_pipeline.R` to screen using only bundled `references/`.)*

---

## Quick Start

- **Edit script configs in WSL using...** `notepad.exe run_all.R`
- **Example Run...** `Rscript run_all.R -i /mnt/c/Nanopore/fastq_pass -o /mnt/c/Nanopore/fastq_pass/charophyte_out -m pooled -t 8`

### Option A: One-Script Run All (`run_all.R`)
Edit the `CONFIG` block at the top of `run_all.R` (or pass `--config my_run.R` / CLI flags) to configure everything in one place and run DB setup → core pipeline → 150× organelle assembly → barcode comparison → genome size → nuclear functional bins:

```bash
# Preview exact commands without running anything
Rscript run_all.R -i /path/to/fastq_pass -o /path/to/workdir --dry-run

# Run everything using settings in run_all.R (or override via flags / --config)
Rscript run_all.R -i /path/to/fastq_pass -o /path/to/workdir -m pooled -t 12
Rscript run_all.R --config my_run.R
```

### Option B: Core Pipeline Only (`02_pipeline.R run`)
Note: Flye requires output paths (`-o`) without spaces.

```bash
# Pooled co-assembly across all barcodes (auto-detects databases/light/plant_vs_nonplant.dmnd)
Rscript scripts/02_pipeline.R run \
  -i /path/to/fastq_pass \
  -o /path/to/workdir \
  --mode pooled -u -t 12 -c 8000 -g 150m

# Per-barcode mode (default)
Rscript scripts/02_pipeline.R run \
  -i /path/to/fastq_pass \
  -o /path/to/workdir \
  --mode barcoded -t 12 -c 8000 -g 150m

# Zero-download mode (bundled references + GC calibration only)
Rscript scripts/02_pipeline.R run \
  -i /path/to/fastq_pass \
  -o /path/to/workdir \
  --no-diamond --mode pooled -t 12
```
Final contigs and read outputs are written to `/path/to/workdir/stage1_partition/` (pooled) or `/path/to/workdir/stage1_partition/<barcode>/` (barcoded).

### Option C: Step-by-Step / Multi-Run Co-Assembly (`02_pipeline.R` Subcommands)
```bash
# 1. Screen each run independently
Rscript scripts/02_pipeline.R decontam -i run1.fastq.gz -o /path/to/decon1 -s run1 -t 12
Rscript scripts/02_pipeline.R decontam -i run2.fastq.gz -o /path/to/decon2 -s run2 -t 12
cat /path/to/decon1/run1_extended.fastq /path/to/decon2/run2_extended.fastq > r1_r2_extended.fastq

# 2. Assemble, align, classify, and partition
Rscript scripts/02_pipeline.R assemble -r r1_r2_extended.fastq -o /path/to/coasm -c 8000 -g 150m -t 12
Rscript scripts/02_pipeline.R align \
  -a /path/to/coasm/assembly_output/r1_r2_extended/polished_assembly.fasta \
  -r r1_r2_extended.fastq --org-reads run1_extended.fastq,run2_extended.fastq \
  -o /path/to/coasm/analysis -t 12
Rscript scripts/02_pipeline.R classify \
  --assembly /path/to/coasm/assembly_output/r1_r2_extended/polished_assembly.fasta \
  --coverage /path/to/coasm/analysis/coasm_coverage.tsv \
  --org-paf /path/to/coasm/analysis/org_contigs.paf \
  --contam-paf /path/to/coasm/analysis/contam_contigs.paf \
  --diamond-tsv /path/to/coasm/analysis/coasm_contigs.diamond.tsv \
  --out-dir /path/to/coasm/classified
Rscript scripts/02_pipeline.R partition \
  --annotated-tsv /path/to/coasm/classified/coasm_contigs_annotated.tsv \
  --assembly-fasta /path/to/coasm/assembly_output/r1_r2_extended/polished_assembly.fasta \
  --reads r1_r2_extended.fastq \
  --coasm-bam /path/to/coasm/analysis/coasm_reads.bam \
  --org-bams /path/to/coasm/analysis/org_run1.bam /path/to/coasm/analysis/org_run2.bam \
  --preasm-remaining /path/to/decon1/run1_remaining.fastq.gz,/path/to/decon2/run2_remaining.fastq.gz \
  --out-dir /path/to/coasm/stage1_partition -t 12
```

### Organelle Assembly & Barcode Comparison (`03_organelles.R`)
```bash
# 150x longest-read organelle assembly + Medaka polishing
Rscript scripts/03_organelles.R assemble \
  -r r1_r2_extended.fastq \
  --org-bams /path/to/coasm/analysis/org_run1.bam,/path/to/coasm/analysis/org_run2.bam \
  -o /path/to/coasm/organelle_150x -d 150 -t 12

# Per-barcode cpDNA/mtDNA consensus, homopolymer-safe indel calling & NJ trees
Rscript scripts/03_organelles.R compare -i /path/to/Clean -o /path/to/organelle_compare -t 8
```

### Genome Size, Read-Type %GC & Nuclear Functional Bins (`04_qc_and_plots.R`)
```bash
# Repeat-aware single-copy probe depth & bootstrap genome size estimation
Rscript scripts/04_qc_and_plots.R genome-size \
  -r reads.fastq -m references/Nitellopsis_obtusa_mitochondrion_MW556320.1.fasta \
  -c references/Nitellopsis_obtusa_chloroplast_MW556321.1.fasta -o /path/to/genome_size -t 8

# Read-type counts & %GC summary + two-panel plot (--plot-only from existing TSV)
Rscript scripts/04_qc_and_plots.R read-types --plot-only -o /path/to/figures

# Functional binning of nuclear contigs/reads (genes, TEs, histones, non-coding)
Rscript scripts/04_qc_and_plots.R nuclear-bins \
  -i /path/to/coasm/stage1_partition/nuclear_clean.fasta \
  --diamond-tsv /path/to/coasm/analysis/coasm_contigs.diamond.tsv \
  -o /path/to/coasm/nuclear_bins
```

---

## Acknowledgments
Developed for *Nitellopsis obtusa* using Oxford Nanopore sequencing data provided by **Angel (Xin yi) Su** of the [CLEAR Lab at Ontario Tech University](https://kirkwoodlab.weebly.com).

## License
Released under the BSD 3-Clause License — see [LICENSE](LICENSE).
