# Getting Started (`Charophyte-seq`)

Quick setup for running this pipeline on **macOS** or **Windows (WSL2)**.

- **Before you start:** You need **`16 GB+` RAM**, **`50 GB` free disk space**, and output paths (`-o`) with **no spaces** (Flye stops on spaces—use `~/charophyte_work`, never `charophyte work`).

---

## 1. macOS Terminal Setup
1. Open **Terminal** (`⌘ + Space` → `Terminal`). *(Tip: drag any folder into Terminal to paste its path.)*
2. Install developer tools & Miniforge (`conda`/`mamba`), then restart Terminal:
   ```bash
   xcode-select --install
   curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-$(uname -m).sh"
   bash "Miniforge3-MacOSX-$(uname -m).sh"
   ```
   *(On Apple Silicon Macs, if a Bioconda package fails to resolve later, prefix `env create` with `CONDA_SUBDIR=osx-64`.)*

## 2. Windows Setup (WSL2 + Ubuntu)
Bioinformatics tools here require Linux/macOS rather than native Windows CMD/PowerShell:
1. Right-click **PowerShell → Run as Administrator**, run `wsl --install`, and reboot.
2. Open **Ubuntu** from the Start Menu, set a username/password, then install utilities & Miniforge and restart Ubuntu:
   ```bash
   sudo apt update && sudo apt install -y git curl bzip2 build-essential
   curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
   bash Miniforge3-Linux-x86_64.sh
   ```
3. Run jobs inside `~/charophyte_work` (your Windows `C:\` and `D:\` drives live at `/mnt/c/` and `/mnt/d/`, which are much slower for assembly).

---

## 3. Terminal Basics (5 Commands)
- `pwd` — show current folder | `ls -lh` — list files | `cd <dir>` — move into folder (`cd ..` = up) | `mkdir -p <dir>` — create folder | `Tab` — autocomplete | `Ctrl+C` — stop command.

---

## 4. Install & Run `Charophyte-seq`

```bash
mkdir -p ~/charophyte_work && cd ~/charophyte_work
git clone https://github.com/tomasdemelo/Charophyte-seq.git
cd Charophyte-seq

# Create & activate environment
conda env create -f environment.yml
conda activate charophyte-seq

# Option 1 (recommended): Edit CONFIG at the top of run_all.R or pass flags to run everything
Rscript run_all.R -i /path/to/fastq_pass -o ~/charophyte_work/run1_out -m pooled -t 8

# Option 2: Run DB setup and core pipeline separately
Rscript scripts/01_setup_db.R -d ./databases -t 8
Rscript scripts/02_pipeline.R run \
  -i /path/to/fastq_pass \
  -o ~/charophyte_work/run1_out \
  --mode pooled -u -t 8 -c 8000 -g 150m
```
- **Edit script configs using...** `notepad.exe run_all.R`
- **Example Run...** `Rscript run_all.R -i /mnt/c/Nanopore/fastq_pass -o /mnt/c/Nanopore/fastq_pass/charophyte_out -m pooled -t 8`
- **GPU polishing:** install the NVIDIA driver on **Windows** (not inside WSL) *before* creating the env; conda then installs the CUDA build of PyTorch and medaka uses the GPU (`Model device: cuda:0`). No GPU or macOS: CPU build, no edits needed.
- **Preview commands first:** add `--dry-run` to `run_all.R` to print the exact pipeline plan before running.
- **Ultra-light zero-download option:** add `--no-diamond` to skip `01_setup_db.R` and screen strictly with the bundled organelle + epiphyte references and GC calibration.
- **Quick fixes:** `chmod +x run_all.R scripts/*.R` if permission denied; wrap in `caffeinate -i ...` on macOS to prevent sleep; re-running skips completed steps automatically.
- **Key outputs:** `stage1_partition/` (or `stage1_partition/<barcode>/`) containing:
  - Contigs: `nuclear_clean.fasta`, `organelle.fasta`, `remaining.fasta`
  - Reads: `nuclear_all_reads.fasta.gz`, `nuclear_mapped_ids.txt.gz`, `organelle_reads.fasta.gz`, `remaining_reads.fastq.gz`
- **Disk space:** the default `--outputs lean` keeps one copy of each read set and logs every removed file in `lean_manifest.tsv`. Add `--outputs full` to keep every intermediate file (needs several times more space).

---

**Credits:** Sequencing data by **Angel (Xin yi) Su** ([CLEAR Lab, Ontario Tech University](https://kirkwoodlab.weebly.com)); pipeline and docs by **Tomas de Melo** and this guide by **Google Gemini (Google DeepMind)** (BSD 3-Clause, [LICENSE](LICENSE)).
