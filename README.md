# E. coli REL606 Whole-Genome Variant Calling Pipeline (SRR2584863)

End-to-end bacterial WGS pipeline executed on **real paired-end Illumina sequencing data (`SRR2584863`, ~374 MB compressed, 3.1M raw reads)** from the Lenski Long-Term Evolution Experiment (*E. coli* B str. REL606), aligned against reference genome `CP000819.1` (`4,629,812 bp`). Automated with both **Bash** and **Nextflow DSL2**.

## Pipeline Flow (Nextflow DSL2)
1. **`QC_TRIM`:** Paired-end adapter and quality trimming with `fastp` (`Q >= 20`, `length >= 35`); pre/post checks with `FastQC`.
2. **`INDEX_REF`:** Reference genome indexing with `bwa index` and `samtools faidx`.
3. **`ALIGN_AND_SORT`:** Read mapping with `bwa mem`, sorting/indexing/stats with `samtools`, and 10 kb window binning (`results/depth_10kb.tsv`).
4. **`CALL_AND_FILTER`:** Haploid bacterial variant calling with `bcftools mpileup` + `bcftools call -mv --ploidy 1`, soft-filtered at `QUAL >= 30` and `DP >= 10`.
5. **Downstream Visualization (`RStudio` / `ggplot2`):** Coverage profile, filter QC scatter plot, and SNP substitution spectrum (`Ti/Tv`).

Run `nextflow run main.nf` (config in `nextflow.config`) or `bash scripts/run_pipeline.sh` inside the `bioinfo` conda environment.

## Key Results (`SRR2584863`)
| Metric | Value |
|---|---|
| Reference genome (`CP000819.1`) | `4,629,812 bp` |
| Raw reads (`R1 + R2`, 150 bp) | `3,106,518` (`1,553,259` pairs) |
| Cleaned reads retained (`fastp`) | `2,573,676` (`82.8%`; mean length `143 bp`) |
| Adapter trimming | `329,179` reads (`19,055,702` bases removed) |
| Post-trim quality / GC | `Q20: 96.41%`, `Q30: 89.42%`, `GC: 50.62%` |
| Alignment rate (`bwa mem`) | `2,589,782` mapped (`100.00%`); `98.28%` properly paired |
| Sequencing depth | Mean **`79.4x`**, median **`78.0x`**, max `527x` |
| Genome coverage | **`99.85%`** `>= 1x` (`99.84%` `>= 10x`) |
| Raw / Filtered variants | `30` raw -> **`27 PASS`** (`21 SNPs`, `6 Indels`), `3 LowQual` |
| SNP Spectrum (`Ti / Tv`) | `5` Transitions / `16` Transversions (`Ti/Tv = 0.31`) |

## Visualizations (`RStudio` / `ggplot2`)

### 1. Whole-Genome Coverage & Variant Loci
<img src="results/ecoli_coverage_variants_R.png" width="760" />

### 2. Variant Filtering QC: Quality vs Read Depth
<img src="results/ecoli_qual_vs_depth_R.png" width="680" />

### 3. SNP Substitution Spectrum (Transitions vs Transversions)
<img src="results/ecoli_snp_spectrum_R.png" width="640" />

## Repository Structure
- `main.nf`, `nextflow.config` — Modular Nextflow DSL2 pipeline (reproduces all 27 PASS variants)
- `scripts/run_pipeline.sh` — Reproducible Bash pipeline script
- `qc/` — `FastQC` (before/after) and `fastp` HTML/JSON reports
- `results/depth_10kb.tsv`, `results/flagstat.txt` — Coverage summary and alignment stats
- `results/variants/` — Raw/filtered VCFs plus clean TSVs (`all_variants.tsv`, `pass_variants.tsv`)
- `results/*.png` — Publication-grade `ggplot2` figures

## Data Sources
- Reads: ENA Run `SRR2584863` (`ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/`)
- Reference: ENA `CP000819.1` (`https://www.ebi.ac.uk/ena/browser/api/fasta/CP000819.1?download=true`)
