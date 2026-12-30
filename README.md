# E. coli REL606 Whole-Genome Variant Calling Pipeline (SRR2584863)

End-to-end bacterial WGS pipeline executed on **real paired-end Illumina sequencing data (`SRR2584863`, ~374 MB compressed, 3.1M raw reads)** from the Lenski Long-Term Evolution Experiment (*E. coli* B str. REL606), aligned against reference genome `CP000819.1` (`4,629,812 bp`).

## Workflow
1. **Data Retrieval & Integrity:** Downloaded paired-end reads via ENA FTP (`aria2c`) and reference `CP000819.1` via ENA API; verified with `gzip -t` and `seqkit stats`.
2. **QC & Trimming:** `FastQC` (before/after) and `fastp` (`--detect_adapter_for_pe`, `Q >= 20`, `length >= 35`).
3. **Alignment & Coverage:** `bwa mem` + `samtools sort/index/flagstat/depth` + 10 kb window binning (`results/depth_10kb.tsv`).
4. **Haploid Variant Calling:** `bcftools mpileup` + `bcftools call -mv --ploidy 1`, soft-filtered at `QUAL >= 30` and `DP >= 10`.
5. **Visualization (RStudio / `ggplot2`):** Genome-wide coverage map with PASS variant loci and SNP substitution spectrum (`Ti/Tv`).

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

## Visualizations (`ggplot2`, RStudio)
<img src="results/ecoli_coverage_variants_R.png" width="760" />

<img src="results/ecoli_snp_spectrum_R.png" width="600" />

<img src="results/ecoli_qual_vs_depth_R.png" width="660" />

## Data Sources
- Reads: ENA Run `SRR2584863` (`ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/`)
- Reference: ENA `CP000819.1` (`https://www.ebi.ac.uk/ena/browser/api/fasta/CP000819.1?download=true`)
