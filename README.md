# Fecal microbiome integrity across storage conditions and extreme treatments

Code and processed data for:

> Yang T, Jaun M, Haber J, Molina A, Taur Y. *High-resolution assessment of fecal microbiome integrity across practical storage conditions
> and extreme treatments.* Scientific Reports (under revision).

Stool from one donor (one specimen per experiment, collected about a year apart) was split into aliquots and profiled by 16S rRNA gene sequencing (V4–V5, DADA2 amplicon sequence
variants) and 16S qPCR in two experiments: (1) storage at −80 °C, −20 °C, 4 °C and room temperature for 0, 3, 8 and 11 days;
(2) heat (75 °C, autoclaving) and UV-B irradiation before extraction, alone and combined, or UV-B after extraction, with
open-air storage at room temperature for up to 9 days.

## Running

```r
source("R/manuscript_figs_calcs.R")   # run from the repository root; about 5 minutes
```

The script builds every figure, table and number of the paper, each in its own environment named by its number:

| Object | Contents |
|---|---|
| `fig.1` … `fig.6`, `fig.s1` … `fig.s12` | `$g` (the plot), `$width`, `$height`, `$units` (saved size) |
| `tbl.s1`, `tbl.s2` | `$gt` (formatted table), `$data` (values) |
| `data.s1` | `$data`: ALDEx2 results for every species tested (Supplementary Data 1) |
| `stats`, `aldex`, `precision` | shared results: PERMANOVA, dispersion and linear models; ALDEx2; duplicate-aliquot precision |
| `ms.*` | numbers reported only in the manuscript text (each block quotes the sentence) |

The block inside `if (FALSE) { ... }` at the end writes all figures (PDF; EPS for the main figures), the tables (gt
objects, `.rds`) and Supplementary Data 1 (CSV) to `plots/`.

## Data (`data/`)

| File | Contents |
|---|---|
| `phy.tyler.RData` | phyloseq object `phy.tyler`: 47 samples, ASV counts, taxonomy, phylogenetic tree, ASV sequences, sample data incl. DNA yield (Qubit) and 16S qPCR |
| `new_taxonomy.RData` | `t2`: updated ASV taxonomy used in the paper |
| `phy.pcrneg.control.rds` | PCR-negative control of the second experiment's sequencing pool (used for decontam) |
| `phy.controls.rds` | the second pool's controls: PCR negative, extraction blank (EB4), mock community (ZymoBIOMICS D6305) |
| `read_tracking.csv` | reads per sample at each DADA2 step |
| `qpcr.csv`, `qpcr_wells.csv` | 16S qPCR per sample and per well (incl. extraction blanks) |
| `qpcr_plate_r2.csv` | standard-curve R² of each qPCR plate |

`data-raw/make_qpcr.R` documents how the qPCR tables were computed from the lab's sheets (not distributed). Raw reads: NCBI SRA,
BioProject [PRJNA1517781](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1517781).

## Software

R 4.2.1 with phyloseq 1.40.0, ALDEx2 1.28.1, vegan 2.6-4, decontam 1.16.0, emmeans 2.0.3, zCompositions 1.6.2,
tidyverse 1.3.2 (ggplot2 4.0.0, dplyr 1.1.4), ggh4x 0.3.1, patchwork 1.2.0, ggrepel 0.9.6, gt 1.3.0, and
[yingtools2](https://github.com/ying14/yingtools2) 0.0.2.0 (commit 769fbe6).
