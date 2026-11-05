# 3' poly(A) RNA-seq Analysis of Extracellular Vacuole-Derived Bodies (EVacs)

[![R](https://img.shields.io/badge/R-%E2%89%A5%204.1.0-blue.svg)](https://www.r-project.org/)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-Preprint-red.svg)](https://doi.org/10.64898/2026.08.31.748268)

R scripts for comparative analysis and visualization of 3' poly(A) RNA-seq data from *Arabidopsis thaliana* cellular lysates (CL) and extracellular vacuole-derived bodies (EVacs).

## Associated Publication

**Extracellular Vacuole-derived bodies (EVacs) mediate RNA secretion in plants**

**Authors:** M. Lucía Borniego, Meenu Singla-Rastogi, Megha H. Sampangi-Ramaiah, Ang-Yu Liu, Giovanni Gonzalez-Gutierrez, Sarah J. Cox-Vázquez, Chi-Tam Vo, Akihito Fukudome, Ricardo Javier Vázquez, Blake C. Meyers, Patricia Baldrich, and Roger W. Innes.

**bioRxiv (2026):** [10.64898/2026.08.31.748268](https://doi.org/10.64898/2026.08.31.748268)

## Analysis Scripts

**1. `Comparative_Analysis_of_Distribution_Transcript_Abundance.R`**
- Gene expression filtering and categorization.
- Comparative CL and EVac RPM analysis.
- Cumulative abundance summaries and stacked bar plots.

**2. `Top20_Shared_EVac_Enriched_Heatmap.R`**
- Identification of top 20 shared and top 20 EVac-enriched transcripts.
- Clustered heatmap visualization.
- PDF/TIFF figures and Excel summary export.

## Requirements

R ≥ 4.1.0

Packages: `dplyr`, `tidyr`, `ggplot2`, `readr`, `pheatmap`, `writexl`.

## AI Assistance

ChatGPT (OpenAI) assisted with R syntax troubleshooting and code refinement. The authors reviewed and validated the final scripts.

## Contact

**Megha H. Sampangi-Ramaiah**
