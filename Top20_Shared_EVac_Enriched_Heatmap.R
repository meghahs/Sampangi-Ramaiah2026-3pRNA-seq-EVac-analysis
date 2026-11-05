# ------------------------------------------------------------------------------
# Script Name: Top20_Shared_EVac_Enriched_Heatmap.R
# Description: This R script filters and selects the top 40 candidate genes (the top 20 shared transcripts with $\vert{}\log_2\text{FC}\vert{} < 1$ and top 20 EVac-enriched transcripts with $\text{EVac} > \text{CL}$) from an expression dataset. It then log2-transforms their raw RPM values, plots a combined clustered heatmap with custom monochrome fill gradients and category row annotations using pheatmap, and exports high-resolution publication figures (PDF/TIFF) alongside an Excel summary table.
# Author: Megha H Sampangi-Ramaiah
# Collaborators: Roger Innes and M. Lucía Borniego
# Date Created: 2026-06-10
# Last Modified: 2026-11-5
# Version: 1.0
# Contact: megha.hs28@gmail.com

# Dependencies:
# - R (>= 4.1.0 recommended)
# - readr (efficient CSV file importing)
# - dplyr (data manipulation and filtering)
# - tidyr (reshaping data formats)
# - pheatmap (clustered heatmap visualization)
# - writexl (exporting structured output to Excel)
# - Cairo (high-quality PDF device rendering via cairo_pdf)
# Syntax error handling: ChatGPT. All analytical decisions, biological interpretations, and final code validation were performed by the authors.
# ------------------------------------------------------------------------------

setwd("./")

library(readr)
library(pheatmap)
library(writexl)

rpm <- read_csv(
  "Heatmap_input_expressed_GeneSymbols.csv",
  show_col_types = FALSE
)

cl_cols <- grep("^CL", names(rpm), value = TRUE)
ev_cols <- grep("^EVac", names(rpm), value = TRUE)

#MeanRPM#
rpm$Mean_CL  <- rowMeans(rpm[, cl_cols], na.rm = TRUE)
rpm$Mean_EV  <- rowMeans(rpm[, ev_cols], na.rm = TRUE)
rpm$Mean_All <- rowMeans(rpm[, c(cl_cols, ev_cols)], na.rm = TRUE)

#Log2FC#
rpm$log2FC <- log2((rpm$Mean_EV + 1)/(rpm$Mean_CL + 1))

#SharedGenes#
Shared <- subset(rpm, abs(log2FC) < 1)

Top_Both <- head(
  Shared[order(-Shared$Mean_All), ],
  20
)
Top_Both$Category <- "Shared"

#EVac Enriched genes#
EV_specific <- subset(rpm, Mean_EV > Mean_CL)

Top_EV <- head(
  EV_specific[order(-EV_specific$log2FC, -EV_specific$Mean_EV), ],
  20
)
Top_EV$Category <- "EVac"

#Combine#
heat_df <- rbind(Top_Both, Top_EV)

#Generate Expression matrix#
mat <- as.matrix(heat_df[, c(cl_cols, ev_cols)])
mat <- log2(mat + 1)

rownames(mat) <- make.unique(as.character(heat_df$Gene_Symbol))

row_anno <- data.frame(
  Category = heat_df$Category,
  row.names = rownames(mat)
)

#Color Scheme - Monochrome#
heat.cols <- colorRampPalette(
  c(   
    "white",
    "#D0D0D0",
    "#A0A0A0",
    "#707070",
    "#404040",
    "#000000"
    
  )
)(255)

ann.colors <- list(
  Category = c(
    Shared="#184363",
    EVac="#4DBBD5"
  )
)

#Export-PDF#
pdf("Combined_RPM_Heatmap_Shared_EVac_gene_symbol_monochrome4.pdf",8,10)

pheatmap(
  mat,
  color=heat.cols,
  scale="none",
  cluster_rows=TRUE,
  cluster_cols=FALSE,
  annotation_row=row_anno,
  annotation_colors=ann.colors,
  gaps_row=nrow(Top_Both),
  border_color=NA,
  fontsize=18,
  fontsize_row=10,
  fontsize_col=16,
  main="Shared and EVac-enriched Genes"
)

dev.off()

#Export - TIFF#
tiff("Combined_RPM_Heatmap_Shared_EVac_monochrome4.tiff",
     width=9,height=10,units="in",
     res=600,compression="lzw")

pheatmap(
  mat,
  color=heat.cols,
  scale="none",
  cluster_rows=TRUE,
  cluster_cols=FALSE,
  annotation_row=row_anno,
  annotation_colors=ann.colors,
  gaps_row=nrow(Top_Both),
  border_color=NA,
  fontsize_row=8,
  fontsize_col=10,
  main="Shared and EVac-enriched Genes"
)

dev.off()

#Save Table#
write_xlsx(
  heat_df,
  "Combined_RPM_Heatmap_Genes_Shared_EVac_Top20.xlsx"
)


