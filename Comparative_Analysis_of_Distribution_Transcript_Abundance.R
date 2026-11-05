# ------------------------------------------------------------------------------
# Script Name: Comparative_Analysis_of_Distribution_Transcript_Abundance.R
# Description: This R script filters and categorizes expressed genes from 3' poly(A) RNA-seq data into expression groups (Low, High in both, CL enriched, and EVac enriched) based on mean abundance and fold-change thresholds between cell lysate (CL) and extracellular vacuole-derived bodies (EVacs). It then summarizes the average cumulative RPM per category and exports the results as summary tables and publication-ready stacked bar plots. 
# Author: Megha H Sampangi-Ramaiah
# Collaborators: Dr. Roger Innes
# Date Created: 2026-06-10
# Last Modified: 2026-11-5
# Version: 1.0
# Contact: megha.hs28@gmail.com

# Dependencies:
# dplyr (data manipulation and aggregation)
# tidyr (reshaping data via pivot_longer)
# ggplot2 (data visualization and figure export)
# Graphics Engines (Optional/Recommended):
# Cairo (required if exporting PDFs with custom fonts or devices via cairo_pdf)
# Syntax error handling: ChatGPT, All analytical decisions, biological interpretations,  and final code validation were performed by the authors.
# ------------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
setwd("./")

#Create Scientific Label on Y axis#
sci_label <- function(x) {
  sapply(x, function(v) {
    if (is.na(v) || v == 0) return("0")
    exp  <- floor(log10(v))
    mant <- signif(v / 10^exp, 1)
    paste0(mant, " %*% 10^", exp)
  }) |> parse(text = _)
}

#Color Scheme#
Randomness <- c(
  "#d5968c",
  "#45939c",
  "#184363",
  "#a5a6ae"
)


#Input(Output from the FeatureCounts)

input_file <- list.files(pattern = "^feature_counts.*\\.csv$", full.names = TRUE)[1]
rpm <- read.csv(
  input_file,
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

#Create Sample Groups#

CL_cols <- c("CL1", "CL2", "CL3")
Evac_cols <- c("Evac1", "Evac2", "Evac3")

sample_cols <- c(CL_cols, Evac_cols)

# Filter low expressed genes #

rpm <- rpm[rowSums(rpm[, sample_cols] > 0) >= 4, ]

cat("Expressed genes retained:", nrow(rpm), "\n")

#Average/Mean Calculation#

rpm$CL_mean <- rowMeans(rpm[, CL_cols])
rpm$Evac_mean <- rowMeans(rpm[, Evac_cols])

rpm$CL_total <- rowSums(rpm[, CL_cols])
rpm$Evac_total <- rowSums(rpm[, Evac_cols])

rpm$FC <- (rpm$Evac_mean + 1) /
  (rpm$CL_mean + 1)

#Classify CL Enriched, EVac enriched, high in both aand low categories#

HIGH_RPM <- 10
FC_cutoff <- 2

rpm$Category <- "Low"

rpm$Category[
  rpm$CL_mean >= HIGH_RPM &
    rpm$Evac_mean >= HIGH_RPM &
    rpm$FC > 1 / FC_cutoff &
    rpm$FC < FC_cutoff
] <- "High in both"

rpm$Category[
  rpm$CL_mean >= HIGH_RPM &
    rpm$FC <= 1 / FC_cutoff
] <- "CL enriched"

rpm$Category[
  rpm$Evac_mean >= HIGH_RPM &
    rpm$FC >= FC_cutoff
] <- "EVac enriched"

#Print and Summarise the table#
print(table(rpm$Category))

summary_table <- rpm %>%
  group_by(Category) %>%
  summarise(
    Genes = n(),
    CL_RPM = sum(CL_total) / length(CL_cols),
    Evac_RPM = sum(Evac_total) / length(Evac_cols),
    .groups = "drop"
  )

summary_table$Percent_CL <-
  100 * summary_table$CL_RPM /
  sum(summary_table$CL_RPM)

summary_table$Percent_Evac <-
  100 * summary_table$Evac_RPM /
  sum(summary_table$Evac_RPM)

print(summary_table)

write.csv(
  rpm,
  "RPM_Gene_Categories.csv",
  row.names = FALSE
)

write.csv(
  summary_table,
  "Average_Cumulative_RPM_Category_Summary.csv",
  row.names = FALSE
)

#Stackbar plot#

plot_data <- summary_table %>%
  select(Category, CL_RPM, Evac_RPM) %>%
  pivot_longer(
    cols = c(CL_RPM, Evac_RPM),
    names_to = "Treatment",
    values_to = "RPM"
  )

plot_data$Treatment <- factor(
  plot_data$Treatment,
  levels = c("CL_RPM", "Evac_RPM"),
  labels = c("CL", "Evac")
)

p <- ggplot(
  plot_data,
  aes(
    x = Treatment,
    y = RPM,
    fill = Category
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = Randomness) +
  scale_y_continuous(labels = sci_label) +
  labs(
    x = "",
    y = "Average cumulative RPM"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 12, colour = "black"),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    axis.ticks.length = unit(0.2, "cm"),
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 11)
  )

print(p)

ggsave(
  "Average_Cumulative_RPM_StackedBar.pdf",
  plot = p,
  width = 5,
  height = 5
)

ggsave(
  "Average_Cumulative_RPM_StackedBar.tiff",
  plot = p,
  width = 5,
  height = 5,
  units = "in",
  dpi = 500,
  compression = "lzw"
)
