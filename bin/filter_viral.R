#!/usr/bin/env Rscript
# -------------------------------------------------------
# Filter geNomad output to high-quality viral contigs
# -------------------------------------------------------
# Stringent filtering criteria from Tisza & Bhatt (2024)
# Nature Microbiology (doi:10.1038/s41564-024-01686-x):
#   >10 kb:  virus_score > 0.8 AND n_hallmarks >= 1
#   5-10 kb: virus_score > 0.9 AND n_hallmarks >= 1 AND marker_enrichment > 2
#
# Refactored from 02_genomad_filtering.r to take command-line arguments
# (paths are no longer hardcoded) so it runs inside a Nextflow process.
#
# Usage: filter_viral.R <virus_summary.tsv> <stringent_out.txt> <qc_plots.pdf>
# -------------------------------------------------------

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: filter_viral.R <virus_summary.tsv> <stringent_out.txt> <qc_plots.pdf>", call. = FALSE)
}
summary_file <- args[1]
out_list     <- args[2]
out_pdf      <- args[3]

# ------ Read data ------
df <- read.delim(summary_file, header = TRUE)
cat("Total geNomad viral sequences:", nrow(df), "\n")
cat("Column names:", paste(names(df), collapse = ", "), "\n\n")

# ------ QC plots ------
pdf(out_pdf)
print(df %>% ggplot(aes(length)) +
        geom_histogram(fill = "white", color = "black") +
        scale_x_log10() + ggtitle("Contig length distribution") + theme_bw())
print(df %>% ggplot(aes(virus_score)) +
        geom_histogram(fill = "white", color = "black") +
        ggtitle("Virus score distribution") + theme_bw())
print(df %>% ggplot(aes(n_hallmarks)) +
        geom_histogram(fill = "white", color = "black") +
        scale_x_log10() + ggtitle("Hallmark gene count distribution") + theme_bw())
dev.off()

# ------ Stringent filtering ------
stringent_viruses <- df %>%
  mutate(
    retain = case_when(
      length > 10000 & virus_score > 0.8 & n_hallmarks > 0 ~ "yes",
      length <= 10000 & length > 5000 & virus_score > 0.9 & n_hallmarks > 0 & marker_enrichment > 2 ~ "yes",
      TRUE ~ "no"
    )
  ) %>%
  filter(retain == "yes")

cat("Stringent viral sequences retained:", nrow(stringent_viruses), "\n")

stringent_list <- unique(stringent_viruses$seq_name)
write.table(stringent_list, out_list,
            row.names = FALSE, quote = FALSE, col.names = FALSE)
cat("Written:", out_list, "\n")
