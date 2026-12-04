#!/usr/bin/env Rscript

# Load libraries
library(dplyr)
library(readr)

# Paths to your tables
virsorter_file <- "tables/virsorter/final-viral-score.tsv"
vibrant_file   <- "tables/vibrant/viral_summary.tsv"
palmscan_file  <- "tables/palmscan/palmscan_hits.tsv"

# Read tables
vs <- read_tsv(virsorter_file, col_types = cols())
vb <- read_tsv(vibrant_file, col_types = cols())
ps <- read_tsv(palmscan_file, col_types = cols())

# Merge tables by contig ID (adjust column names if needed)
merged <- vs %>%
  full_join(vb, by = "contig_id") %>%
  full_join(ps, by = "contig_id")

# Write merged table
write_tsv(merged, "merged_viral_table.tsv")
