# An R script to plot top structures.

library(tidyverse)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript plot_repeat_units.R <input.tsv>")
}

# Input TSV file
input_file <- args[1]

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}


output_file <- sub("\\.tsv$", ".png", input_file)


top_struct <- read_tsv(
  input_file,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>%
  mutate(units = as.integer(units), reads = as.numeric(reads))

# Header-only input (no body content): write a placeholder plot to avoid snakemake errors
if (nrow(top_struct) == 0) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No repeat structures found") +
    theme_void() +
    labs(title = "Top repeat structures") +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(output_file, p_empty, width = 7, height = 5, dpi = 300)
  quit(save = "no", status = 0)
}

# parse motifs
position_cols <- grep("_positions$", names(top_struct), value = TRUE)
if (length(position_cols) == 0) {
  # No breaks at all: add placeholder column to acoid snakemake errors
  top_struct$none_positions <- NA_character_
  position_cols <- "none_positions"
}

motif_labels <- top_struct %>%
  mutate(row_id = row_number()) %>%
  select(row_id, all_of(position_cols)) %>%
  pivot_longer(-row_id, names_to = "motif", values_to = "pos") %>%
  filter(!is.na(pos), pos != "", pos != "A") %>%  # "A" marks the dominant motif
  mutate(
    motif = sub("_positions$", "", motif),
    part = paste0(motif, " at ", pos)
  ) %>%
  group_by(row_id) %>%
  summarise(motif_label = paste(part, collapse = "; "), .groups = "drop")

top_struct <- top_struct %>%
  mutate(row_id = row_number()) %>%
  left_join(motif_labels, by = "row_id") %>%
  mutate(
    structure_label = if_else(
      is.na(motif_label),
      paste0(units, " units"),
      paste0(units, " units (", motif_label, ")")
    ),
    # Main label "Top N" with the structure as a sub-label underneath
    y_label = paste0("Top ", row_number(), "\n  ", structure_label)
  )

p_structures <- top_struct %>%
  ggplot(aes(x = reads, y = fct_reorder(y_label, reads))) +
  geom_col() +
  theme_bw() +
  labs(
    title = "Top repeat structures",
    x = "Reads",
    y = "Top structures"
  )

ggsave(output_file, p_structures, width = 7, height = 5, dpi = 300)
