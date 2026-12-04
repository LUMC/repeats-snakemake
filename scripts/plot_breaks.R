# An R script to visualize the positions of non-dominant motifs (breaks) per structure

library(tidyverse)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript plot_breaks.R <input.tsv>")
}

# Input TSV file
input_file <- args[1]

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

output_file <- sub("\\.tsv$", "_breaks.png", input_file)

top_struct <- read_tsv(
  input_file,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>%
  mutate(units = as.integer(units), rank = row_number())

# Header-only input (no structures found): write a placeholder plot and stop
if (nrow(top_struct) == 0) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No repeat structures found") +
    theme_void() +
    labs(title = "Break positions in top repeat structures") +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(output_file, p_empty, width = 9, height = 5, dpi = 300)
  quit(save = "no", status = 0)
}

# Every <MOTIF>_positions column holds the positions of that motif (e.g. CAA_positions)
position_cols <- grep("_positions$", names(top_struct), value = TRUE)
if (length(position_cols) == 0) {
  # No breaks at all: add an all-NA placeholder column so the pivot below works
  top_struct$none_positions <- NA_character_
  position_cols <- "none_positions"
}

positions_long <- top_struct %>%
  select(rank, all_of(position_cols)) %>%
  pivot_longer(-rank, names_to = "motif", values_to = "pos") %>%
  filter(!is.na(pos), pos != "") %>%
  mutate(motif = sub("_positions$", "", motif))

# "A" in a <MOTIF>_positions column marks the dominant motif of that structure
dominant <- positions_long %>%
  filter(pos == "A") %>%
  select(rank, dominant_motif = motif)

breaks_long <- positions_long %>%
  filter(pos != "A") %>%
  separate_rows(pos, sep = "[;,]") %>%
  mutate(pos = as.integer(pos))

rank_levels <- paste0("Top ", top_struct$rank)
breaks_long <- breaks_long %>%
  mutate(rank_label = factor(paste0("Top ", rank), levels = rev(rank_levels)))

# Full-length bar coloured by the dominant motif, with the breaks drawn on top
bars <- top_struct %>%
  left_join(dominant, by = "rank") %>%
  mutate(rank_label = factor(paste0("Top ", rank), levels = rev(rank_levels)))

# Dominant motifs are always grey; other motifs get distinct colours
dominant_motifs <- unique(dominant$dominant_motif)
break_motifs <- setdiff(unique(breaks_long$motif), dominant_motifs)
motif_colours <- c(
  setNames(rep("grey85", length(dominant_motifs)), dominant_motifs),
  setNames(scales::hue_pal()(max(length(break_motifs), 1))[seq_along(break_motifs)], break_motifs)
)

p_breaks <- ggplot() +
  geom_col(
    data = bars,
    aes(x = units, y = rank_label, fill = dominant_motif),
    width = 0.7
  ) +
  geom_tile(
    data = breaks_long,
    aes(x = pos - 0.5, y = rank_label, fill = motif),
    width = 1, height = 0.7
  ) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(hjust = 0.5)
  ) +
  scale_fill_manual(values = motif_colours) +
  labs(
    title = "Break positions in top repeat structures",
    x = "Position in repeat (unit number)",
    y = "Top structures",
    fill = "Motif"
  )

ggsave(output_file, p_breaks, width = 9, height = 5, dpi = 300)
