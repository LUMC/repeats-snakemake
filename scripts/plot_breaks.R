# An R script to visualize the positions of non-dominant motifs (breaks) per structure

library(tidyverse)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript plot_breaks.R <input.tsv> <output.png>")
}

# Input TSV file
input_file <- args[1]
output_file <- args[2]

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

# Check required columns
required_columns <- c("allele", "known_motifs")

top_struct <- read_tsv(
  input_file,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
)

if (!all(required_columns %in% colnames(top_struct))) {
  stop("Input file must contain: ",
       paste(required_columns, collapse = ", "))
}
top_struct <- top_struct %>%
  mutate(rank = row_number())

# Header-only input (no structures found): write a placeholder plot and stop
if (nrow(top_struct) == 0) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No repeat structures found") +
    theme_void() +
    labs(title = "Break positions in top repeat structures")
  ggsave(output_file, p_empty, width = 9, height = 5, dpi = 300)
  quit(save = "no", status = 0)
}

# Parse <motif>(<count>) from each allele into contiguous base pair intervals
segments <- top_struct %>%
  mutate(
    known_list = str_split(coalesce(known_motifs, ""), ","),
    tokens = str_extract_all(allele, "[A-Za-z]+\\(\\d+\\)")
  ) %>%
  unnest(tokens) %>%
  mutate(
    motif = sub("\\(\\d+\\)$", "", tokens),
    count = as.integer(sub(".*\\((\\d+)\\)$", "\\1", tokens)),
    bp = nchar(motif) * count
  ) %>%
  group_by(rank) %>%
  mutate(
    xmax = cumsum(bp),
    xmin = xmax - bp
  ) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(
    is_known = motif %in% str_trim(known_list),
    motif_group = if_else(is_known, motif, "Unknown")
  ) %>%
  ungroup()

# Order y-axis top-to-bottom matching input row order
y_order <- top_struct %>%
  mutate(y_pos = rev(rank)) %>%
  select(rank, allele, y_pos)

segments <- segments %>%
  left_join(y_order %>% select(rank, y_pos), by = "rank")

# Distinct colours for known motifs; black for all unknown motifs
known_motif_names <- sort(unique(segments$motif_group[segments$motif_group != "Unknown"]))
motif_colours <- setNames(
  scales::hue_pal()(max(length(known_motif_names), 1))[seq_along(known_motif_names)],
  known_motif_names
)
if ("Unknown" %in% segments$motif_group) {
  motif_colours <- c(motif_colours, Unknown = "black")
}

p_breaks <- ggplot(segments) +
  geom_rect(
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = y_pos - 0.35,
      ymax = y_pos + 0.35,
      fill = motif_group
    )
  ) +
  scale_y_continuous(
    breaks = y_order$y_pos,
    labels = y_order$allele
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.05))) +
  scale_fill_manual(values = motif_colours, breaks = names(motif_colours)) +
  theme_bw() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  ) +
  labs(
    title = "Break positions in repeats",
    x = "Position in repeats (base pairs)",
    y = "Allele",
    fill = "Motif"
  )

ggsave(output_file, p_breaks, width = 9, height = 5, dpi = 300)
