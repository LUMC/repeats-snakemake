# An R script to plot top repeat structures and their break positions side by side.

library(tidyverse)
library(gtable)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop("Usage: Rscript plot_top_structures.R <top_structures.tsv> <breaks.tsv> <output.png>")
}

structures_file <- args[1]
breaks_file <- args[2]
output_file <- args[3]

if (!file.exists(structures_file)) {
  stop("Input file not found: ", structures_file)
}
if (!file.exists(breaks_file)) {
  stop("Input file not found: ", breaks_file)
}

top_struct <- read_tsv(
  structures_file,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
)
required_struct_cols <- c("allele", "reads", "allele_type")
if (!all(required_struct_cols %in% colnames(top_struct))) {
  stop("Input file must contain: ", paste(required_struct_cols, collapse = ", "))
}

breaks_df <- read_tsv(
  breaks_file,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
)
required_breaks_cols <- c("allele", "known_motifs")
if (!all(required_breaks_cols %in% colnames(breaks_df))) {
  stop("Input file must contain: ", paste(required_breaks_cols, collapse = ", "))
}

# Header-only input (no body content): write a placeholder plot to avoid snakemake errors
if (nrow(top_struct) == 0 || nrow(breaks_df) == 0) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No repeat structures found") +
    theme_void() +
    labs(title = "Top alleles") +
    theme(plot.title = element_text(hjust = 0.5))
  ggsave(output_file, p_empty, width = 12, height = 5, dpi = 300)
  quit(save = "no", status = 0)
}

top_struct <- top_struct %>%
  mutate(
    allele = as.character(allele),
    reads = as.numeric(reads),
    rank = row_number()
  )

rank_levels <- rev(top_struct$rank)

wrap_label <- function(s, width = 20) {
  motifs <- str_extract_all(s, "[A-Za-z]+\\(\\d+\\)")[[1]]
  if (length(motifs) == 0) {
    return(s)
  }

  lines <- character()
  line <- ""
  for (motif in motifs) {
    candidate <- if (line == "") motif else paste0(line, motif)
    if (nchar(candidate) > width && line != "") {
      lines <- c(lines, line)
      line <- motif
    } else {
      line <- candidate
    }
  }
  if (line != "") {
    lines <- c(lines, line)
  }
  paste(lines, collapse = "\n")
}
wrapped_labels <- vapply(top_struct$allele, wrap_label, character(1))

p_structures <- top_struct %>%
  mutate(rank_f = factor(rank, levels = rank_levels)) %>%
  ggplot(aes(x = reads, y = rank_f, fill = allele_type)) +
  geom_col(width = 0.7) +
  scale_y_discrete(
    labels = setNames(wrapped_labels, as.character(top_struct$rank)),
    expand = expansion(add = 0.6)
  ) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3)) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = "Top alleles",
    x = "Number of Reads",
    y = "Top Alleles",
    fill = "Status"
  )

# Parse <motif>(<count>) from each allele into contiguous base-pair intervals
segments <- breaks_df %>%
  mutate(rank = row_number()) %>%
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
  ungroup() %>%
  mutate(y_pos = as.numeric(factor(rank, levels = rank_levels)))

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
    limits = c(0.4, nrow(top_struct) + 0.6),
    expand = c(0, 0)
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.05))) +
  scale_fill_manual(values = motif_colours, breaks = names(motif_colours)) +
  theme_bw() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = "Repeat content",
    x = "Positions (base pairs)",
    fill = "Motif"
  )

pdf(NULL)
g1 <- ggplotGrob(p_structures)
g2 <- ggplotGrob(p_breaks)
g1$widths[g1$layout$l[g1$layout$name == "panel"]] <- grid::unit(1, "null")
g2$widths[g2$layout$l[g2$layout$name == "panel"]] <- grid::unit(2, "null")
max_heights <- grid::unit.pmax(g1$heights, g2$heights)
g1$heights <- max_heights
g2$heights <- max_heights
combined <- cbind(g1, g2, size = "first")

ggsave(output_file, combined, width = 12, height = 5, dpi = 300)
dev.off()
