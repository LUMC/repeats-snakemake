# An R script to plot top structures.

library(tidyverse)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript plot_top_structures.R <input.tsv> <output.png>")
}

# Input TSV file
input_file <- args[1]
output_file <- args[2]

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

# Check required columns
required_columns <- c("allele", "reads", "allele_type")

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
  mutate(allele = as.character(allele), reads = as.numeric(reads))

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

p_structures <- top_struct %>%
  ggplot(aes(x = reads, y = fct_reorder(allele, reads), fill = allele_type)) +
  geom_col() +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 7)
  ) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(
    title = "Top repeats structures",
    x = "Number of Reads",
    y = "Top Alleles",
    fill = "Status"
  )

ggsave(output_file, p_structures, width = 7, height = 5, dpi = 300)
