library(tidyverse)

# Check input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript plot_units_distribution.R <input.tsv> <output.png>")
}

# Input tsv file
input_file <- args[1]
output_file <- args[2]
if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

# Read allele data
allele_data <- read_tsv(input_file, show_col_types = FALSE)

# Check required columns
required_columns <- c("repeat_units", "reads", "allele_type")

if (!all(required_columns %in% colnames(allele_data))) {
  stop("Input file must contain: ",
       paste(required_columns, collapse = ", "))
}

if (nrow(allele_data) == 0) {
  p_length <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No repeat-length data found") +
    theme_void() +
    labs(title = "Combined repeat-length distribution")
} else {
  length_i <- allele_data %>%
    group_by(repeat_units, allele_type) %>%
    summarise(n = sum(reads), .groups = "drop") %>%
    rename(
      repeat_units_by_length = repeat_units,
      status = allele_type
    )

  p_length <- ggplot(
    length_i,
    aes(x = repeat_units_by_length, y = n, fill = status)
  ) +
    geom_col(width = 0.9) +
    scale_x_continuous(breaks = scales::breaks_width(10)) +
    expand_limits(x = 0) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 7)
    ) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(
      title = "Combined repeat-length distribution",
      x = "Repeat units by length",
      y = "Number of Reads",
      fill = "Status"
    )

}

ggsave(
  filename = output_file,
  plot = p_length,
  width = 8,
  height = 5,
  dpi = 300
)

message("Plot saved as: ", output_file)
