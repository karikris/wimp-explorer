args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
config <- jsonlite::fromJSON(args[[1]])
input <- args[[2]]
files <- list.files(input, pattern = "-pairs.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0L)
pdf(file.path(input, "published-versus-recomputed.pdf"), width = config$plots$width_inches,
     height = config$plots$height_inches, onefile = TRUE)
for (file in files) {
  data <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
  for (field in c("avg_logFC", "pct.1", "pct.2")) {
    x <- data[[paste0("published_", field)]]
    y <- data[[paste0("recomputed_", field)]]
    if (!length(x)) {
      plot.new()
      title(main = paste(basename(file), field, "No shared genes"))
    } else {
      plot(x, y, pch = 16, cex = config$plots$point_size, xlab = paste("Published", field),
           ylab = paste("Recomputed", field), main = paste(basename(dirname(file)), basename(file)))
      abline(a = 0, b = 1, lty = 2)
    }
  }
}
dev.off()
