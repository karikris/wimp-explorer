args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source("/code/common.R")
cfg <- read_config(args[[1]])
out <- args[[2]]
parent <- jsonlite::fromJSON(file.path(cfg$stageA_directory, "stage.json"))
stopifnot(parent$stage == "A", parent$status %in% c("Completed", "Completed_diagnostic"))
if (parent$status == "Completed_diagnostic") stopifnot(cfg$execution_mode %in% c("diagnostic", "methods_as_written"))
object <- readRDS(file.path(cfg$stageA_directory, "stageA.rds"))
pairs <- comparisons(object, cfg)
files <- list()
test_status <- list()
for (name in names(pairs)) {
  pair <- pairs[[name]]
  cat(format(Sys.time(), tz = "UTC"), "B starting", name,
      "cells", length(pair$cells1), "vs", length(pair$cells2),
      "native future workers", cfg$DE$unfiltered_workers, "\n")
  table <- canonical_marker_table(object, pair, cfg$DE, FALSE,
                                   cfg$unfiltered$logfc_threshold, cfg$unfiltered$min_pct)
  table$fdr_bh_all <- p.adjust(table$p_val, method = "BH")
  positive <- pmax(table$pct.1, table$pct.2) > cfg$faithful$min_pct &
              table$avg_logFC_ln > cfg$faithful$logfc_threshold
  table$fdr_bh_published_style <- NA_real_
  table$fdr_bh_published_style[positive] <- p.adjust(table$p_val[positive], method = "BH")
  means <- GetAssayData(object, assay = "SCT", slot = "counts")
  data <- GetAssayData(object, assay = "SCT", slot = "data")
  table$mean_SCT_corrected_counts_1 <- Matrix::rowMeans(means[table$gene_id, pair$cells1, drop = FALSE])
  table$mean_SCT_corrected_counts_2 <- Matrix::rowMeans(means[table$gene_id, pair$cells2, drop = FALSE])
  table$mean_SCT_data_1 <- Matrix::rowMeans(data[table$gene_id, pair$cells1, drop = FALSE])
  table$mean_SCT_data_2 <- Matrix::rowMeans(data[table$gene_id, pair$cells2, drop = FALSE])
  table$comparison <- name
  table$log2FC_BS_over_M <- if (name == "BS (both clusters)") table$log2FC else
                            if (name == "MS (all clusters)") -table$log2FC else NA_real_
  filename <- paste0(comparison_key(name), ".csv")
  write_csv_new(table, file.path(out, filename))
  cat(format(Sys.time(), tz = "UTC"), "B completed", name, "tested genes", nrow(table), "\n")
  files[[name]] <- filename
  test_status[[name]] <- list(returned_genes = nrow(table),
       defined_probabilities = sum(!is.na(table$p_val)), undefined_probabilities = sum(is.na(table$p_val)),
       BH_family_size = sum(!is.na(table$p_val)),
       undefined_handling = "Native missing probabilities retained; pinned R p.adjust omits NA, with no imputation")
}
raw <- read_raw(cfg)[, colnames(object), drop = FALSE]
sct <- GetAssayData(object, assay = "SCT", slot = "counts")
sct_data <- GetAssayData(object, assay = "SCT", slot = "data")
labels <- as.character(object$stageA_cluster)
groups <- lapply(sort(unique(labels)), function(group) colnames(object)[labels == group])
names(groups) <- sort(unique(labels))
groups[["BS_combined"]] <- colnames(object)[labels %in% c("BS", "abBS", "adBS")]
groups[["MS_combined"]] <- colnames(object)[!labels %in% c("BS", "abBS", "adBS")]
groups[["all_cells"]] <- colnames(object)
expression <- list()
for (group in names(groups)) {
  cells <- groups[[group]]
  table <- data.frame(gene_id = rownames(raw), cluster = group, n_cells = length(cells),
       mean_raw_counts = Matrix::rowMeans(raw[, cells, drop = FALSE]),
       raw_detected_cells = Matrix::rowSums(raw[, cells, drop = FALSE] > 0),
       raw_pct_detected = Matrix::rowMeans(raw[, cells, drop = FALSE] > 0),
       mean_SCT_corrected_counts = NA_real_, mean_SCT_data = NA_real_,
       SCT_detected_cells = NA_real_, SCT_pct_detected = NA_real_,
       in_SCT_assay = rownames(raw) %in% rownames(sct))
  matched <- match(rownames(sct), table$gene_id)
  stopifnot(!anyNA(matched))
  table$mean_SCT_corrected_counts[matched] <- Matrix::rowMeans(sct[, cells, drop = FALSE])
  table$mean_SCT_data[matched] <- Matrix::rowMeans(sct_data[, cells, drop = FALSE])
  table$SCT_detected_cells[matched] <- Matrix::rowSums(sct[, cells, drop = FALSE] > 0)
  table$SCT_pct_detected[matched] <- Matrix::rowMeans(sct[, cells, drop = FALSE] > 0)
  table$expression_status <- ifelse(table$in_SCT_assay, "SCT_available",
      ifelse(table$raw_detected_cells == 0, "not_detected_not_tested", "detected_not_in_SCT_not_tested"))
  expression[[group]] <- table
}
expression <- do.call(rbind, expression)
stopifnot(length(unique(expression$gene_id)) == cfg$input$features)
write_csv_new(expression, file.path(out, "cluster_expression.csv"))
write_json_new(list(stage = "B", status = if (cfg$execution_mode == "faithful") "Completed" else "Completed_diagnostic",
                     data_scope = cfg$data_scope, input_accession = cfg$input$accession,
                     input_features = nrow(raw), n_cells = ncol(raw), comparisons = files,
                     native_test_status = test_status,
                     expression_file = "cluster_expression.csv", expression_rows = nrow(expression),
                     units_original = "natural_log", display_units_combined = "log2_BS_over_M",
                     scientific_validation_passed = FALSE, WIMP_publication_authorized = FALSE),
               file.path(out, "stage.json"))
save_session(out)
