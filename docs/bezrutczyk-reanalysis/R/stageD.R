args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source("/code/common.R")
cfg <- read_config(args[[1]])
out <- args[[2]]
parent <- jsonlite::fromJSON(file.path(cfg$stageC_directory, "stage.json"))
stopifnot(parent$stage == "C")
if (!parent$strict_pass) stopifnot(cfg$execution_mode == "diagnostic", cfg$diagnostic_stage_progression_authorized)
raw <- read_raw(cfg)
object <- fit_core(raw, cfg$condition, cfg)
labels <- as.character(Idents(object))
consensus <- marker_consensus(object, labels, unlist(cfg$markers$bundle_sheath))
write_csv_new(data.frame(gene_id = rownames(consensus$means), consensus$means, check.names = FALSE),
              file.path(out, "dataset-B-identity-marker-means.csv"))
if (!consensus$unanimous) {
  write_json_new(list(stage = "D_dataset_B", status = "Needs_identity_review",
                       votes = as.list(consensus$votes), n_cells = ncol(object)),
                 file.path(out, "stage.json"))
} else {
  bs <- labels == consensus$label
  pair <- list(cells1 = colnames(object)[bs], cells2 = colnames(object)[!bs])
  cat(format(Sys.time(), tz = "UTC"), "D starting dataset-B unfiltered BS/non-BS comparison; native future workers",
      cfg$DE$unfiltered_workers, "\n")
  table <- canonical_marker_table(object, pair, cfg$DE, FALSE,
                                   cfg$unfiltered$logfc_threshold, cfg$unfiltered$min_pct)
  table$fdr_bh_all <- p.adjust(table$p_val, method = "BH")
  table$comparison <- "dataset_B_BS_vs_other_cells"
  table$reference_identity <- "non_BS; mesophyll hypothesis requires review of marker means"
  write_csv_new(table, file.path(out, "dataset-B-BS-vs-other.csv"))
  write_csv_new(data.frame(barcode = colnames(object), source_barcode = object$source_barcode, raw_cluster = labels,
                            tissue_hypothesis = ifelse(bs, "BS", "non_BS")),
                file.path(out, "dataset-B-barcode-clusters.csv"))
  save_rds_new(object, file.path(out, "dataset-B.rds"))
  write_json_new(list(stage = "D_dataset_B", status = "Completed_diagnostic", n_cells = ncol(object),
                       expected_cells = cfg$targets$cells_after_qc,
                       cell_target_met = ncol(object) == cfg$targets$cells_after_qc,
                       BS_cells = sum(bs), other_cells = sum(!bs), comparisons = "dataset-B-BS-vs-other.csv",
                       undefined_native_probabilities = sum(is.na(table$p_val)),
                       BH_family_size = sum(!is.na(table$p_val)),
                       independent_biological_replicates_established = FALSE,
                       modern_method_changes_run = FALSE, WIMP_publication_authorized = FALSE),
                 file.path(out, "stage.json"))
}
save_session(out)
