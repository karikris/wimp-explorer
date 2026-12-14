args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
source("/code/common.R")
command <- args[[1]]
cfg <- read_config(args[[2]])
out <- args[[3]]
stopifnot(dir.exists(out))
if (command == "qc") {
  counts <- read_raw(cfg)
  results <- list()
  for (condition in cfg$qc_conditions) {
    original <- setNames(source_barcodes(cfg, colnames(counts)), colnames(counts))
    q <- make_qc(counts, condition, cfg$qc, original)
    metadata <- q$metadata
    metadata$barcode <- rownames(metadata)
    metadata$keep <- q$keep
    write_csv_new(metadata, file.path(out, paste0(condition$id, "-barcodes.csv")))
    row <- list(condition = condition$id, features_before_qc = nrow(q$object),
                cells_before_qc = ncol(q$object), retained_cells = sum(q$keep),
                expected_cells = cfg$targets$cells_after_qc,
                structural_target_met = sum(q$keep) == cfg$targets$cells_after_qc,
                plastid_features = q$plastid_features,
                mitochondrial_features = q$mitochondrial_features,
                mean_raw_UMIs_retained = mean(metadata$nCount_RNA[q$keep]),
                mean_raw_features_retained = mean(metadata$nFeature_RNA[q$keep]),
                parameters = condition)
    results[[condition$id]] <- row
    cat(condition$id, "retained", row$retained_cells, "target", row$expected_cells, "\n")
  }
  write_json_new(list(stage = "A_QC_diagnostic", status = "Completed",
                       real_GEO_counts = TRUE, conditions = results,
                       faithful_stage_A_complete = FALSE), file.path(out, "qc.json"))
  save_session(out)
} else if (command == "core") {
  raw <- read_raw(cfg)
  show_default <- function(value) if (missing(value)) "<no default>" else paste(deparse(value), collapse = " ")
  write_json_new(list(SCTransform = lapply(as.list(formals(Seurat::SCTransform)), show_default),
                       vst = lapply(as.list(formals(sctransform::vst)), show_default)),
                   file.path(out, "native-normalization-defaults.json"))
  object <- fit_core(raw, cfg$condition, cfg)
  labels <- as.character(Idents(object))
  main_n <- length(unique(labels))
  consensus <- marker_consensus(object, labels, unlist(cfg$markers$bundle_sheath))
  write_csv_new(data.frame(gene_id = rownames(consensus$means), consensus$means,
                            check.names = FALSE), file.path(out, "identity-marker-means.csv"))
  save_rds_new(object, file.path(out, "core.rds"))
  if ((!consensus$unanimous) || main_n < 2L ||
      (main_n != cfg$targets$main_clusters && cfg$execution_mode != "diagnostic")) {
    write_json_new(list(stage = "A_core", status = "Rejected_structure_or_identity",
                         n_cells = ncol(object), main_clusters = main_n,
                         marker_votes = as.list(consensus$votes)), file.path(out, "stage.json"))
  } else {
    records <- list()
    for (group in sort(unique(labels))) {
      pair <- list(cells1 = colnames(object)[labels == group], cells2 = colnames(object)[labels != group])
      table <- canonical_marker_table(object, pair, cfg$DE, TRUE,
                          cfg$faithful$logfc_threshold, cfg$faithful$min_pct)
      table$fdr <- p.adjust(table$p_val, method = "BH")
      key <- paste0("main-", group, ".csv")
      write_csv_new(table, file.path(out, key))
      records[[group]] <- list(file = key, cells = length(pair$cells1))
    }
    write_json_new(list(stage = "A_core", status = "Core_complete", n_cells = ncol(object),
                         input_features = nrow(raw), SCT_features = nrow(object[["SCT"]]),
                         main_clusters = main_n, BS_cluster = consensus$label,
                         markers = records, original_cells_target_met = ncol(object) == cfg$targets$cells_after_qc),
                   file.path(out, "stage.json"))
  }
  save_session(out)
} else if (command == "candidate") {
  object <- readRDS(cfg$core_path)
  original <- as.character(Idents(object))
  labels <- unlist(cfg$cluster_labels)
  stopifnot(all(original %in% names(labels)))
  bs_cells <- colnames(object)[labels[original] == "BS"]
  unsplit_diagnostic <- cfg$BS_subcluster_method == "unsplit_BS_diagnostic"
  if (unsplit_diagnostic) {
    stopifnot(cfg$execution_mode == "diagnostic", cfg$diagnostic_stage_progression_authorized)
    bs_labels <- rep("unresolved", length(bs_cells))
  } else if (cfg$BS_subcluster_method == "full_graph_recluster_extract_BS") {
    fine <- cluster_call(object, cfg$BS_resolution, cfg)
    bs_labels <- as.character(Idents(fine)[bs_cells])
  } else if (cfg$BS_subcluster_method == "induced_existing_graph") {
    induced <- as(object[["SCT_snn"]][bs_cells, bs_cells, drop = FALSE], "dgCMatrix")
    fine <- cluster_call(induced, cfg$BS_resolution, cfg)
    stopifnot(identical(rownames(fine), bs_cells))
    bs_labels <- as.character(fine[, 1])
  } else if (cfg$BS_subcluster_method == "subset_recompute_PCA_neighbors") {
    small <- subset(object, cells = bs_cells)
    small <- pca_neighbors(small, cfg)
    small <- cluster_call(small, cfg$BS_resolution, cfg)
    bs_labels <- as.character(Idents(small))
  } else stop("Unknown BS subcluster hypothesis")
  if (length(unique(bs_labels)) != cfg$targets$BS_subclusters && !unsplit_diagnostic) {
    write_json_new(list(stage = "A_candidate", status = "Rejected_BS_cluster_count",
                         BS_subclusters = length(unique(bs_labels)), expected = cfg$targets$BS_subclusters),
                   file.path(out, "stage.json"))
  } else {
    if (unsplit_diagnostic) {
      sweet <- list(unanimous = FALSE, label = NA_character_, votes = list())
    } else {
      small <- subset(object, cells = bs_cells)
      sweet <- marker_consensus(small, bs_labels, unlist(cfg$markers$sweet13))
      write_csv_new(data.frame(gene_id = rownames(sweet$means), sweet$means, check.names = FALSE),
                    file.path(out, "sweet13-means.csv"))
    }
    if (!sweet$unanimous && !unsplit_diagnostic) {
      write_json_new(list(stage = "A_candidate", status = "Needs_identity_review",
                           sweet13_votes = as.list(sweet$votes)), file.path(out, "stage.json"))
    } else {
      final <- unname(labels[original])
      final[match(bs_cells, colnames(object))] <- if (unsplit_diagnostic) "BS" else
                                                 ifelse(bs_labels == sweet$label, "abBS", "adBS")
      object$stageA_cluster <- final
      Idents(object) <- object$stageA_cluster
      pairs <- comparisons(object, cfg)
      files <- list()
      for (name in names(pairs)) {
        table <- canonical_marker_table(object, pairs[[name]], cfg$DE, TRUE,
                            cfg$faithful$logfc_threshold, cfg$faithful$min_pct)
        table$fdr <- p.adjust(table$p_val, method = "BH")
        filename <- paste0(comparison_key(name), ".csv")
        write_csv_new(table, file.path(out, filename))
        files[[name]] <- filename
      }
      write_csv_new(data.frame(barcode = colnames(object), source_barcode = object$source_barcode, cluster = final,
                                main_cluster = original), file.path(out, "barcode-clusters.csv"))
      save_rds_new(object, file.path(out, "stageA.rds"))
      write_json_new(list(stage = "A", status = if (cfg$execution_mode == "faithful") "Completed" else "Completed_diagnostic",
                           execution_mode = cfg$execution_mode, n_cells = ncol(object),
                           SCT_features = nrow(object[["SCT"]]), BS_cells = length(bs_cells),
                           main_clusters = length(unique(original)), BS_subclusters = length(unique(bs_labels)),
                           BS_subcluster_identities_established = !unsplit_diagnostic,
                           unavailable_comparisons = if (unsplit_diagnostic) c("abBS", "adBS") else character(),
                           MS_to_BS_ratio = (ncol(object) - length(bs_cells)) / length(bs_cells),
                           n_cells_by_cluster = as.list(table(final)),
                           comparisons = files, original_cells_target_met = ncol(object) == cfg$targets$cells_after_qc),
                     file.path(out, "stage.json"))
      save_session(out)
    }
  }
} else if (command == "plots") {
  object <- readRDS(file.path(cfg$stageA_directory, "stageA.rds"))
  umap_args <- list(object = object, reduction = "pca", dims = unlist(cfg$neighbors$dims),
       assay = "SCT", umap.method = cfg$umap$method, n.neighbors = cfg$umap$neighbors,
       n.components = cfg$umap$components, metric = cfg$umap$metric,
       n.epochs = cfg$umap$epochs, learning.rate = cfg$umap$learning_rate,
       min.dist = cfg$umap$min_distance, spread = cfg$umap$spread,
       seed.use = cfg$umap$seed, verbose = TRUE)
  if (cfg$umap$has_uwot_sgd) umap_args$uwot.sgd <- cfg$umap$uwot_sgd
  object <- do.call(RunUMAP, umap_args)
  embedding <- as.data.frame(Embeddings(object, "umap"))
  embedding$barcode <- rownames(embedding)
  embedding$cluster <- object$stageA_cluster
  write_csv_new(embedding, file.path(out, "umap-coordinates.csv"))
  pdf(file.path(out, "UMAP-and-marker-features.pdf"), width = cfg$plots$width_inches,
       height = cfg$plots$height_inches, onefile = TRUE)
  print(DimPlot(object, reduction = "umap", group.by = "stageA_cluster", label = TRUE))
  for (gene in unlist(cfg$markers$plot_features)) print(FeaturePlot(object, features = gene, reduction = "umap"))
  dev.off()
  write_json_new(list(stage = "A_visualization", status = "Completed",
                       data = "umap-coordinates.csv", plots = "UMAP-and-marker-features.pdf"),
                 file.path(out, "stage.json"))
  save_session(out)
} else {
  stop("Unknown Stage A command: ", command)
}
