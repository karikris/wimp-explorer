# Shared historical pipeline. No Seurat internals are replaced or modified.
options(warn = 1)
library(Seurat)

read_config <- function(path) {
  cfg <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  stopifnot(cfg$scientific_execution_authorized,
            packageDescription("Seurat", fields = "Version") == cfg$software$Seurat,
            packageDescription("sctransform", fields = "Version") == cfg$software$sctransform,
            as.character(getRversion()) == cfg$software$R)
  cfg
}

write_json_new <- function(value, path) {
  stopifnot(!file.exists(path))
  jsonlite::write_json(value, path, pretty = TRUE, auto_unbox = TRUE, null = "null", digits = NA)
}

write_csv_new <- function(value, path) {
  stopifnot(!file.exists(path))
  for (name in names(value)) {
    if (is.numeric(value[[name]])) {
      x <- value[[name]]
      value[[name]] <- ifelse(is.na(x), NA_character_, sprintf("%.17g", x))
    }
  }
  write.table(value, path, sep = ",", row.names = FALSE, col.names = TRUE,
              quote = TRUE, na = "", dec = ".", eol = "\n")
}

read_raw <- function(cfg) {
  counts <- Read10X(data.dir = cfg$input$directory, gene.column = cfg$input$gene_column,
                    unique.features = cfg$input$unique_features)
  stopifnot(inherits(counts, "sparseMatrix"), nrow(counts) == cfg$input$features,
            ncol(counts) == cfg$input$provided_cells,
            length(rownames(counts)) == nrow(counts),
            length(colnames(counts)) == ncol(counts),
            !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
            all(is.finite(counts@x)), all(counts@x >= 0), all(counts@x == floor(counts@x)))
  counts
}

source_barcodes <- function(cfg, native) {
  original <- readLines(gzfile(file.path(cfg$input$directory, "barcodes.tsv.gz")))
  stopifnot(!anyDuplicated(original))
  if (all(native %in% original)) return(original[match(native, original)])
  # Read10X before Seurat 3.1.5 strips the uniform -1 suffix. Keep native IDs
  # internally, and expose the actual deposited barcode as a separate field.
  stripped <- sub("-1$", "", original)
  stopifnot(!anyDuplicated(stripped), all(native %in% stripped))
  original[match(native, stripped)]
}

make_qc <- function(counts, condition, thresholds, original_barcodes) {
  object <- CreateSeuratObject(counts = counts, project = "Bezrutczyk2021",
               min.cells = condition$object_minimums$min_cells,
               min.features = condition$object_minimums$min_features)
  object$source_barcode <- unname(original_barcodes[colnames(object)])
  plastid <- unlist(condition$plastid_prefixes, use.names = FALSE)
  mitochondrial <- unlist(condition$mitochondrial_prefixes, use.names = FALSE)
  pt_pattern <- paste0("^(", paste(plastid, collapse = "|"), ")")
  mt_pattern <- paste0("^(", paste(mitochondrial, collapse = "|"), ")")
  stopifnot(length(grep(pt_pattern, rownames(object))) > 0L,
            length(grep(mt_pattern, rownames(object))) > 0L)
  object[["percent.pt"]] <- PercentageFeatureSet(object, pattern = pt_pattern, assay = "RNA")
  object[["percent.mt"]] <- PercentageFeatureSet(object, pattern = mt_pattern, assay = "RNA")
  metadata <- object[[]]
  keep <- metadata$percent.pt < thresholds$plastid_percent_exclusive &
    metadata$percent.mt < thresholds$mitochondrial_percent_exclusive &
    metadata$nFeature_RNA > thresholds$min_features_exclusive &
    metadata$nFeature_RNA < thresholds$max_features_exclusive
  stopifnot(all(!is.na(keep)))
  list(object = object, metadata = metadata, keep = keep,
       plastid_features = length(grep(pt_pattern, rownames(object))),
       mitochondrial_features = length(grep(mt_pattern, rownames(object))))
}

save_session <- function(directory) {
  writeLines(capture.output(sessionInfo()), file.path(directory, "sessionInfo.txt"))
}

save_rds_new <- function(value, path) {
  stopifnot(!file.exists(path))
  saveRDS(value, path, version = 2, compress = "gzip")
}

cluster_call <- function(object, resolution, cfg) {
  FindClusters(object, resolution = resolution, algorithm = cfg$clustering$algorithm,
       modularity.fxn = cfg$clustering$modularity_function,
       n.start = cfg$clustering$n_start, n.iter = cfg$clustering$n_iter,
       random.seed = cfg$clustering$seed, group.singletons = cfg$clustering$group_singletons,
       verbose = TRUE)
}

pca_neighbors <- function(object, cfg) {
  object <- RunPCA(object, assay = "SCT", features = NULL,
       npcs = cfg$pca$npcs, rev.pca = cfg$pca$reverse,
       weight.by.var = cfg$pca$weight_by_variance, seed.use = cfg$pca$seed,
       verbose = TRUE)
  stopifnot(ncol(Embeddings(object, "pca")) >= max(unlist(cfg$neighbors$dims)))
  FindNeighbors(object, reduction = "pca", dims = unlist(cfg$neighbors$dims),
       k.param = cfg$neighbors$k, compute.SNN = cfg$neighbors$compute_snn,
       prune.SNN = cfg$neighbors$prune_snn, nn.method = cfg$neighbors$method,
       nn.eps = cfg$neighbors$epsilon, verbose = TRUE)
}

fit_core <- function(raw, condition, cfg) {
  original <- setNames(source_barcodes(cfg, colnames(raw)), colnames(raw))
  qc <- make_qc(raw, condition, cfg$qc, original)
  n <- sum(qc$keep)
  if (cfg$execution_mode == "faithful") stopifnot(n == cfg$targets$cells_after_qc)
  stopifnot(n > max(unlist(cfg$neighbors$dims)))
  object <- subset(qc$object, cells = colnames(qc$object)[qc$keep])
  object <- SCTransform(object, assay = "RNA", new.assay.name = "SCT",
       do.correct.umi = cfg$sct$correct_umi, ncells = cfg$sct$ncells,
       variable.features.n = cfg$sct$variable_features,
       variable.features.rv.th = cfg$sct$residual_variance_threshold,
       vars.to.regress = NULL, do.scale = cfg$sct$scale, do.center = cfg$sct$center,
       conserve.memory = cfg$sct$conserve_memory,
       return.only.var.genes = cfg$sct$return_only_variable_genes,
       seed.use = cfg$sct$seed, verbose = TRUE)
  stopifnot(DefaultAssay(object) == "SCT")
  object <- pca_neighbors(object, cfg)
  cluster_call(object, cfg$clustering$resolution, cfg)
}

marker_consensus <- function(object, labels, genes) {
  stopifnot(all(genes %in% rownames(object[["SCT"]])))
  values <- GetAssayData(object, assay = "SCT", slot = "data")[genes, , drop = FALSE]
  groups <- sort(unique(as.character(labels)))
  means <- sapply(groups, function(group) Matrix::rowMeans(values[, labels == group, drop = FALSE]))
  if (is.null(dim(means))) means <- matrix(means, ncol = length(groups))
  colnames(means) <- groups
  rownames(means) <- genes
  votes <- apply(means, 1, function(row) {
    winner <- which(row == max(row))
    if (length(winner) == 1L && max(row) > 0) groups[[winner]] else NA_character_
  })
  list(means = means, votes = votes, unanimous = !anyNA(votes) && length(unique(votes)) == 1L,
       label = if (!anyNA(votes) && length(unique(votes)) == 1L) votes[[1]] else NA_character_)
}

markers <- function(object, cells1, cells2, settings, positive, log_threshold, min_pct) {
  stopifnot(length(cells1) >= settings$min_cells_group,
            length(cells2) >= settings$min_cells_group,
            !length(intersect(cells1, cells2)))
  # Parallelize only the independent, unfiltered per-gene tests. Normalization,
  # PCA and clustering keep their original sequential future plan.
  if (!positive) {
    stopifnot(settings$unfiltered_backend == "multicore", settings$unfiltered_workers >= 1L)
    previous_plan <- future::plan()
    on.exit(future::plan(previous_plan), add = TRUE)
    future::plan(future::multicore, workers = settings$unfiltered_workers)
    stopifnot(future::nbrOfWorkers() == settings$unfiltered_workers)
  }
  result <- FindMarkers(object, ident.1 = cells1, ident.2 = cells2,
       assay = "SCT", slot = "data", test.use = settings$test,
       logfc.threshold = log_threshold, min.pct = min_pct,
       min.diff.pct = as.numeric(settings$min_diff_pct), only.pos = positive,
       max.cells.per.ident = Inf, random.seed = settings$seed,
       latent.vars = NULL, min.cells.feature = settings$min_cells_feature,
       min.cells.group = settings$min_cells_group, pseudocount.use = settings$pseudocount,
       verbose = TRUE)
  stopifnot(all(is.finite(as.matrix(result[, setdiff(names(result), c("p_val", "p_val_adj")), drop = FALSE]))),
            !any(is.infinite(result$p_val)), !any(is.infinite(result$p_val_adj)),
            all(result$p_val >= 0 & result$p_val <= 1, na.rm = TRUE),
            all(result$p_val_adj >= 0 & result$p_val_adj <= 1, na.rm = TRUE),
            all(result$pct.1 >= 0 & result$pct.1 <= 1),
            all(result$pct.2 >= 0 & result$pct.2 <= 1))
  if (!nrow(result)) result <- data.frame(p_val = numeric(), avg_logFC = numeric(),
                         pct.1 = numeric(), pct.2 = numeric(), p_val_adj = numeric())
  undefined <- is.na(result$p_val) | is.na(result$p_val_adj)
  if (any(undefined)) {
    stopifnot(isTRUE(settings$allow_undefined_probabilities))
    cat("NATIVE BIMOD FAILURE:", sum(undefined), "of", nrow(result),
        "returned genes have undefined probability; preserved as missing diagnostic statistics\n",
        file = stderr())
  }
  result$native_test_status <- ifelse(undefined, "native_bimod_undefined_probability", "native_probability_defined")
  result$native_p_value_state <- ifelse(is.nan(result$p_val), "NaN",
                                       ifelse(is.na(result$p_val), "NA", "finite"))
  result$gene_id <- rownames(result)
  result$n_cells_1 <- rep(length(cells1), nrow(result))
  result$n_cells_2 <- rep(length(cells2), nrow(result))
  result
}

comparisons <- function(object, cfg) {
  labels <- as.character(object$stageA_cluster)
  cells <- colnames(object)
  bs_labels <- c("BS", "abBS", "adBS")
  ms <- sort(setdiff(unique(labels), bs_labels))
  result <- list()
  for (name in ms) {
    result[[name]] <- list(cells1 = cells[labels == name], cells2 = cells[labels != name])
  }
  for (name in intersect(c("abBS", "adBS"), unique(labels))) {
    other <- if (name == "abBS") "adBS" else "abBS"
    ref <- if (cfg$subcluster_DE_reference == "other_BS_subcluster") labels == other else labels != name
    result[[name]] <- list(cells1 = cells[labels == name], cells2 = cells[ref])
  }
  bs <- labels %in% bs_labels
  stopifnot(sum(bs) >= cfg$DE$min_cells_group, sum(!bs) >= cfg$DE$min_cells_group)
  result[["BS (both clusters)"]] <- list(cells1 = cells[bs], cells2 = cells[!bs])
  result[["MS (all clusters)"]] <- list(cells1 = cells[!bs], cells2 = cells[bs])
  result
}

comparison_key <- function(name) {
  gsub("[^A-Za-z0-9]+", "_", name)
}

canonical_marker_table <- function(object, pair, settings, positive, threshold, min_pct) {
  table <- markers(object, pair$cells1, pair$cells2, settings, positive, threshold, min_pct)
  table$avg_logFC_ln <- table$avg_logFC
  table$log2FC <- table$avg_logFC_ln / log(2)
  table
}
