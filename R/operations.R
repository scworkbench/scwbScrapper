register_operation_pack <- function() {
    scworkbench::wb_operation_pack_register(
        system.file("scworkbench", "operation-pack.json", package = "scwbScrapper"),
        list(`scwbscrapper::rna_qc` = .qc,
             `scwbscrapper::normalize_rna` = .normalize,
             `scwbscrapper::variable_genes` = .hvg,
             `scwbscrapper::pseudobulk` = .aggregate))
}

# The transport reads blocks. The scientific methods see the full selection
# so that neither QC thresholds nor fitted trends depend on block size.
.input <- function(readers, params, context, logcounts = FALSE, groups = NULL) {
    axis <- context$inputs$matrix
    blocks <- scworkbench::wb_partition_axis(axis$cells, params$chunk_size)
    assay <- do.call(cbind, unname(lapply(blocks, function(cells)
        scwbBioc::read_assay(readers$matrix_chunks, axis$features, cells))))
    if (logcounts) return(scwbBioc::make_se(list(logcounts = assay)))
    values <- if (inherits(assay, "dgCMatrix")) assay@x else assay
    if (any(!is.finite(values)) || any(values < 0) || any(values != floor(values)))
        stop("Supply nonnegative integer RNA counts.")
    cd <- if (!is.null(groups)) list(group = groups)
    scwbBioc::make_se(list(counts = assay), col_data = cd)
}

.qc <- function(readers, writers, params, context) {
    se <- .input(readers, params, context)
    x <- scrapper::quickRnaQc.se(se, subsets = list(), filter.cells = FALSE)
    writers$write_terminal_primitive("metrics",
        scwbBioc::extract_obs_table(x, "scrapper_rna_qc", "cell"))
    invisible(list(status = "ok"))
}

.normalize <- function(readers, writers, params, context) {
    se <- .input(readers, params, context)
    totals <- Matrix::colSums(SummarizedExperiment::assay(se, "counts"))
    if (any(totals <= 0)) stop("Exclude zero-depth cells before normalization.")
    x <- scrapper::normalizeRnaCounts.se(se, size.factors = totals / params$scale_factor,
        center = FALSE, more.norm.args = list(log.base = exp(1)))
    scwbBioc::extract_matrix(x, "logcounts", writers = writers, block_size = params$chunk_size,
        meta = list(source_matrix_id = context$input_ids$matrix,
            output_matrix_id = params$output_matrix_id, transform = "log1p_cp",
            scale_factor = params$scale_factor, source = "scrapper"))
    invisible(list(status = "ok"))
}

.hvg <- function(readers, writers, params, context) {
    se <- .input(readers, params, context, logcounts = TRUE)
    x <- scrapper::chooseRnaHvgs.se(se, top = params$top)
    writers$write_terminal_primitive("genes",
        scwbBioc::extract_feature_table(x, "scrapper_variable_genes"))
    invisible(list(status = "ok"))
}

.aggregate <- function(readers, writers, params, context) {
    se <- .input(readers, params, context, groups = readers$groups())
    g <- SummarizedExperiment::colData(se)$group
    if (anyNA(g) || any(!nzchar(trimws(g)))) stop("Every selected cell needs a nonempty group.")
    x <- scrapper::aggregateAcrossCells.se(se, factors = list(group = g), include.coldata = FALSE)
    cd <- SummarizedExperiment::colData(x)
    sums <- SummarizedExperiment::assay(x, "sums")
    # Group IDs are not cell IDs. Preserve the feature-by-group relation explicitly.
    d <- data.frame(feature_id = rep(rownames(x), ncol(x)),
        group = rep(as.character(cd$factor.group), each = nrow(x)),
        n_cells = rep(as.integer(cd$counts), each = nrow(x)), total = as.numeric(sums))
    writers$write_terminal_primitive("totals",
        scwbBioc::extract_obs_table(d, "scrapper_pseudobulk", "feature_group"))
    invisible(list(status = "ok"))
}
