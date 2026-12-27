args <- commandArgs(TRUE)
if (length(args)>=2L) .libPaths(c(args[[1]],.libPaths()))
library(scworkbench)
exercise <- function() {
    wb_operation_pack_load("scwbScrapper")
    path <- tempfile("scrapper-")
    b <- wb_init_bundle(path)
    on.exit({wb_close_bundle(b); unlink(path,recursive=TRUE)})
    set.seed(106)
    cells <- sprintf("cell%03d", sample(120))
    genes <- sprintf("gene%03d",seq_len(256))
    groups <- rep(c("B","A","Z"),length.out=120)
    raw <- matrix(rpois(256*120, rep(seq(.2,5,length.out=256),120)),256,
        dimnames=list(genes,cells))
    wb_define_cells(b,cells,metadata=data.frame(cell_id=cells, sample=groups))
    wb_attach_matrix(b,"rna", Matrix::Matrix(raw,sparse=TRUE),feature_type="gene")
    g <- wb_session_run_op(wb_session_new(),b,"metadata_cell_vector",
        inputs=list(source_column="sample",vector_name="sample",value_type="categorical",min_cells=1L))
    p <- wb_session_promote_current(b,g$session,outputs="vector")
    key <- wb_ref_artifact(p$promoted$artifact_id[[1L]],"vector")
    wb_session_discard(g$session)
    run <- function(op,slot,mat="rna",...) {
        message("Running ",op)
        z <- wb_session_run_op(wb_session_new(),b,paste0("scwbscrapper::",op),
            inputs=list(matrix=mat,chunk_size=31L,min_cells=1L,...))
        p <- wb_session_promote_current(b,z$session,outputs=slot)
        ans <- z$run$outputs[[slot]]
        if (slot!="matrix") {
            manifest <- jsonlite::read_json(system.file("scworkbench","operation-pack.json",package="scwbScrapper"))
            spec <- Filter(function(item) item$name==op,manifest$operations)[[1]]
            cols <- spec$public_interface$outputs[[1]]$columns
            stopifnot(identical(names(ans$table),vapply(cols,function(item) item$name,"")))
            for (field in cols) {
                val <- ans$table[[field$name]]
                stopifnot(if (field$type=="numeric") is.numeric(val) else typeof(val)==field$type)
            }
        }
        wb_session_discard(z$session)
        dst <- NULL
        if (slot=="matrix") {
            dstpath <- tempfile("replay-")
            dst <- wb_init_bundle(dstpath)
            on.exit({wb_close_bundle(dst); unlink(dstpath,recursive=TRUE)})
            wb_define_cells(dst,cells,metadata=data.frame(cell_id=cells,sample=groups))
            wb_attach_matrix(dst,"rna",Matrix::Matrix(raw,sparse=TRUE),feature_type="gene")
        }
        r <- wb_prov_validate_replay(b,p$provenance_snapshot_id,profile="strict",strict=TRUE,destination_bundle=dst)
        stopifnot(isTRUE(r$summary$valid),length(r$per_output$output_match)==1L,all(r$per_output$output_match))
        wb_session_discard(r$replay_session)
        message("PASS publication and replay ",op)
        ans
    }
    qc <- run("rna_qc","metrics")$table
    stopifnot(identical(qc$cell_id,cells),all(qc$sum==colSums(raw)),all(qc$detected==colSums(raw>0)),is.logical(qc$keep))
    pb <- run("pseudobulk","totals",groups=key)$table
    stopifnot(nrow(pb)==256*3,all(pb$n_cells==40))
    for (k in unique(groups)) {
        rows <- pb[pb$group==k,]
        stopifnot(identical(rows$feature_id,genes),all(rows$total==rowSums(raw[,groups==k])))
    }
    run("normalize_rna","matrix",output_matrix_id="logrna",scale_factor=10000)
    hv <- run("variable_genes","genes","logrna",top=30L)$table
    logged <- log1p(t(t(raw)/colSums(raw))*10000)
    stopifnot(identical(hv$feature_id,genes),max(abs(hv$means-rowMeans(logged)))<1e-8,
              max(abs(hv$variances-apply(logged,1,var)))<1e-8, sum(hv$hvg)>0)
    message("PASS QC, group totals, log expression and variance checks")
    observed <- as.matrix(wb_slice(b,"logrna",features=genes,cells=cells))
    stopifnot(identical(dimnames(observed),dimnames(logged)), max(abs(observed-logged))<1e-10)
    expected <- scrapper::chooseRnaHvgs.se(scwbBioc::make_se(list(logcounts=logged)), top=30L)
    stopifnot(identical(hv$hvg,SummarizedExperiment::rowData(expected)$hvg))
}
reject_bad_inputs <- function() {
    ids <- paste0("c",1:5)
    raw <- matrix(1,5,5,dimnames=list(paste0("f",1:5),ids))
    ctx <- list(inputs=list(matrix=list(features=rownames(raw), cells=ids)))
    readers <- list(matrix_chunks=function(features,cells)
        wb_prim_matrix_values(raw[features,cells,drop=FALSE]),
        groups=function() wb_prim_cell_vector(setNames(c("A","A","B","","B"),ids)))
    reject <- function(method,pattern) {
        runner <- utils::getFromNamespace(method,"scwbScrapper")
        err <- tryCatch(runner(readers,list(),list(chunk_size=3L),ctx),error=identity)
        stopifnot(inherits(err,"error"),grepl(pattern,conditionMessage(err)))
    }
    reject(".aggregate","nonempty group")
    raw[,1] <- 0
    reject(".normalize","zero-depth")
    raw[1,2] <- 0.125
    reject(".qc","integer RNA counts")
    raw[1,2] <- -1
    reject(".aggregate","integer RNA counts")
}
report <- wb_operation_pack_sdk_cases(list(rna_lifecycle=exercise,invalid_inputs=reject_bad_inputs))
if (length(args)>=2L) saveRDS(report,args[[2]])
stopifnot(report$qualified)
