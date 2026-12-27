# Synthetic RNA with three replicate labels.
library(scworkbench)
set.seed(62)
cells <- sprintf("c%03d", 1:90)
genes <- sprintf("g%03d",1:200)
counts <- matrix(rpois(18000,seq(.2,4,length.out=200)),200,dimnames=list(genes,cells))
path <- tempfile("scrapper-example-")
b <- wb_init_bundle(path)
wb_define_cells(b,cells,metadata=data.frame(cell_id=cells, replicate=rep(LETTERS[1:3],30)))
wb_attach_matrix(b,"rna",Matrix::Matrix(counts,sparse=TRUE),feature_type="gene")
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path,packs="scwbScrapper",progress=FALSE)
op <- wb$ops$scwbscrapper
sample <- wb$ops$core$metadata_cell_vector(source_column="replicate",vector_name="sample",
    value_type="categorical")
qc <- op$rna_qc(matrix="rna")
bulk <- op$pseudobulk(matrix="rna",groups=sample$vector)
norm <- op$normalize_rna(matrix="rna",output_matrix_id="logrna")
genes <- op$variable_genes(matrix=norm$matrix,top=20L)
saved <- wb$keep(groups=sample$vector, qc=qc$metrics, totals=bulk$totals, genes=genes$genes)
key <- saved$genes$key
wb$close()

wb <- scwbClient::scwb_open(path,packs="scwbScrapper",progress=FALSE)
result <- wb$get(key)
stopifnot(nrow(result$data())==200L)
print(head(result$data()))
print(result$ancestry())
print(wb$get(saved$totals$key)$ancestry())
wb$close()
