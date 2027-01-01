# scwbScrapper

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


Four scworkbench operations wrap the experiment interfaces in scrapper 1.8.0. The pack uses scwbBioc and the public scworkbench SDK. Read the [runnable example](inst/examples/rna.R) to build a synthetic bundle and inspect a retained result.

## Use from scwbClient

Open a bundle with a gene count matrix called `rna` and a categorical cell vector called `groups` in your R session.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbScrapper")
op <- wb$ops$scwbscrapper
qc <- op$rna_qc(matrix = "rna")
bulk <- op$pseudobulk(matrix = "rna", groups = groups)
norm <- op$normalize_rna(matrix = "rna", output_matrix_id = "logrna")
hv <- op$variable_genes(matrix = norm$matrix, top = 2000L)
saved <- wb$keep(qc = qc$metrics, totals = bulk$totals, genes = hv$genes)
print(saved$genes$ancestry())
wb$close()
```

QC reports depth, detection and suggested retention. Review the flags before deciding whether to exclude cells. Nothing is filtered automatically. Normalization uses natural log1p after scaling to 10,000 counts per cell by default. Remove zero-depth cells before normalization. Variable gene selection fits the mean-variance trend on the normalized measurement. The returned feature table includes every gene and a logical hvg column. The requested number is a target.

Pseudobulk uses raw counts. Choose labels that distinguish independent samples. Reusing the same label across samples pools them. The result is a long table of gene and group totals with group sizes. Group labels never become cell identifiers.

## Resources and verification

The selected assay must fit in memory. The reader binds all input blocks before calling scrapper. The chunk_size argument controls I/O, not total memory. Delayed normalization is written in column blocks. The pseudobulk table has one row per selected gene and group. Start with a manageable selection.

The integration test uses permuted identifiers and four input blocks, checks results against direct computations, promotes all four outputs and replays each under strict comparison. To prevent a name collision, matrix replay uses a second bundle with identical starting counts. Use the SDK checker on trusted local source.

```r
check <- scworkbench::wb_operation_pack_check("scwbScrapper", level = "contract", trusted = TRUE)
stopifnot(check$qualified)
print(check$method_coverage)
```
