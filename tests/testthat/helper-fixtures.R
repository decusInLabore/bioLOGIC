## Reference outputs were generated with the code of bioLOGIC before the
## December 2026 review (main at 45296ae) on synthetic data; see
## dev/equivalence/gen_ref.R.
fixture <- function(name) readRDS(test_path("fixtures", name))
ref <- function() fixture("reference_outputs.rds")

## Minimal stand-in for the bioLOGIC analysis object (slots used by the package)
if (!methods::isClass("bioLOGIC")) {
    methods::setClass("bioLOGIC", methods::representation(
        parameterList = "list", databaseTable = "data.frame",
        dfDesign = "data.frame", dbDetailList = "list"
    ))
}
make_obj <- function(databaseTable, outputDir) {
    s <- paste0(rep(c("A", "B"), each = 3), "_", 1:3)
    methods::new("bioLOGIC",
        databaseTable = databaseTable,
        dfDesign = data.frame(sample.id = s, comp_1 = 1, comp_2 = 1),
        parameterList = list(
            geneIDcolumn = "mgi_symbol", primaryAlignmentGeneID = "ENSMUSG",
            outputDir = paste0(outputDir, "/"), project_id = "TST1",
            labname = "Test", cat.ref.db.table = "TST1_cat",
            rnaseqdbTableName = "TST1_rna_seq_table", displayPTMcolumn = "mgi_symbol",
            heamap.headline.text = "Heatmap", count.table.headline = "Counts",
            count.table.sidelabel = "norm counts"
        ),
        dbDetailList = list(primDataDB = "tst_data")
    )
}
