test_that("datatable.to.website.ptm reproduces the reference output", {
    skip_if_not_installed("gplots")
    skip_if_not_installed("RColorBrewer")
    df <- fixture("input_table.rds")
    r <- ref()
    withr::local_dir(withr::local_tempdir())
    set.seed(1)
    expect_identical(datatable.to.website.ptm(df, gene.id.column = "mgi_symbol", n.hm.cluster = 4), r$ptm_default)
    set.seed(1)
    expect_identical(
        datatable.to.website.ptm(df, gene.id.column = "ENSMUSG", count.data = TRUE, heatmap.preprocessing = "lg2",
                                 selector4heatmap.cols = "norm_counts", n.cluster.genes = 150, n.hm.cluster = 5),
        r$ptm_counts
    )
})

test_that("make.hm reproduces the reference and works without attaching RColorBrewer", {
    skip_if_not_installed("gplots")
    skip_if_not_installed("RColorBrewer")
    expect_false("package:RColorBrewer" %in% search())
    m <- fixture("input_matrix.rds")
    r <- ref()
    withr::local_dir(withr::local_tempdir())
    res <- bioLOGIC:::make.hm(m, filename = "", k.number = 4, hclust.method = "ward.D2", Colv = FALSE)
    expect_identical(res, r$makehm)
    expect_false(file.exists("temp.pdf"))
    bioLOGIC:::make.hm(m, filename = "hm", k.number = 3)
    expect_true(all(file.exists(c("hm.pdf", "hm.colorkey.pdf"))))
})
