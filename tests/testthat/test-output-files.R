test_that("createAndFormatExcelOutputFiles writes the reference files", {
    skip_if_not_installed("openxlsx")
    r <- ref()
    out <- withr::local_tempdir()
    obj <- make_obj(r$ptm_default, out)
    expect_output(val <- createAndFormatExcelOutputFiles(obj), "Excel output files")
    expect_identical(val, r$excel_value)
    expect_identical(readLines(file.path(out, "TST1.result.table.txt")), r$excel_result_txt)
    expect_identical(readLines(file.path(out, "TST1.metacore.input.file.txt")), r$excel_metacore_txt)
    expect_identical(openxlsx::read.xlsx(file.path(out, "TST1.result.table.xlsx")), r$excel_result_xlsx)
})

test_that("createSettingsFile writes the reference settings.php", {
    r <- ref()
    web <- withr::local_tempdir()
    withr::local_dir(getwd())  # the function changes the working directory
    s <- paste0(rep(c("A", "B"), each = 3), "_", 1:3)
    obj <- make_obj(r$ptm_default, web)
    assign("sample.colors", rainbow(6), envir = globalenv())
    withr::defer(rm("sample.colors", envir = globalenv()))
    val <- createSettingsFile(obj, df.data = r$ptm_default, sample.order = paste0("norm_counts_", s), heatmapSampleOrder = "",
        venn.slider.selector.strings = c("contrast_1_logFC", "contrast_2_padj"), plot.selection.strings = c("_logFC", "_lg10p"),
        webSiteDir = web, project_id = "TST1", pcaDbTable = "TST1_PCA")
    expect_identical(val, r$settings_value)
    expect_identical(readLines(file.path(web, "TST1", "settings.php")), r$settings_php)
    expect_identical(normalizePath(getwd()), normalizePath(web))
})

test_that("createSettingsFile falls back to count.sample.colors without sample.colors", {
    r <- ref()
    web <- withr::local_tempdir()
    withr::local_dir(getwd())
    expect_false(exists("sample.colors", envir = globalenv()))
    s <- paste0(rep(c("A", "B"), each = 3), "_", 1:3)
    createSettingsFile(make_obj(r$ptm_default, web), df.data = r$ptm_default, sample.order = paste0("norm_counts_", s),
        count.sample.colors = rainbow(6), venn.slider.selector.strings = "contrast_1_logFC", plot.selection.strings = "_logFC",
        webSiteDir = web, project_id = "TST2")
    php <- readLines(file.path(web, "TST2", "settings.php"))
    expect_true(any(grepl(rainbow(6)[1], php, fixed = TRUE)))
})
