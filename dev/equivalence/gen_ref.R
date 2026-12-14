## Generate test fixtures with the ORIGINAL bioLOGIC (rlib_main). Synthetic data only.
.libPaths(c("/nemo/stp/babs/working/boeings/claude/claude-science-data/orgs/cd9b5985-fd21-4bab-854b-e32b10401e3b/workspaces/c703628f-798b-4bb4-b50b-bdbd3728ed99/bio_work/rlib_main", .libPaths())); library(bioLOGIC); suppressMessages(library(RColorBrewer))
FX <- "/nemo/stp/babs/working/boeings/claude/claude-science-data/orgs/cd9b5985-fd21-4bab-854b-e32b10401e3b/workspaces/c703628f-798b-4bb4-b50b-bdbd3728ed99/bio/tests/testthat/fixtures"
set.seed(42); n <- 300; s <- paste0(rep(c("A", "B"), each = 3), "_", 1:3)
cnt <- matrix(round(2^rnorm(n * 6, 6, 2)), n, 6, dimnames = list(NULL, paste0("norm_counts_", s)))
df <- data.frame(row_id = paste0("g", 1:n), ENSMUSG = sprintf("ENSMUSG%011d", 1:n), mgi_symbol = paste0("Gene", 1:n),
  gene_type = "protein_coding", gene_description = "synthetic", cnt, check.names = FALSE, stringsAsFactors = FALSE)
for (k in 1:2) { lfc <- round(rnorm(n, 0, 1.5), 3); df[[paste0("contrast_", k, "_logFC_c", k)]] <- lfc
  df[[paste0("contrast_", k, "_padj_c", k)]] <- round(runif(n)^2, 5); df[[paste0("contrast_", k, "_stat_c", k)]] <- round(lfc * 3, 3)
  df[[paste0("contrast_", k, "_lg10p_c", k)]] <- round(abs(lfc), 3) }
df$contrast_1_logFC_c1[c(5, 17)] <- NA
saveRDS(df, file.path(FX, "input_table.rds"))
ref <- list()
set.seed(1); ref$ptm_default <- datatable.to.website.ptm(df, gene.id.column = "mgi_symbol", n.hm.cluster = 4)
set.seed(1); ref$ptm_counts <- datatable.to.website.ptm(df, gene.id.column = "ENSMUSG", count.data = TRUE, heatmap.preprocessing = "lg2", selector4heatmap.cols = "norm_counts", n.cluster.genes = 150, n.hm.cluster = 5)
m <- log2(cnt[1:60, ] + 1); m <- m - rowMeans(m); rownames(m) <- df$mgi_symbol[1:60]
saveRDS(m, file.path(FX, "input_matrix.rds"))
od <- setwd(tempdir()); ref$makehm <- bioLOGIC:::make.hm(m, filename = "", k.number = 4, hclust.method = "ward.D2", Colv = FALSE); setwd(od)
setClass("bioLOGIC", representation(parameterList = "list", databaseTable = "data.frame", dfDesign = "data.frame", dbDetailList = "list"))
out <- file.path(tempdir(), "xl"); dir.create(out)
obj <- new("bioLOGIC", databaseTable = ref$ptm_default, dfDesign = data.frame(sample.id = s, comp_1 = 1, comp_2 = 1),
  parameterList = list(geneIDcolumn = "mgi_symbol", primaryAlignmentGeneID = "ENSMUSG", outputDir = paste0(out, "/"), project_id = "TST1",
  labname = "Test", cat.ref.db.table = "TST1_cat", rnaseqdbTableName = "TST1_rna_seq_table", displayPTMcolumn = "mgi_symbol",
  heamap.headline.text = "Heatmap", count.table.headline = "Counts", count.table.sidelabel = "norm counts"), dbDetailList = list(primDataDB = "tst_data"))
ref$excel_value <- createAndFormatExcelOutputFiles(obj)
ref$excel_result_txt <- readLines(file.path(out, "TST1.result.table.txt")); ref$excel_metacore_txt <- readLines(file.path(out, "TST1.metacore.input.file.txt"))
ref$excel_result_xlsx <- openxlsx::read.xlsx(file.path(out, "TST1.result.table.xlsx"))
web <- file.path(tempdir(), "web"); dir.create(web); sample.colors <- rainbow(6); od <- getwd()
ref$settings_value <- createSettingsFile(obj, df.data = ref$ptm_default, sample.order = paste0("norm_counts_", s), heatmapSampleOrder = "",
  venn.slider.selector.strings = c("contrast_1_logFC", "contrast_2_padj"), plot.selection.strings = c("_logFC", "_lg10p"),
  webSiteDir = web, project_id = "TST1", pcaDbTable = "TST1_PCA"); setwd(od)
ref$settings_php <- readLines(file.path(web, "TST1", "settings.php"))
saveRDS(ref, file.path(FX, "reference_outputs.rds")); cat("fixtures written\n"); print(sapply(ref, function(x) class(x)[1]))
