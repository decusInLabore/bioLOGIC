## Equivalence driver for bioLOGIC. Usage: Rscript driver.R <lib> <outdir> <prefix> [quick]
## Records every call: return value (RDS), printed output, warnings, error, time.
## Writes only to schema test_data, tables named <prefix>_*; reads RN19010 tables read-only.
a <- commandArgs(TRUE); LIB <- a[1]; OUT <- normalizePath(a[2], mustWork = FALSE); PFX <- a[3]
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
for (d in c("values", "stdout", "files", "web", "db")) dir.create(file.path(OUT, d), showWarnings = FALSE)
.libPaths(c(LIB, .libPaths()))
suppressMessages({library(bioLOGIC, lib.loc = LIB); library(DBI); library(RMySQL); library(RColorBrewer)})
cat("bioLOGIC from", find.package("bioLOGIC"), "\n")
HOST <- "clvd1-db-u-p-31.thecrick.org"; PORT <- 6008
PW <- trimws(readLines("/nemo/stp/babs/working/boeings/Projects/reference_data/pwd_folder/babs.txt", warn = FALSE)[1])
PROJ <- "/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/694_bulkRNAseq_enteric_neurons_wt_vs_ahr_ko_RN19010"
acc <- read.delim(file.path(PROJ, "workdir/project_access/project_access.txt"), stringsAsFactors = FALSE)
WD <- file.path(OUT, "files"); setwd(WD)
log <- file.path(OUT, "calls.tsv"); cat("id\ttime_s\terror\tn_warn\n", file = log)
rec <- function(id, expr, limit = Inf) {
  set.seed(1234); w <- character(0); err <- ""
  t0 <- proc.time()[["elapsed"]]
  so <- capture.output({
    val <- tryCatch(withCallingHandlers({
      setTimeLimit(elapsed = limit, transient = TRUE); on.exit(setTimeLimit(), add = TRUE)
      expr
    }, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
    error = function(e) { err <<- gsub("[\t\n]", " ", conditionMessage(e)); NULL })
  })
  setTimeLimit(); setwd(WD)
  dt <- round(proc.time()[["elapsed"]] - t0, 2)
  saveRDS(list(value = val, warnings = w, error = err), file.path(OUT, "values", paste0(id, ".rds")))
  writeLines(so, file.path(OUT, "stdout", paste0(id, ".txt")))
  cat(id, "\t", dt, "\t", substr(err, 1, 200), "\t", length(w), "\n", sep = "", file = log, append = TRUE)
  message(sprintf("[%s] %.1fs %s", id, dt, substr(err, 1, 120)))
  invisible(val)
}
admin <- function(db = "test_data", host = HOST, port = PORT) dbConnect(RMySQL::MySQL(), user = "babs", password = PW, host = host, port = port, dbname = db)
dropAll <- function() { con <- admin(); for (t in grep(paste0("^", PFX, "_"), dbListTables(con), value = TRUE)) dbExecute(con, paste0("DROP TABLE `", t, "`")); dbDisconnect(con) }
dumpTables <- function(tag) {
  con <- admin(); on.exit(dbDisconnect(con))
  for (t in sort(grep(paste0("^", PFX, "_"), dbListTables(con), value = TRUE))) {
    ddl <- dbGetQuery(con, paste0("SHOW CREATE TABLE `", t, "`"))[1, 2]
    idx <- dbGetQuery(con, paste0("SHOW INDEX FROM `", t, "`"))[, c("Key_name", "Column_name", "Non_unique")]
    dat <- dbGetQuery(con, paste0("SELECT * FROM `", t, "`", if ("row_names" %in% dbListFields(con, t)) " ORDER BY row_names" else ""))
    saveRDS(list(ddl = sub(" AUTO_INCREMENT=[0-9]+", "", ddl), idx = idx, data = dat), file.path(OUT, "db", paste0(tag, "__", sub(paste0("^", PFX, "_"), "", t), ".rds")))
  }
}
dropAll()

## ---- 1. The report's data-access block, verbatim (read-only project account) ----
username <- acc$username[1]; pass <- acc$pass[1]; host <- HOST; db <- "vpl_data"; port <- PORT
designTB <- "RN19010_designTable"; mainTB <- "RN19010_bulk_rna_seq_table"; countTB <- "RN19010_count_table"; pcaTB <- "RN19010_PCA"
dfDesign <- rec("report_design", import.db.table.from.db(dbname = db, dbtable = designTB, host = host, user = username, password = pass, port = port))
dfMainData <- rec("report_main", import.db.table.from.db(dbname = db, dbtable = mainTB, host = host, user = username, password = pass, port = port))
dfCounts <- rec("report_counts", import.db.table.from.db(dbname = db, dbtable = countTB, host = host, user = username, password = pass, port = port))
dfPCA <- rec("report_pca", import.db.table.from.db(dbname = db, dbtable = pcaTB, host = host, user = username, password = pass, port = port))
rec("report_gene_example", { gene <- "Cyp1a1"; cols <- paste0("norm_counts_", dfDesign$sample_id)
  setNames(as.numeric(dfMainData[dfMainData[["mgi_symbol"]] == gene, cols]), dfDesign$sample_id) })
rec("import_ref_hallmarks", import.db.table.from.db(dbtable = "mysigdb_h_hallmarks", dbname = "reference_categories_db_new", user = "babs", password = PW, host = HOST, port = PORT))
rec("import_bad_table", import.db.table.from.db(dbtable = "no_such_table_xyz", dbname = "test_data", user = "babs", password = PW, host = HOST, port = PORT), limit = 60)
## a table with duplicated rows: SELECT DISTINCT never reaches COUNT(*) -> original loops forever
con <- admin(); dbWriteTable(con, paste0(PFX, "_dup"), data.frame(a = c(1, 1, 2), b = c("x", "x", "y")), row.names = FALSE, overwrite = TRUE); dbDisconnect(con)
rec("import_dup_rows", import.db.table.from.db(dbtable = paste0(PFX, "_dup"), dbname = "test_data", user = "babs", password = PW, host = HOST, port = PORT), limit = 90)
dropAll()

## ---- 2. retrieve.gene.category.from.db (reference schema, read-only) ----
for (g in c("mgi_symbol", "hgnc_symbol")) for (pc in c(TRUE, FALSE))
  rec(paste0("cat_c5mf127_", g, "_", pc), retrieve.gene.category.from.db(cat_id = "mysigdb_c5_MF__127", dbname = "reference_categories_db_new", user = "babs", password = PW, host = HOST, port = PORT, gene.symbol = g, print.cat.name = pc))
rec("cat_hallmark3_short_host", retrieve.gene.category.from.db(cat_id = "mysigdb_h_hallmarks__3", dbname = "reference_categories_db_new", user = "babs", password = PW, host = "clvd1-db-u-p-31", port = 3306))
rec("cat_missing", retrieve.gene.category.from.db(cat_id = "mysigdb_h_hallmarks__99999", dbname = "reference_categories_db_new", user = "babs", password = PW, host = HOST, port = PORT))

## ---- 3. datatable.to.website.ptm and make.hm on the RN19010 main table ----
## the DB table is already website output; rebuild a pre-website input (ids, contrasts, normalised counts)
keep <- grep("^(row_id|ENSMUSG|mgi_symbol|hgnc_symbol|gene_type|gene_description)$|^contrast_[0-9L]_|^norm_counts_", names(dfMainData), value = TRUE)
dfM <- dfMainData[, keep]
cat("ptm input:", nrow(dfM), "x", ncol(dfM), "\n")
ptm <- rec("ptm_main_default", datatable.to.website.ptm(dfM, gene.id.column = "mgi_symbol"))
rec("ptm_main_lg2_counts", datatable.to.website.ptm(dfM, gene.id.column = "ENSMUSG", count.data = TRUE, heatmap.preprocessing = "lg2", n.cluster.genes = 2000, selector4heatmap.cols = "norm_counts"))
rec("ptm_main_none_hmgenes", datatable.to.website.ptm(dfM, gene.id.column = "mgi_symbol", heatmap.preprocessing = "none", heatmap.genes = head(dfM$mgi_symbol[order(-abs(as.numeric(dfM[[grep("contrast_1_logFC", names(dfM))[1]]])))], 300), n.hm.cluster = 6, hm.cut.off = 2))
dfL <- dfM; dfL$logFC_cut_off <- as.integer(abs(as.numeric(dfL[[grep("contrast_3_logFC", names(dfL))[1]]])) > 1)
rec("ptm_main_logfc_cut", datatable.to.website.ptm(dfL, gene.id.column = "mgi_symbol", logFC.cut.off = 1, count.cut.off.filter = 2))
m <- as.matrix(dfCounts[1:400, 3:18]); m <- log2(m + 1); m <- m - rowMeans(m); rownames(m) <- make.unique(dfCounts$mgi_symbol[1:400])
rec("makehm_file", bioLOGIC:::make.hm(m, filename = file.path(WD, "hm_test"), k.number = 5, showRowNames = TRUE, plotSeparationLines = TRUE))
rec("makehm_nofile", bioLOGIC:::make.hm(m, filename = "", k.number = 4, Colv = FALSE, showColNames = FALSE, hclust.method = "average", dist.method = "manhattan"))

## ---- 4. createAndFormatExcelOutputFiles / createSettingsFile on a bioLOGIC-like S4 object ----
setClass("bioLOGIC", representation(parameterList = "list", databaseTable = "data.frame", dfDesign = "data.frame", dbDetailList = "list"))
dsg <- dfDesign; names(dsg) <- sub("^sample_id$", "sample.id", names(dsg))
obj <- new("bioLOGIC", databaseTable = ptm, dfDesign = dsg,
  parameterList = list(geneIDcolumn = "mgi_symbol", primaryAlignmentGeneID = "ENSMUSG", outputDir = paste0(WD, "/"), project_id = "RN19010opt",
    labname = "Pachnis", cat.ref.db.table = "RN19010_cat_reference_db_table", rnaseqdbTableName = mainTB, displayPTMcolumn = "mgi_symbol",
    heamap.headline.text = "Heatmap", count.table.headline = "Counts", count.table.sidelabel = "norm counts"),
  dbDetailList = list(primDataDB = "vpl_data"))
rec("excel_default", createAndFormatExcelOutputFiles(obj))
obj2 <- obj; obj2@parameterList$project_id <- "RN19010opt2"
rec("excel_custom", createAndFormatExcelOutputFiles(obj2, metaCoreCountFilter = 3, customOutputCols = c("mgi_symbol", "ENSMUSG", grep("logFC|padj", names(ptm), value = TRUE)), addedOutputCols = c("cluster_order", "nonexistent_col")))
Obio <- obj; database.table <- ptm; sample.colors <- rainbow(16)
so <- paste0("norm_counts_", dfDesign$sample_id)
rec("settings_basic", createSettingsFile(obj, df.data = ptm, sample.order = so, heatmapSampleOrder = "", count.sample.colors = "", sample.names = "",
  venn.slider.selector.strings = c("contrast_1_logFC", "contrast_1_padj"), plot.selection.strings = c("_logFC", "_lg10p"),
  webSiteDir = file.path(OUT, "web"), project_id = "RN19010opt", pcaDbTable = "RN19010_PCA"))
rec("settings_defaults_xy", createSettingsFile(obj, df.data = ptm, sample.order = "", heatmapSampleOrder = c("lg2_avg_a", "lg2_avg_b"),
  venn.slider.selector.strings = "contrast_2_logFC", plot.selection.strings = "_PCA_", defaultXcolName = "x", defaultYcolName = "y",
  webSiteDir = paste0(file.path(OUT, "web"), "/"), project_id = "RN19010opt_b"))
rec("settings_timecourse_err", createSettingsFile(obj, df.data = ptm, sample.order = so, timepointName = "timepoint",
  venn.slider.selector.strings = "contrast_1_logFC", webSiteDir = file.path(OUT, "web"), project_id = "RN19010opt_c"))
setwd(WD)
rm(sample.colors)
rec("settings_no_samplecolors", createSettingsFile(obj, df.data = ptm, sample.order = so, count.sample.colors = rep("#112233", 16),
  venn.slider.selector.strings = "contrast_1_logFC", plot.selection.strings = "_logFC", webSiteDir = file.path(OUT, "web"), project_id = "RN19010opt_d"))
setwd(WD)
detach("package:RColorBrewer")
rec("makehm_no_rcolorbrewer", bioLOGIC:::make.hm(m, filename = file.path(WD, "hm_test2"), k.number = 3))
suppressMessages(library(RColorBrewer))

## ---- 5. Uploads into test_data ----
## 5a: the real server name. 5b: via a local TCP forwarder (127.0.0.1:3306 and :6008 -> server:6008),
## so code paths that connect without a port can be exercised to completion.
colList <- list(
  "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
  "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSMUSG", "mgi_symbol", "hgnc_symbol", "gene_type", "chromosome_name", "strand"),
  "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
  "INT(8) NULL DEFAULT NULL" = c("row_id", "start_position", "end_position", "count_cut_off", "raw_counts"),
  "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "logFC", "lg2BaseMean", "stat", "lg10p", "CoVar", "lg2_avg"),
  "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj"))
up <- dfM[1:12345, ]
for (mode in c("real", "fwd")) {
  h <- if (mode == "real") HOST else "127.0.0.1"
  if (mode == "fwd" && !isTRUE(as.logical(Sys.getenv("FWD_OK", "FALSE")))) { message("no forwarder; skipping fwd uploads"); next }
  rec(paste0("upload_", mode, "_new"), upload.datatable.to.database(host = h, port = PORT, user = "babs", password = PW, prim.data.db = "test_data",
    dbTableName = paste0(PFX, "_", mode, "_main"), df.data = up, db.col.parameter.list = colList, increment = 5000, new.table = TRUE, cols2Index = "mgi_symbol"), limit = 900)
  rec(paste0("upload_", mode, "_append"), upload.datatable.to.database(host = h, port = PORT, user = "babs", password = PW, prim.data.db = "test_data",
    dbTableName = paste0(PFX, "_", mode, "_main"), df.data = dfM[12346:13000, ], db.col.parameter.list = colList,
    increment = 300, new.table = FALSE, first.row.name.index = 12346), limit = 900)
  rec(paste0("upload_", mode, "_exact_increment"), upload.datatable.to.database(host = h, port = PORT, user = "babs", password = PW, prim.data.db = "test_data",
    dbTableName = paste0(PFX, "_", mode, "_exact"), df.data = dfCounts[1:2000, setdiff(names(dfCounts), "row_names")],
    db.col.parameter.list = list("VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSMUSG", "mgi_symbol"), "BIGINT(8) NULL DEFAULT NULL" = "row_names", "INT(8) NULL DEFAULT NULL" = c("Neuron", "nonNeuron")),
    increment = 1000, new.table = TRUE), limit = 900)
  rec(paste0("upload_", mode, "_connection_count"), upload.datatable.to.database(host = h, port = PORT, user = "babs", password = PW, prim.data.db = "test_data",
    dbTableName = paste0(PFX, "_", mode, "_cc"), df.data = dfDesign[, setdiff(names(dfDesign), "row_names")],
    db.col.parameter.list = list("VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("sample", "dataseries", "f_", "LRT", "comp_", "color"), "BIGINT(8) NULL DEFAULT NULL" = "row_names"),
    new.table = TRUE, startOnlyWithConnectionCount1 = TRUE), limit = 300)
  pca <- dfPCA[, setdiff(names(dfPCA), c("row_names", "sample_group_colors"))]
  assign("db.pwd", PW, envir = globalenv())
  rec(paste0("pca_", mode, "_colors"), upload.pca.table.to.db(pca, host = h, port = PORT, prim.data.db = "test_data", password = PW, db.user = "babs", PCAdbTableName = paste0(PFX, "_", mode, "_pca")), limit = 300)
  names(pca) <- sub("^PC", "pca", names(pca))
  rec(paste0("pca_", mode, "_pcanames"), upload.pca.table.to.db(cbind(pca, sample.group_colors = "red"), host = h, port = PORT, prim.data.db = "test_data", password = PW, db.user = "babs", PCAdbTableName = paste0(PFX, "_", mode, "_pca2")), limit = 300)
  rm("db.pwd", envir = globalenv())
  rec(paste0("pca_", mode, "_no_dbpwd"), upload.pca.table.to.db(dfPCA[, 1:6], host = h, port = PORT, prim.data.db = "test_data", password = PW, db.user = "babs", PCAdbTableName = paste0(PFX, "_", mode, "_pca3")), limit = 300)
}
rec("upload_first_class_unmatched", upload.datatable.to.database(host = if (Sys.getenv("FWD_OK") == "TRUE") "127.0.0.1" else HOST, port = PORT, user = "babs", password = PW, prim.data.db = "test_data",
  dbTableName = paste0(PFX, "_unmatched"), df.data = dfCounts[1:50, c("ENSMUSG", "mgi_symbol")],
  db.col.parameter.list = list("DECIMAL(6,3) NULL DEFAULT NULL" = "nomatch_col", "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSMUSG", "mgi_symbol"), "BIGINT(8) NULL DEFAULT NULL" = "row_names"),
  new.table = TRUE), limit = 300)
rec("upload_undefined_cols", upload.datatable.to.database(host = HOST, port = PORT, user = "babs", password = PW, prim.data.db = "test_data", dbTableName = paste0(PFX, "_undef"), df.data = dfMainData[1:10, ], new.table = TRUE))
invisible(capture.output(bioLOGIC:::killDbConnections()))
kc <- list(admin(), admin())
rec("kill_connections", bioLOGIC:::killDbConnections())
dumpTables("db"); dropAll()
cat("DONE\n")
