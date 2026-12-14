## Compare two harness runs: calls (value, warnings, error, printed output), files, DB tables.
a <- commandArgs(TRUE); A <- a[1]; B <- a[2]; OUTF <- a[3]
normso <- function(x) gsub("<MySQLConnection:[0-9,]+>", "<MySQLConnection>", x)
ca <- read.delim(file.path(A, "calls.tsv"), stringsAsFactors = FALSE, quote = "")
cb <- read.delim(file.path(B, "calls.tsv"), stringsAsFactors = FALSE, quote = "")
ids <- union(ca$id, cb$id); res <- list()
for (id in ids) {
  fa <- file.path(A, "values", paste0(id, ".rds")); fb <- file.path(B, "values", paste0(id, ".rds"))
  if (!file.exists(fa) || !file.exists(fb)) { res[[id]] <- data.frame(kind = "call", id = id, status = if (file.exists(fa)) "only_A" else "only_B", detail = ""); next }
  va <- readRDS(fa); vb <- readRDS(fb)
  sa <- normso(readLines(file.path(A, "stdout", paste0(id, ".txt")))); sb <- normso(readLines(file.path(B, "stdout", paste0(id, ".txt"))))
  d <- c(value = identical(va$value, vb$value), warnings = identical(va$warnings, vb$warnings), error = identical(va$error, vb$error), stdout = identical(sa, sb))
  res[[id]] <- data.frame(kind = "call", id = id, status = if (all(d)) "identical" else "DIFF",
    detail = if (all(d)) "" else paste0("differs: ", paste(names(d)[!d], collapse = ","), " | A.err=", substr(va$error, 1, 60), " | B.err=", substr(vb$error, 1, 60)))
}
pdfnorm <- function(f) { x <- readBin(f, "raw", file.size(f)); s <- rawToChar(x[x != as.raw(0)]); gsub("/(CreationDate|ModDate) \\([^)]*\\)", "", s, useBytes = TRUE) }
xlsxread <- function(f) { sh <- openxlsx::getSheetNames(f); setNames(lapply(sh, function(s) openxlsx::read.xlsx(f, sheet = s, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)), sh) }
fl <- function(R) sort(c(list.files(file.path(R, "files"), recursive = TRUE, full.names = FALSE), file.path("..", "web", list.files(file.path(R, "web"), recursive = TRUE))))
for (f in union(fl(A), fl(B))) {
  pa <- file.path(A, "files", f); pb <- file.path(B, "files", f)
  if (!file.exists(pa) || !file.exists(pb)) { res[[f]] <- data.frame(kind = "file", id = f, status = if (file.exists(pa)) "only_A" else "only_B", detail = ""); next }
  same_bytes <- identical(unname(tools::md5sum(pa)), unname(tools::md5sum(pb)))
  st <- if (same_bytes) "identical" else if (grepl("\\.pdf$", f) && identical(pdfnorm(pa), pdfnorm(pb))) "identical_content(pdf timestamps)" else
    if (grepl("\\.xlsx$", f) && identical(xlsxread(pa), xlsxread(pb))) "identical_content(xlsx)" else "DIFF"
  res[[f]] <- data.frame(kind = "file", id = f, status = st, detail = "")
}
da <- list.files(file.path(A, "db")); db <- list.files(file.path(B, "db"))
for (t in union(da, db)) {
  if (!(t %in% da) || !(t %in% db)) { res[[t]] <- data.frame(kind = "db", id = t, status = if (t %in% da) "only_A" else "only_B", detail = ""); next }
  x <- readRDS(file.path(A, "db", t)); y <- readRDS(file.path(B, "db", t))
  d <- c(ddl = identical(x$ddl, y$ddl), index = identical(x$idx, y$idx), data = identical(x$data, y$data))
  res[[t]] <- data.frame(kind = "db", id = t, status = if (all(d)) "identical" else "DIFF", detail = paste(names(d)[!d], collapse = ","))
}
df <- do.call(rbind, res); rownames(df) <- NULL
tm <- merge(ca[, c("id", "time_s")], cb[, c("id", "time_s")], by = "id", all = TRUE, suffixes = c("_A", "_B"))
df <- merge(df, tm, by = "id", all.x = TRUE, sort = FALSE)
write.table(df, OUTF, sep = "\t", row.names = FALSE, quote = FALSE)
print(table(df$kind, df$status)); print(df[!grepl("^identical", df$status), c("kind", "id", "status", "detail")], row.names = FALSE)
