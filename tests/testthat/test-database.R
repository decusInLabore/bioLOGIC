## Database tests run only when a test server is configured:
## BIOLOGIC_TEST_DB_HOST, _PORT, _USER, _PASSWORD and _SCHEMA (a schema the
## user may write to). Tables are named biologic_test_* and dropped afterwards.
db_env <- function() {
    v <- Sys.getenv(paste0("BIOLOGIC_TEST_DB_", c("HOST", "PORT", "USER", "PASSWORD", "SCHEMA")))
    if (any(v == "")) return(NULL)
    list(host = v[1], port = as.integer(v[2]), user = v[3], password = v[4], schema = v[5])
}

test_that("upload and download round trip, duplicated rows stop after 10 attempts", {
    e <- db_env()
    skip_if(is.null(e), "no test database configured")
    con <- DBI::dbConnect(RMySQL::MySQL(), user = e$user, password = e$password, host = e$host, port = e$port, dbname = e$schema)
    withr::defer({ for (t in c("biologic_test_up", "biologic_test_dup")) DBI::dbExecute(con, paste0("DROP TABLE IF EXISTS ", t)); DBI::dbDisconnect(con) })
    df <- fixture("input_table.rds")[1:120, c("ENSMUSG", "mgi_symbol", "contrast_1_logFC_c1", "contrast_1_padj_c1")]
    capture.output(cmd <- upload.datatable.to.database(host = e$host, port = e$port, user = e$user, password = e$password,
        prim.data.db = e$schema, dbTableName = "biologic_test_up", df.data = df, increment = 50, new.table = TRUE))
    expect_identical(cmd[1], "ALTER TABLE `biologic_test_up` ADD UNIQUE(`row_names`)")
    capture.output(back <- import.db.table.from.db(dbtable = "biologic_test_up", dbname = e$schema, user = e$user,
        password = e$password, host = e$host, port = e$port))
    expect_equal(nrow(back), 120)
    expect_identical(back$mgi_symbol[order(back$row_names)], df$mgi_symbol)
    DBI::dbWriteTable(con, "biologic_test_dup", data.frame(a = c(1, 1)), row.names = FALSE, overwrite = TRUE)
    old <- getOption("warn")
    expect_error(capture.output(import.db.table.from.db(dbtable = "biologic_test_dup", dbname = e$schema, user = e$user,
        password = e$password, host = e$host, port = e$port)), "after 10 attempts")
    expect_identical(getOption("warn"), old)
})
