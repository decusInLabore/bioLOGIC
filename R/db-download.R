#' Download a complete table from a MySQL database
#'
#' @description
#' Downloads all distinct rows of one database table into a data.frame. This is
#' the function used in the data-access chapter of the bioLOGIC analysis
#' reports: with the read-only account issued for a project, readers fetch the
#' project's design, main results, count and PCA tables into their own R
#' session.
#'
#' @param dbtable Character. Name of the table to download. Default
#'   `"interpro_categori"`.
#' @param dbname Character. Database (schema) that holds the table. Default
#'   `"reference_categories_db_new"`.
#' @param user Character. Database user name. Default `"boeings"`.
#' @param password Character. Password of `user`. Default `""`.
#' @param host Character. Database server. Default `"www.biologic-db.org"`.
#' @param port Numeric. Server port. Default `3306`. Unlike the upload
#'   functions, this function does not remap port 3306 to 6008 for the Crick
#'   server, so pass the port issued with the project access values.
#'
#' @return A data.frame with one row per distinct table row and one column per
#'   table column, as returned by [DBI::dbGetQuery()] for
#'   `SELECT DISTINCT * FROM <dbtable>` (column types follow the RMySQL
#'   conversion; row order is the order the server returns).
#'
#' @details
#' * The number of expected rows is read first with `SELECT COUNT(*)`.
#' * The table is then downloaded with `SELECT DISTINCT *` on a new connection.
#'   If the number of downloaded rows differs from the count, a message is
#'   printed and the download is repeated, up to 10 attempts.
#' * On success the message `"<n> of <n> rows downloaded."` is printed.
#' * Warnings (for example RMySQL field-type conversion warnings) are
#'   suppressed during the call with `options(warn = -1)`; the previous setting
#'   is restored when the function returns or stops.
#' * The table name is pasted into the SQL statement unquoted; it must be a
#'   plain table name.
#'
#' @section Errors:
#' * Connection or SQL errors (wrong credentials, unknown table) stop the call
#'   with the error from the database driver.
#' * A table that contains duplicated rows can never match its `COUNT(*)` with
#'   `SELECT DISTINCT`. Before December 2026 the function kept downloading such
#'   a table forever; it now stops after 10 attempts with an error that names
#'   the table and both row counts.
#'
#' @examples
#' \dontrun{
#' ## The access variables issued for a project (see its analysis report)
#' username <- "<user>"
#' pass     <- "<password>"
#' host     <- "<host>"
#' db       <- "<database>"
#' port     <- 6008
#'
#' dfDesign <- import.db.table.from.db(
#'     dbname = db, dbtable = "RN19010_designTable",
#'     host = host, user = username, password = pass, port = port
#' )
#' dfMainData <- import.db.table.from.db(
#'     dbname = db, dbtable = "RN19010_bulk_rna_seq_table",
#'     host = host, user = username, password = pass, port = port
#' )
#' }
#' @seealso [retrieve.gene.category.from.db()] for single gene categories,
#'   [upload.datatable.to.database()] for the reverse direction.
#' @family database functions
#' @export
import.db.table.from.db <- function(
  dbtable = "interpro_categori",
  dbname = "reference_categories_db_new",
  user = "boeings",
  password = "",
  host = "www.biologic-db.org",
  port = 3306
) {
    ## Silence warnings (e.g. RMySQL field-type conversion) during the download.
    ## on.exit() also restores the option when the function stops with an error.
    oldw <- getOption("warn")
    options(warn = -1)
    on.exit(options(warn = oldw), add = TRUE)


    ## End helper function ##


    # library(RMySQL)
    ## Create connection
    dbDB <- DBI::dbConnect(
        RMySQL::MySQL(),
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = dbname
    )
    ## Get number of expected rows from query ##
    nrows.to.download <- DBI::dbGetQuery(dbDB, paste0("SELECT COUNT(*) FROM ", dbtable))


    DBI::dbDisconnect(dbDB)
    download <- TRUE
    i <- 1
    while (download) {
        dbDB <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
        out <- tryCatch(
            {
                df.data <- DBI::dbGetQuery(dbDB, paste0("SELECT DISTINCT * FROM ", dbtable))
            },
            error = function() {
                message("Database error")
                # Choose a return value in case of error
            }
        )

        DBI::dbDisconnect(dbDB)
        if (nrow(df.data) == nrows.to.download) {
            download <- FALSE
            print(paste0(nrow(df.data), " of ", nrows.to.download, " rows downloaded."))
        } else {
            print(paste0("Expected: ", nrows.to.download, ". Downloaded: ", nrow(df.data), ". "))
            print(paste0("Download failed for the ", i, " time. Try again..."))
            i <- i + 1
            ## SELECT DISTINCT can never reach COUNT(*) on a table with duplicated
            ## rows: stop after 10 attempts instead of downloading forever.
            if (i > 10) {
                stop(
                    "Download of ", dbtable, " incomplete after 10 attempts (", nrow(df.data),
                    " distinct rows, ", nrows.to.download, " expected); the table may contain duplicate rows.",
                    call. = FALSE
                )
            }
        }
    }
    options(warn = oldw)
    return(df.data)
}

#' Retrieve the genes of one gene category from the reference database
#'
#' @description
#' Looks up one gene category (for example a GO term or MSigDB gene set) in a
#' category table of the reference database and returns its gene symbols.
#'
#' @param cat_id Character. Category ID of the form `<table>__<number>`; the
#'   part before the double underscore is used as the table name. Default
#'   `"mysigdb_c5_MF__127"`.
#' @param dbname Character. Database that holds the category tables. Default
#'   `"reference_categories_db_new"`.
#' @param user Character. Database user name. Default `"boeings"`.
#' @param password Character. Password of `user`. Default `""`.
#' @param host Character. Database server. Default `"www.biologic-db.org"`.
#' @param port Numeric. Server port. Default `3306`. For
#'   `host = "clvd1-db-u-p-31"` a port of 3306 is replaced by 6008.
#' @param gene.symbol Character. Column of the category table that holds the
#'   gene symbols, e.g. `"mgi_symbol"` (mouse) or `"hgnc_symbol"` (human).
#'   Default `"mgi_symbol"`.
#' @param print.cat.name Logical. Print the category name and ID. Default
#'   `TRUE`.
#'
#' @return A character vector of unique gene symbols. Entries stored as
#'   `;`-separated lists are split; `NA` and empty strings are removed. A
#'   category ID that does not exist gives `character(0)`.
#'
#' @details
#' Two queries are run, each on its own connection:
#' `SELECT cat_id, cat_name ...` (only printed) and
#' `SELECT <gene.symbol> ... WHERE cat_id = '<cat_id>'`. The values are pasted
#' into the SQL statements unescaped.
#'
#' @section Side effects:
#'   Attaches RMySQL (and with it DBI) to the search path with
#'   `library(RMySQL)`. Prints `"Retrieved category: ..."` and
#'   `"Retrieved category ID: ..."` when `print.cat.name = TRUE`.
#'
#' @examples
#' \dontrun{
#' genes <- retrieve.gene.category.from.db(
#'     cat_id = "mysigdb_h_hallmarks__3",
#'     user = username, password = pass,
#'     host = host, port = port,
#'     gene.symbol = "hgnc_symbol"
#' )
#' }
#' @seealso [import.db.table.from.db()]
#' @family database functions
#' @export
retrieve.gene.category.from.db <- function(
  cat_id = "mysigdb_c5_MF__127",
  dbname = "reference_categories_db_new",
  user = "boeings",
  password = "",
  host = "www.biologic-db.org",
  port = 3306,
  gene.symbol = "mgi_symbol",
  print.cat.name = TRUE
) {
    library(RMySQL)

    if (host == "clvd1-db-u-p-31" && port == 3306) {
        port <- 6008
    }

    table <- unlist(
        strsplit(
            cat_id, "__"
        )
    )[1]

    ## Query category name ##
    drv <- RMySQL::MySQL()

    sql.query <- paste0(
        "SELECT cat_id, cat_name from ",
        table,
        " WHERE cat_id = '",
        cat_id, "'"
    )

    dbDB <- dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = dbname
    )

    cat.vec <- dbGetQuery(
        dbDB,
        sql.query
    )

    DBI::dbDisconnect(dbDB)

    if (print.cat.name) {
        print(
            paste(
                "Retrieved category: ",
                paste0(
                    cat.vec$cat_name,
                    collapse = ", "
                )
            )
        )

        print(
            paste(
                "Retrieved category ID: ",
                paste0(
                    cat.vec$cat_id,
                    collapse = ", "
                )
            )
        )
    }


    ## Query genes ##
    sql.query <- paste0(
        "SELECT ",
        gene.symbol,
        " from ",
        table,
        " WHERE cat_id = '",
        cat_id, "'"
    )

    dbDB <- dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = dbname
    )

    cat.vec <- dbGetQuery(
        dbDB,
        sql.query
    )[, gene.symbol]

    DBI::dbDisconnect(dbDB)

    cat.vec <- unlist(
        strsplit(
            cat.vec,
            ";"
        )
    )
    cat.vec <- cat.vec[!is.na(cat.vec)]
    cat.vec <- cat.vec[cat.vec != ""]
    cat.vec <- as.vector(unique(cat.vec))
    return(cat.vec)
}

## End of function                                                           ##
###############################################################################
