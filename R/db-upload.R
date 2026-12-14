#' Close all open MySQL connections of the current R session
#'
#' @description
#' Internal helper of [upload.datatable.to.database()], called before every
#' chunk upload so that stale connections do not exhaust the server's
#' connection limit.
#'
#' @return Invisible `NULL` (the value of the final `for` loop).
#' @details Connections are listed with `DBI::dbListConnections(RMySQL::MySQL())`
#'   and closed one by one with [DBI::dbDisconnect()]. Only RMySQL connections
#'   are affected.
#' @section Side effects:
#'   Prints the list of open connections. Closes *all* RMySQL connections of the
#'   session, including connections opened by other code.
#' @keywords internal
#' @noRd
killDbConnections <- function() {
    # library(RMySQL)
    all_cons <- DBI::dbListConnections(RMySQL::MySQL())
    print(all_cons)
    for (con in all_cons) {
        res <- DBI::dbDisconnect(con)
    }
    # print(paste(length(all_cons), " connections killed."))
}

#' Upload a PCA coordinate table to the bioLOGIC database
#'
#' @description
#' Writes a table of sample PCA coordinates to a database table that the
#' bioLOGIC website reads for its PCA plot. Group colour columns are added when
#' missing, PCA columns are renamed to `PC<n>`, and the column types are set.
#'
#' @param df.pca data.frame with one row per sample. Expected columns:
#'   `sample_id`, one or more `sample_group*` columns and the coordinates
#'   `PC1`, `PC2`, ... (or `pca1`, `pca2`, ..., which are renamed to `PC<n>`).
#' @param host Character. Database server. Default `"www.biologic-db.org"`.
#' @param port Numeric. Server port. Default `3306`. For
#'   `host = "clvd1-db-u-p-31"` a port of 3306 is replaced by 6008.
#' @param prim.data.db Character. Target database; created if it does not
#'   exist. Default `"vtl_data"`.
#' @param password Character. Password of `db.user`. Default `""`. See the
#'   section *Password lookup*.
#' @param db.user Character. Database user name. Default `"boeings"`.
#' @param PCAdbTableName Character. Name of the table to (re)create. Default
#'   `"P79_VTL_ES_PCA"`.
#'
#' @return `NULL`, invisibly. Called for its side effects on the database.
#'
#' @details
#' * If no column matches the regular expression `"sample.group_colors"`
#'   (the dot matches any character, so `sample_group_colors` counts as well),
#'   one colour column `<group column>_colors` is added for every column
#'   matching `"sample_group"`, with colours from [scales::hue_pal()]. The
#'   colours are joined with [merge()], which re-orders the rows by group.
#' * Column names starting with `pca` are renamed to start with `PC`.
#'   (A column prefix `PCA` is detected but not renamed.)
#' * A column `row_names` (`1:nrow`) is added and the table is written with
#'   [DBI::dbWriteTable()] after `DROP TABLE IF EXISTS`.
#' * `row_names` becomes the unique primary key; `sample_id` and all columns
#'   matching `"sample.group"` become `VARCHAR(100)` (latin1); all columns
#'   starting with `PC` become `DECIMAL(6,3)`.
#'
#' @section Password lookup:
#'   The connection that writes the table has always used a variable named
#'   `db.pwd` found from the calling environment chain (usually the global
#'   environment, where the house analysis templates define it); the other
#'   connections use `password`. This is kept. Since December 2026 the
#'   `password` argument is used for that connection when no `db.pwd` exists;
#'   before, the call stopped with `object 'db.pwd' not found`.
#'
#' @section Side effects:
#'   Creates `prim.data.db` if needed and replaces `PCAdbTableName`. The
#'   database connections are not closed by the function.
#'
#' @examples
#' \dontrun{
#' upload.pca.table.to.db(
#'     df.pca = dfPCA,
#'     host = "clvd1-db-u-p-31", port = 6008,
#'     prim.data.db = "vpl_data",
#'     password = db.pwd, db.user = "babs",
#'     PCAdbTableName = "RN19010_PCA"
#' )
#' }
#' @seealso [upload.datatable.to.database()]
#' @family database functions
#' @export
upload.pca.table.to.db <- function(
  df.pca,
  host = "www.biologic-db.org",
  port = 3306,
  prim.data.db = "vtl_data",
  password = "",
  db.user = "boeings",
  PCAdbTableName = "P79_VTL_ES_PCA"
) {
    ## Add little logic to compensate for missing port specification ##
    if (host == "clvd1-db-u-p-31" && port == 3306) {
        port <- 6008
    }

    # Create color pallets
    if (length(grep("sample.group_colors", names(df.pca))) == 0) {
        sample.group.vec <- names(df.pca)[grep("sample_group", names(df.pca))]
        sample.group.color.vec <- gsub("sample_group", "sample_group_colors", sample.group.vec)
        for (i in 1:length(sample.group.vec)) {
            group.size <- length(unique(df.pca[, sample.group.vec[i]]))
            # library(RColorBrewer)
            # selcol <- colorRampPalette(brewer.pal(9,"YlOrBr"))
            # library(scales)
            group.cols <- scales::hue_pal()(group.size)
            assign(sample.group.color.vec[i], group.cols)
            assign(sample.group.vec[i], unique(df.pca[, sample.group.vec[i]]))
            df.col.pca <- data.frame(get(sample.group.vec[i]), get(sample.group.color.vec[i]))
            names(df.col.pca) <- c(sample.group.vec[i], sample.group.color.vec[i])
            df.pca <- merge(
                df.pca,
                df.col.pca,
                by.x = sample.group.vec[i],
                by.y = sample.group.vec[i],
                all = TRUE
            )
        }
    }
    # Adjust pca column names if neceessary
    if (length(grep("^pca", names(df.pca))) > 0) {
        names(df.pca) <- gsub("^pca", "PC", names(df.pca))
    }

    if (length(grep("^PCA", names(df.pca))) > 0) {
        gsub("^PCA", "PC", names(df.pca))
    }

    # library(RMySQL)
    # df.pca should contain three columns: sample_name, sample.group, sample.group_color, pca1, pca2, ..., pcaN
    df.pca[["row_names"]] <- 1:nrow(df.pca)

    dbDB <- DBI::dbConnect(drv = RMySQL::MySQL(), user = db.user, password = password, host = host, port = port)
    DBI::dbGetQuery(dbDB, paste("CREATE DATABASE IF NOT EXISTS ", prim.data.db, sep = ""))
    ## This connection has always used a variable db.pwd found in the calling
    ## environment chain (usually the global environment). It is kept; when no
    ## db.pwd exists, the password argument is used instead of stopping with
    ## "object 'db.pwd' not found".
    dbDB <- DBI::dbConnect(drv = RMySQL::MySQL(), user = db.user, password = get0("db.pwd", ifnotfound = password), dbname = prim.data.db, host = host, port = port)
    DBI::dbGetQuery(dbDB, paste("DROP TABLE IF EXISTS ", PCAdbTableName, sep = ""))
    DBI::dbWriteTable(dbDB, PCAdbTableName, df.pca, row.names = FALSE)

    dbDB <- DBI::dbConnect(drv = RMySQL::MySQL(), user = db.user, password = password, host = host, port = port, dbname = prim.data.db)
    DBI::dbGetQuery(dbDB, paste("ALTER TABLE `", PCAdbTableName, "` ADD UNIQUE(`row_names`)", sep = ""))
    DBI::dbGetQuery(dbDB, paste("ALTER TABLE `", PCAdbTableName, "` ADD PRIMARY KEY(`row_names`)", sep = ""))
    DBI::dbGetQuery(dbDB, paste0(
        "ALTER TABLE `",
        PCAdbTableName,
        "` CHANGE `sample_id` `sample_id` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci"
    ))

    # Assign sample group and sample group color columns
    var.char.50.cols <- names(df.pca)[grep("sample.group", names(df.pca))]
    if (length(var.char.50.cols) > 0) {
        for (i in 1:length(var.char.50.cols)) {
            DBI::dbGetQuery(dbDB, paste0(
                "ALTER TABLE `",
                PCAdbTableName,
                "` CHANGE `",
                var.char.50.cols[i],
                "` `",
                var.char.50.cols[i],
                "` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci"
            ))
        }
    }

    dec.6.3.cols <- names(df.pca)[grep("^PC", names(df.pca))]
    for (i in 1:length(dec.6.3.cols)) {
        DBI::dbGetQuery(dbDB, paste0("ALTER TABLE ", PCAdbTableName, "
                                CHANGE `", dec.6.3.cols[i], "` `", dec.6.3.cols[i], "` DECIMAL(6,3) NULL DEFAULT NULL"))
    }
}

#' Upload a data.frame to a MySQL table in chunks and set column types
#'
#' @description
#' Uploads a results table (for example the main bioLOGIC website table) to a
#' MySQL database in chunks of `increment` rows, then (for a new table) sets
#' the primary key, the MySQL column types given by `db.col.parameter.list`
#' and optional indices.
#'
#' @param host Character. Database server. Default `"www.biologic-db.org"`.
#' @param port Numeric. Server port. Default `3306`. For
#'   `host = "clvd1-db-u-p-31"` a port of 3306 is replaced by 6008.
#' @param user Character. Database user name. Default `"db.user"`.
#' @param password Character. Password of `user`. Default `"db.pwd"` (a
#'   placeholder string, not a variable).
#' @param prim.data.db Character. Target database; created if it does not
#'   exist. Default `"project.database"`.
#' @param dbTableName Character. Target table. Default `"rnaseqdbTableName"`.
#' @param df.data data.frame to upload. Default `"df.data.to.upload"` (a
#'   placeholder; a data.frame must be supplied).
#' @param db.col.parameter.list Named list. Each name is a MySQL column
#'   definition (e.g. `"DECIMAL(6,3) NULL DEFAULT NULL"`); each element is a
#'   character vector of regular expressions. Every column of `df.data`
#'   (including the added `row_names`) must match at least one pattern. The
#'   default covers the usual bioLOGIC columns (gene identifiers, `logFC`,
#'   `padj`, `norm_counts`, `raw_counts`, ...).
#' @param increment Integer. Number of rows uploaded per chunk. Default 5000.
#' @param new.table Logical. If `TRUE`, an existing table of the same name is
#'   dropped first and, after the upload, the primary key and column types
#'   are set. If `FALSE` (default), rows are appended to an existing table and
#'   no types are changed.
#' @param first.row.name.index Integer. First value of the `row_names` column
#'   that is added to `df.data` (`first.row.name.index:(first.row.name.index +
#'   nrow(df.data) - 1)`). Use it to continue numbering when appending.
#'   Default 1.
#' @param startOnlyWithConnectionCount1 Logical. If `TRUE`, wait (checking
#'   every 30 s) until at most 2 connections of the MySQL user `boeingS` are
#'   open before starting. Default `FALSE`.
#' @param cols2Index Character vector of column names to index with
#'   `CREATE INDEX idx_<column>`. Default `NULL` (no index).
#'
#' @return A character vector of SQL statements. For `new.table = TRUE`: the
#'   `ADD UNIQUE(row_names)` statement followed by one `ALTER TABLE ... CHANGE`
#'   statement per element of `db.col.parameter.list` (an element that matches
#'   no column repeats the previous statement, or gives `""` if it is the
#'   first). For `new.table = FALSE`: `""`.
#'
#' @details
#' * Column names longer than 64 characters are clipped to 64 (MySQL limit)
#'   and a message is printed.
#' * If any column is not covered by `db.col.parameter.list`, the uncovered
#'   columns are printed and the function stops before any table is changed.
#' * Each chunk is uploaded with [DBI::dbWriteTable()]
#'   (`append = TRUE, row.names = FALSE`) on a fresh connection, after
#'   the internal `killDbConnections()` has closed all open RMySQL connections. A failed
#'   chunk is retried with a growing pause (1, 2, 4, ... up to 30 s); after 10
#'   failed attempts the function stops. (Before December 2026 a failing chunk
#'   was retried forever.)
#' * After each chunk `"<i * increment> rows uploaded to database..."` is
#'   printed.
#' * Errors in the `ALTER TABLE` statements are ignored; an error while
#'   creating an index stops the function.
#'
#' @section Changes in December 2026 (crash fixes only):
#' * The connections for the upload itself and the `DROP TABLE` now use
#'   `port`. Before, they went to the client's default port (3306), so the
#'   function stopped with a connection error on servers that listen on
#'   another port (the Crick server uses 6008).
#' * `startOnlyWithConnectionCount1 = TRUE` stopped with an "unused argument"
#'   error before; the connection count is now read (no open connection of
#'   the user counts as 0).
#' * A first `db.col.parameter.list` element that matched no column stopped
#'   the function after the upload; it now continues.
#' * Calls that completed before give the same database table and the same
#'   return value.
#'
#' @section Side effects:
#'   Creates `prim.data.db` if needed; drops (`new.table = TRUE`) and writes
#'   `dbTableName`. Closes all RMySQL connections of the R session before each
#'   chunk. Prints progress messages.
#'
#' @examples
#' \dontrun{
#' upload.datatable.to.database(
#'     host = "clvd1-db-u-p-31", port = 6008,
#'     user = "babs", password = db.pwd,
#'     prim.data.db = "vpl_data",
#'     dbTableName = "RN19010_bulk_rna_seq_table",
#'     df.data = dfWebsiteTable,
#'     increment = 5000,
#'     new.table = TRUE,
#'     cols2Index = "mgi_symbol"
#' )
#' }
#' @seealso [upload.pca.table.to.db()], [import.db.table.from.db()]
#' @family database functions
#' @export
upload.datatable.to.database <- function(
  host = "www.biologic-db.org",
  port = 3306,
  user = "db.user",
  password = "db.pwd",
  prim.data.db = "project.database",
  dbTableName = "rnaseqdbTableName",
  df.data = "df.data.to.upload",
  db.col.parameter.list = list(
      "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
      "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSG", "ENSMUSG", "hgnc_symbol", "mgi_symbol", "uniprot", "entrezgene", "display_ptm", "^sequence_window", "p_site_env", "for_GSEA_gene_chip", "associated_gene_name", "gene_type"),
      "VARCHAR(1) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ppos", "amino_acid", "charge", "known_site"),
      "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
      "INT(8) NULL DEFAULT NULL" = c("row_id", "cluster_order", "cluster_id", "count_cut_off", "^position$", "raw_counts"),
      "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "NES", "logFC", "lg2_avg", "intensity", "^int", "iBAQ", "^localization_prob$"),
      "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue", "^pep$")
  ),
  increment = 5000,
  new.table = FALSE,
  first.row.name.index = 1,
  startOnlyWithConnectionCount1 = FALSE,
  cols2Index = NULL
) {
    if (host == "clvd1-db-u-p-31" && port == 3306) {
        port <- 6008
    }

    if (sum(nchar(names(df.data)) > 64) > 0) {
        print("Table names clipped to 64 characters.")
        names(df.data) <- substr(names(df.data), 1, 64)
    }


    if (startOnlyWithConnectionCount1) {
        ## helper function ##
        ## (The helper is called with port = port; before 2026-12 it had no port
        ## argument, so startOnlyWithConnectionCount1 = TRUE always stopped with
        ## an "unused argument" error.)
        getConnectonCount <- function(user = "user",
                                      password = "password",
                                      dbname = "prim.data.db",
                                      host = "host",
                                      port = 3306) {
            dbDB <- DBI::dbConnect(
                drv = RMySQL::MySQL(),
                user = user,
                password = password,
                # dbname = prim.data.db,
                host = host,
                port = port
            )

            connectionCount <- as.numeric(
                DBI::dbGetQuery(
                    dbDB,
                    "SELECT COUNT(1) ConnectionCount, user FROM information_schema.processlist WHERE user <> 'system user' AND user = 'boeingS' GROUP BY user;"
                )$ConnectionCount
            )

            DBI::dbDisconnect(dbDB)

            ## No open connection of that user gives an empty result: count 0
            ## (the while condition below stopped with "argument is of length zero")
            if (length(connectionCount) == 0) {
                connectionCount <- 0
            }

            return(connectionCount)
        }

        connectionCount <- getConnectonCount(
            user = user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )

        while (connectionCount > 2) {
            print(paste(connectionCount, "connections open. Sleep 30 seconds and try again."))

            Sys.sleep(30)


            connectionCount <- getConnectonCount(
                user = user,
                password = password,
                dbname = prim.data.db,
                host = host,
                port = port
            )
        }
    }

    ## Uploading of data frame to database. Happens only if all columns are defined ##
    # library(RMySQL)
    ## Connect to MySQL to check existence of database ##
    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = password,
        host = host,
        port = port,
        new.table = TRUE
    )

    ## Create the database if it does not exist already##
    res <- DBI::dbGetQuery(
        dbDB,
        paste(
            "CREATE DATABASE IF NOT EXISTS ",
            prim.data.db,
            sep = ""
        )
    )

    DBI::dbDisconnect(dbDB)

    ## Ensure that df.data has a row_names column ##
    df.data[["row_names"]] <- first.row.name.index:(first.row.name.index + nrow(df.data) - 1)

    ## Check if all columns are assigned in db.col.parameter.list ##
    all.col.string.vec <- as.vector(do.call("c", db.col.parameter.list))

    ## Create a vector that contains all col names that contain at least in part the string in all.cols.vec

    ###############################################################################
    ## Function start                                                            ##
    get.all.col.names.with.these.strings <- function(all.col.string.vec) {
        all.assigned.cols <- vector(mode = "character", length = 0)
        for (i in 1:length(all.col.string.vec)) {
            pos <- grep(all.col.string.vec[i], names(df.data))
            if (length(pos) > 0) {
                all.assigned.cols <- append(all.assigned.cols, names(df.data)[pos])
            }
        }
        return(all.assigned.cols)
    }

    ## End of function                                                           ##
    ###############################################################################
    all.assigned.cols <- get.all.col.names.with.these.strings(all.col.string.vec)

    ## Ensure that all database columns are assigned ##
    not.assigned <- names(df.data)[!(names(df.data) %in% all.assigned.cols)]

    if (length(not.assigned) == 0) {
        print("All database columns are defined. Uploading to database...")
    } else {
        print(
            paste0(
                "The following database columns have not been defined: ",
                paste(not.assigned,
                    collapse = ", "
                ),
                ". Datatable not uploaded to database."
            )
        )
        stop(not.assigned)
    }


    ## Connect to database for dbtable upload  ##
    ## (port added 2026-12: without it the connection went to the client
    ## default port 3306 and failed on servers listening elsewhere, e.g. 6008)
    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = password,
        dbname = prim.data.db,
        host = host,
        port = port
    )

    ## Remove all tables with the same name from db ##
    if (new.table) {
        res <- DBI::dbGetQuery(
            dbDB,
            paste(
                "DROP TABLE IF EXISTS ",
                dbTableName,
                sep = ""
            )
        )
        DBI::dbDisconnect(dbDB)
    }

    ## Upload up to increment rows in one go ##
    iter <- nrow(df.data) %/% increment
    if (nrow(df.data) %% increment != 0) {
        iter <- iter + 1
    }

    ## The remaining rows are tracked as an index vector. The chunks are the same
    ## as when the remaining rows were copied into a new data frame after every
    ## chunk, without copying the whole table iter times.
    rowIdx <- seq_len(nrow(df.data))
    for (i in 1:iter) {
        if (length(rowIdx) > increment) {
            limit <- increment
        } else {
            limit <- length(rowIdx)
        }
        ## Take the next chunk
        df.temp <- df.data[rowIdx[1:limit], ]
        rowIdx <- rowIdx[(increment + 1):length(rowIdx)]

        uploaded <- FALSE
        nTry <- 0
        ## Retry this chunk on error (with back-off); stop after 10 failed attempts
        ## instead of retrying a persistent error forever
        while (!uploaded) {
            nTry <- nTry + 1
            tryCatch(
                {
                    killDbConnections()
                    dbDB <- DBI::dbConnect(
                        drv = RMySQL::MySQL(),
                        user = user,
                        password = password,
                        dbname = prim.data.db,
                        host = host,
                        port = port
                    )

                    ## Upload new dataframe to database ##
                    res <- DBI::dbWriteTable(
                        dbDB,
                        dbTableName,
                        df.temp,
                        row.names = FALSE,
                        append = TRUE,
                        overwrite = FALSE
                    )
                    DBI::dbDisconnect(dbDB)
                    uploaded <- TRUE
                    # dbDisconnect(dbDB)
                },
                error = function(e) {
                    cat("Upload errror :", conditionMessage(e), "\n")
                    if (nTry >= 10) {
                        stop("Upload of ", dbTableName, " failed after 10 attempts: ", conditionMessage(e), call. = FALSE)
                    }
                    Sys.sleep(min(2^(nTry - 1), 30))
                }
            )
        }

        print(paste0(i * increment, " rows uploaded to database..."))
        ## Connect to database for dbtable upload  ##
    }

    ####################################################
    ## Function alterDBtable
    alterDBtable <- function(cmd.string = "mysql command",
                             user = "user",
                             password = "password",
                             dbname = "prim.data.db",
                             host = "host",
                             port = 3306) {
        if (host == "clvd1-db-u-p-31" && port == 3306) {
            port <- 6008
        }
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )

        tryCatch(
            {
                DBI::dbGetQuery(
                    dbDB,
                    cmd.string
                )
            },
            error = function(e) {
                paste0("Alter not executed. cmd.vector[", i, "]")
            }
        )

        DBI::dbDisconnect(dbDB)
    }

    ## End of function ##
    ######################
    mysql.cmd <- ""
    if (new.table) {
        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD UNIQUE(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = dbname,
            host = host,
            port = port
        )

        ## Describe key columns in database table ##
        mysql.cmd <- paste(
            "ALTER TABLE `",
            dbTableName,
            "` ADD UNIQUE(`row_names`)",
            sep = ""
        )


        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD PRIMARY KEY(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = dbname,
            host = host,
            port = port
        )


        ###############################################################################
        ## Characterize and define secondary database columns                        ##
        for (i in 1:length(db.col.parameter.list)) {
            descriptor <- names(db.col.parameter.list[i])
            cols.in.class <-
                get.all.col.names.with.these.strings(db.col.parameter.list[[i]])

            if (length(cols.in.class) > 0) {
                print(
                    paste0(
                        "Assigned ",
                        paste0(cols.in.class, collapse = ", "),
                        " as ",
                        descriptor, "."
                    )
                )

                ## Assign column names to MySQL class ##
                alteration.string <-
                    paste0("ALTER TABLE ", dbTableName, " ")
                for (j in 1:length(cols.in.class)) {
                    alteration.string <- paste0(
                        alteration.string,
                        paste0(
                            "CHANGE `", cols.in.class[j], "` `", cols.in.class[j], "` ", descriptor, ", "
                        )
                    )
                }
                ## Remove last comma from string
                alteration.string <-
                    substr(alteration.string, 1, (nchar(alteration.string) - 2))

                ## Carry out alteration
                ## Connect to database for dbtable upload  ##
                ## Connection is repated to avoid loss of a short lived connection.
                alterDBtable(
                    cmd.string = alteration.string,
                    user = user,
                    password = password,
                    dbname = dbname,
                    host = host,
                    port = port
                )
            }
            # print(alteration.string)
            ## If the first column class matches no column, alteration.string does
            ## not exist yet and the call used to stop here (after the upload).
            ## exists() searches the same environments as the lookup below.
            if (!exists("alteration.string")) {
                alteration.string <- ""
            }
            mysql.cmd <- append(
                mysql.cmd,
                alteration.string
            )

            # DBI::dbGetQuery(dbDB,
            #           alteration.string)
        }
    }
    ## End characterize and define secondary database columns                  ##
    #############################################################################
    ## Add index based on row namems ##

    if (length(cols2Index) > 0) {
        for (i in 1:length(cols2Index)) {
            print("...indexing...")
            cmd.string <- paste0("CREATE INDEX idx_", cols2Index[i], " ON ", dbTableName, " (", cols2Index[i], ")")

            dbDB <- DBI::dbConnect(
                drv = RMySQL::MySQL(),
                user = user,
                password = password,
                dbname = prim.data.db,
                host = host,
                port = port
            )

            tryCatch(
                {
                    DBI::dbGetQuery(
                        dbDB,
                        cmd.string
                    )
                },
                error = function(e) {
                    stop(paste0("Database table not uploaded. Problem adding index ", cols2Index[i], "."))
                }
            )

            DBI::dbDisconnect(dbDB)

            print(paste0("Datatable ", dbTableName, " successfully uploaded and column(s) ", paste(cols2Index, collapse = " "), " indexed."))
        }
    }
    return(mysql.cmd)
}


# RENAME TABLE p131_rna_seq_table_part_1 TO p131_rna_seq_table
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_2;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_3;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_4;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_5;

# DROP TABLE p131_rna_seq_table_part_2;
# DROP TABLE p131_rna_seq_table_part_3;
# DROP TABLE p131_rna_seq_table_part_4;
# DROP TABLE p131_rna_seq_table_part_5;

## End of function                                                           ##
###############################################################################
