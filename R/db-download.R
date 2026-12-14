###################################
# (17) Load datatable from database#
###################################
#' @export

import.db.table.from.db <- function(
  dbtable = "interpro_categori",
  dbname = "reference_categories_db_new",
  user = "boeings",
  password = "",
  host = "www.biologic-db.org",
  port = 3306
) {
    ## Helper function ##
    oldw <- getOption("warn")
    options(warn = -1)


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
        }
    }
    options(warn = oldw)
    return(df.data)
}

# End of function

###############################################################################
## (18) Retrieve gene category from db                                       ##
###############################################################################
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
