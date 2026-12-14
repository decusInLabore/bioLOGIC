###############################################################################
## Kill connections                                                          ##


killDbConnections <- function() {
    # library(RMySQL)
    all_cons <- dbListConnections(RMySQL::MySQL())
    print(all_cons)
    for (con in all_cons) {
        res <- DBI::dbDisconnect(con)
    }
    # print(paste(length(all_cons), " connections killed."))
}
##                                                                           ##
###############################################################################


###############################################################################
# Function upload pca.table.to.db()                                           #
###############################################################################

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
    dbDB <- DBI::dbConnect(drv = RMySQL::MySQL(), user = db.user, password = db.pwd, dbname = prim.data.db, host = host, port = port)
    DBI::dbGetQuery(dbDB, paste("DROP TABLE IF EXISTS ", PCAdbTableName, sep = ""))
    dbWriteTable(dbDB, PCAdbTableName, df.pca, row.names = FALSE)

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

## End of function                                                           ##
###############################################################################

###############################################################################
# (19) upload.datatable.to.database()
###############################################################################

## Indexing of gene name column
# CREATE INDEX idx_mgi_symbol ON p268_rna_seq_table(mgi_symbol)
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
        getConnectonCount <- function(user = "user",
                                      password = "password",
                                      dbname = "prim.data.db",
                                      host = "host") {
            dbDB <- DBI::dbConnect(
                drv = RMySQL::MySQL(),
                user = user,
                password = password,
                # dbname = prim.data.db,
                host = host
            )

            connectionCount <- as.numeric(
                DBI::dbGetQuery(
                    dbDB,
                    "SELECT COUNT(1) ConnectionCount, user FROM information_schema.processlist WHERE user <> 'system user' AND user = 'boeingS' GROUP BY user;"
                )$ConnectionCount
            )

            DBI::dbDisconnect(dbDB)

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
    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = password,
        dbname = prim.data.db,
        host = host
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

    for (i in 1:iter) {
        if (nrow(df.data) > increment) {
            limit <- increment
        } else {
            limit <- nrow(df.data)
        }
        df.temp <- df.data[1:limit, ]
        df.data <- df.data[(increment + 1):nrow(df.data), ]

        uploaded <- FALSE
        while (!uploaded) {
            tryCatch(
                {
                    killDbConnections()
                    dbDB <- DBI::dbConnect(
                        drv = RMySQL::MySQL(),
                        user = user,
                        password = password,
                        dbname = prim.data.db,
                        host = host
                    )

                    ## Upload new dataframe to database ##
                    res <- dbWriteTable(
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
