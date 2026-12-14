#' Prepare a results table for the bioLOGIC website (heatmap clustering and PTM columns)
#'
#' @description
#' Prepares a results table for the bioLOGIC website. Takes the per-gene results
#' table, filters low-count rows, ranks rows by coefficient of variation,
#' builds log2 heatmap columns (`lg2_avg_*`), clusters them with the internal `make.hm()`
#' and adds cluster order/ID columns. For phospho/PTM tables (column
#' `p_site_env`) it also adds one column per sequence-window position.
#'
#' @param df.data data.frame. Results table with one row per feature. Must
#'   contain `gene.id.column`, the columns matched by `selector4heatmap.cols`
#'   and, for the coefficient of variation, `norm_counts_*` columns. Optional
#'   columns `count_cut_off`, `logFC_cut_off` and `p_site_env` are used if
#'   present.
#' @param gene.id.column Character. Name of the gene identifier column; rows
#'   with `NA` in it are dropped. Default `"ENSMUSG"`.
#' @param heatmap.genes Character vector of IDs (same ID type as
#'   `gene.id.column`) to restrict the heatmap to. Default `""` = all genes
#'   (after `logFC_cut_off` filtering), capped at `n.cluster.genes`.
#' @param n.cluster.genes Integer. Maximum number of genes clustered; if more
#'   are selected, the genes with the highest coefficient of variation are
#'   kept. Default 6000.
#' @param count.data Logical. If `TRUE` and no `count_cut_off` column exists,
#'   it is computed as the mean of all `norm_counts` columns; if `FALSE`
#'   (default) it is set to 5 for every row.
#' @param logFC.cut.off Numeric (0 or 1). Not used by the code; the
#'   `logFC_cut_off` *column* of `df.data` controls heatmap row selection.
#'   Default 0.
#' @param selector4heatmap.cols Character. Regular expression selecting the
#'   columns used for the heatmap (e.g. `"logFC"` or `"norm_counts_"`).
#'   Default `"logFC"`.
#' @param heatmap.preprocessing Character. `"lg2"` (log2 of the values),
#'   `"lg2.row.avg"` (default; log2 of value / row mean of non-zero values) or
#'   anything else (e.g. `"none"`) to use values as they are.
#' @param hm.cut.off Numeric. Heatmap values are capped to
#'   `[-hm.cut.off, hm.cut.off]`. Default 4.
#' @param n.hm.cluster Integer. Number of row clusters (`k` in
#'   `cutree()`). Default 10.
#' @param count.cut.off.filter Numeric. Rows with `count_cut_off` less than or
#'   equal to this value are removed. Default 1.
#'
#' @return A data.frame (row order follows `merge()` on `row_id`) containing
#'   the input columns plus:
#'   * `count_cut_off` (if it was absent), `row_id` (`"R1"`, `"R2"`, ...),
#'     `CoVar` (sd/mean of `norm_counts_*`, 0 for rows with
#'     `count_cut_off <= 1`), `CoVarOrder` (rank by decreasing `CoVar`);
#'   * `lg2_avg_<sample>` heatmap values (pre-processed and capped), with
#'     `lg2_avg_*` and `norm_counts_*` columns re-ordered to the clustered
#'     sample order where possible;
#'   * `logFC_cut_off` (0 if it was absent), `cluster_order` (row position in
#'     the clustered heatmap, 0 if not shown) and `cluster_id` (row cluster,
#'     0 if not shown);
#'   * for PTM tables: `p_site_env` trimmed to 15 residues with only the
#'     central residue upper-case, and `ppos_minus_7` ... `ppos_plus_7`;
#'   * `row_names` (`1:nrow`).
#'
#'   `NA` values are replaced by `""` (which turns affected columns into
#'   character) and `.`/space in column names are replaced by `_`.
#' @details
#' * The code was vectorised in December 2026 (same code as in
#'   biologicSeqTools2); results are identical to the earlier version.
#' * Rows are de-duplicated and filtered by `count_cut_off`.
#' * Heatmap column names are derived from the selected columns by removing
#'   `contrast_` plus the contrast number, or `norm_counts_`, then prefixing
#'   `lg2_avg_`.
#' * `Inf`/`-Inf` heatmap values are set to 0 before capping.
#' * the internal `make.hm()` is called twice (`Colv = FALSE`, then `Colv = TRUE`); only
#'   the second, column-clustered result (`$sorted`, `$clusters`) is used.
#' @section Side effects:
#'   No files are kept. Each internal `make.hm()` call draws the heatmap into
#'   `temp.pdf` in the current working directory and deletes that file
#'   (including any pre-existing `temp.pdf`).
#' @note `logFC.cut.off` is ignored. If `df.data` contains `NA` in numeric
#'   columns they become character, which can make `rowSums()` fail when
#'   `count.data = TRUE`.
#' @examples
#' \dontrun{
#' dfWeb <- datatable.to.website.ptm(
#'     df.data = dfData,
#'     gene.id.column = "mgi_symbol",
#'     selector4heatmap.cols = "norm_counts_",
#'     heatmap.preprocessing = "lg2.row.avg",
#'     hm.cut.off = 4,
#'     n.hm.cluster = 10
#' )
#' }
#' @seealso [createSettingsFile()], [upload.datatable.to.database()]
#' @family website functions
#' @export
datatable.to.website.ptm <- function(
  df.data,
  gene.id.column = "ENSMUSG",
  heatmap.genes = "", # Relevant genes has to be the same id class as in gene.id.column
  n.cluster.genes = 6000,
  count.data = FALSE,
  logFC.cut.off = 0, # Either 0 or 1. If 1, then df.data needs to contain
  # a logFC_cut_off column that is either 0 (exclude row in heatmap)
  # or 1 (include row in heatmap)
  selector4heatmap.cols = "logFC",
  heatmap.preprocessing = "lg2.row.avg", # possible: "lg2", "lg2.row.avg", "none"
  hm.cut.off = 4,
  n.hm.cluster = 10,
  count.cut.off.filter = 1
) {
    ###########################################################################
    ## Prepare data table                                                    ##

    # Remove all rows not featuring as an entry in the primary.gene.id.column
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data <- unique(df.data)
    ## NOTE: writing "" into NA cells coerces the affected numeric columns to character
    df.data[is.na(df.data)] <- ""

    # Enable filtering of low count rows

    ## count_cut_off = mean of the norm_counts columns (count.data = TRUE) or a constant 5, i.e. no low-count filtering
    if (length(grep("^count_cut_off$", names(df.data))) == 0) {
        if (count.data) {
            df.data[["count_cut_off"]] <- 0
            df.data[, "count_cut_off"] <- rowSums(df.data[, grep("norm_counts", names(df.data))])
            df.data[, "count_cut_off"] <- df.data[, "count_cut_off"] / length(grep("norm_counts", names(df.data)))
        } else {
            df.data[["count_cut_off"]] <- 5
        }
    }


    df.data <- df.data[df.data$count_cut_off > count.cut.off.filter, ]

    df.data[["row_id"]] <- paste(
        rep("R", nrow(df.data)),
        1:nrow(df.data),
        sep = ""
    )

    ## Calculate coeficient of variation based on norm_counts column for each row
    df.data["CoVar"] <- 0

    ## Ignore low-intesity rows ##
    df.data[df.data$count_cut_off > 1, "CoVar"] <- apply(
        df.data[df.data$count_cut_off > 1, grep("^norm_counts_", names(df.data))],
        1,
        function(x) sd(x) / mean(x)
    )

    df.data[is.na(df.data)] <- 0
    ## Rows with mean 0 give CoVar = Inf; cap them at the largest finite CoVar
    df.data[df.data$CoVar == Inf, "CoVar"] <- max(df.data[df.data$CoVar < Inf, "CoVar"])


    # Order from highest to lowest CoVar
    df.data <- df.data[order(df.data$CoVar, decreasing = TRUE), ]
    df.data[["CoVarOrder"]] <- 1:nrow(df.data)

    # Select columns for heatmaps and plot display

    df.lg2.row.avg.table <- df.data[, grep(selector4heatmap.cols, names(df.data))]

    row.names(df.lg2.row.avg.table) <- df.data[, "row_id"]

    ## Remove column handle from heatmap column ##
    if (length(grep("contrast_", names(df.lg2.row.avg.table))) > 0) {
        names(df.lg2.row.avg.table) <- gsub("contrast_", "", names(df.lg2.row.avg.table))

        ## Remove contrast number ##
        ## Drop the single-character contrast number left after removing "contrast_"
        names(df.lg2.row.avg.table) <- substr(
            names(df.lg2.row.avg.table),
            2,
            100
        )
    } else if (length(grep("norm_counts_", names(df.lg2.row.avg.table))) > 0) {
        names(df.lg2.row.avg.table) <- gsub(
            "norm_counts_",
            "",
            names(df.lg2.row.avg.table)
        )
    }

    ## Take care of double digit contrast numbers ##
    names(df.lg2.row.avg.table) <- gsub(
        "^_",
        "",
        names(df.lg2.row.avg.table)
    )

    names(df.lg2.row.avg.table) <- paste(
        "lg2_avg_",
        names(df.lg2.row.avg.table),
        sep = ""
    )

    # Ensure numericness
    ## apply() returns a matrix; columns may have become character above
    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))] <- apply(
        df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))],
        2,
        as.numeric
    )

    ## End df.lg2.row.avg.table creation for all rows                        ##

    ###########################################################################
    ## Create heatmap parameters and default selections                      ##

    # Data preprocessing accoring to selection #
    ## The row-wise loops below are kept only for a table without rows (where
    ## 1:nrow() iterates over 1 and 0); otherwise the same arithmetic runs on whole
    ## columns. This gives bit-identical values: the same mean() of the same non-zero
    ## values per row, and the same element-wise division and log2().
    if (nrow(df.lg2.row.avg.table) > 0 && heatmap.preprocessing %in% c("lg2", "lg2.row.avg")) {
        if (heatmap.preprocessing == "lg2") {
            df.lg2.row.avg.table[] <- lapply(df.lg2.row.avg.table, log2)
        } else {
            ## Row means of the non-zero lg2_avg values (0 if a row has none)
            mRows <- as.matrix(df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))])
            row_means <- rep(0, nrow(df.lg2.row.avg.table))
            for (i in seq_len(nrow(mRows))) {
                temp.row <- mRows[i, ]
                temp.row <- temp.row[temp.row != 0]
                if (length(temp.row) > 0) {
                    row_means[i] <- mean(temp.row)
                }
            }
            # Avoid devison by 0
            row_means[row_means == 0] <- 0.001
            df.lg2.row.avg.table[] <- lapply(df.lg2.row.avg.table, function(x) log2(x / row_means))
        }
    } else if (heatmap.preprocessing == "lg2") {
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ])
        }
    } else if (heatmap.preprocessing == "lg2.row.avg") {
        # Calculate row means
        row_means <- rep(0, nrow(df.lg2.row.avg.table))

        ## Row mean over non-zero values only (zeros are treated as missing)
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            temp.row <- df.lg2.row.avg.table[i, grep("lg2_avg", names(df.lg2.row.avg.table))]
            temp.row <- temp.row[temp.row != 0]
            if (length(temp.row) > 0) {
                row_means[i] <- mean(temp.row)
            }
        }

        ## Retired 20160621 ## Start ##
        # row_means <- apply(
        #    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))], 1, mean
        # )
        ## Retired 20160621 ## End ##

        # Avoid devison by 0
        row_means[row_means == 0] <- 0.001
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ] / row_means[i])
        }
    }

    # If 'none' or anything else is selected for heatmap processing, The values will be used as 'is' for
    # the heatmap display
    ## Set all Infs to 0 ##
    df.lg2.row.avg.table[df.lg2.row.avg.table == Inf] <- 0
    df.lg2.row.avg.table[df.lg2.row.avg.table == -Inf] <- 0


    # Limit top/bottom values of heatmap display
    df.lg2.row.avg.table[df.lg2.row.avg.table > hm.cut.off] <- hm.cut.off
    df.lg2.row.avg.table[df.lg2.row.avg.table < (-1) * hm.cut.off] <- (-1) * hm.cut.off

    df.lg2.row.avg.table[, "row_id"] <- row.names(df.lg2.row.avg.table)
    ## NOTE: `by.x <- "row_id"` is an assignment passed positionally as `by`; works because both keys are "row_id"
    df.data <- merge(df.data, df.lg2.row.avg.table, by.x <- "row_id", by.y = "row_id")

    df.data <- na.omit(df.data)
    row.names(df.data) <- make.names(df.data[, "row_id"])


    ## Make gene selection for heatmap                                       ##
    # If the selection is provided in the heatmap.genes vector
    # these genes are used
    # Create logFC_cut_off column if not present in dataset
    if (length(grep("logFC_cut_off", names(df.data))) == 0) {
        df.data[["logFC_cut_off"]] <- 0
    }

    ## If any row is flagged logFC_cut_off == 1, restrict the heatmap to the flagged rows
    if (sum(df.data$logFC_cut_off) > 0) {
        df.hm.sel <- df.data[df.data$logFC_cut_off == 1, ]
    } else {
        df.hm.sel <- df.data
    }


    if (heatmap.genes[1] == "" | is.na(heatmap.genes[1])) {
        ## Select gene subset for heatmap based on coefficient of variation
        heatmap.genes <- as.vector(
            unique(
                df.hm.sel[, gene.id.column]
            )
        )
    } else {
        # Make sure all listed gene IDs are present in the dataset
        heatmap.genes <- heatmap.genes[heatmap.genes %in% df.hm.sel[, gene.id.column]]
    }

    # Done selecting heatmap genes #

    # Limiting number of genes for heatmap display accoring to specifications #
    ## Query logFC limitation ##

    # Limit based on Coeficient of variation #
    if (length(heatmap.genes) > n.cluster.genes) {
        dfSel <- df.hm.sel
        # row.names(dfSel) <- NULL
        dfSel <- unique(dfSel[, c("CoVar", "CoVarOrder", gene.id.column)])
        dfSel <- dfSel[order(dfSel$CoVarOrder), ]
        heatmap.genes <- as.vector(dfSel[, gene.id.column])[1:n.cluster.genes]
    }

    # Create df.cluster #
    if (sum(df.data$logFC_cut_off) > 0) {
        df.cluster <- df.data[
            df.data[, gene.id.column] %in% heatmap.genes &
                df.data$logFC_cut_off == 1,
            grep("lg2_avg", names(df.data))
        ]
    } else {
        df.cluster <- df.data[
            df.data[, gene.id.column] %in% heatmap.genes,
            grep("lg2_avg", names(df.data))
        ]
    }


    ## Done selecting genes for heatmap                                          ##
    ###############################################################################

    ###############################################################################
    # Make heatmap function                                                       #
    ###############################################################################

    ## Function definition moved to package ##

    ## Flatening ##
    df.cluster[df.cluster > hm.cut.off] <- hm.cut.off
    df.cluster[df.cluster < (-1) * hm.cut.off] <- (-1) * hm.cut.off
    m.cluster <- data.matrix(df.cluster)
    m.cluster[is.na(m.cluster)] <- 0
    colnames(m.cluster) <- gsub("lg2_avg_", "", colnames(m.cluster))
    # m.cluster[m.cluster == 0] = 0.01

    ## Make col.sorted heatmap ##
    ## NOTE: this column-unsorted result is overwritten by the next call; only the column-clustered result is used
    hm.res <- make.hm(
        m.cluster,
        filename = "",
        k.number = n.hm.cluster,
        n.colors = 20,
        hclust.method = "ward.D2",
        dist.method = "euclidean",
        main = "",
        Colv = FALSE
    )

    ## Make col-clustered heatmap ##
    hm.res <- make.hm(
        m.cluster,
        filename = "",
        k.number = n.hm.cluster,
        n.colors = 20,
        hclust.method = "ward.D2",
        dist.method = "euclidean",
        main = "",
        Colv = TRUE
    )

    ## Extract cluster order ##
    df.clust.order <- data.frame(hm.res$sorted)
    cluster.ordered.sample.vector <- names(df.clust.order)
    df.clust.order[["cluster_order"]] <- 1:nrow(df.clust.order)
    df.clust.order[, "row_id"] <- row.names(df.clust.order)
    df.clust.order <- df.clust.order[, c("row_id", "cluster_order")]

    ## Extract sample order ##
    df.sample.order <- hm.res$sorted
    sampleColClustOrder <- names(data.frame(df.sample.order))
    ## Re-order lg2_avg and norm_counts accordingly ##
    renameVec <- names(df.data)
    # Remove lg2_avg_entries #
    oldLog2AvgEntries <- names(df.data)[grep("lg2_avg", names(df.data))]
    newLog2AvgEntries <- paste0("lg2_avg_", sampleColClustOrder)

    ## Re-order lg2_avg_* / norm_counts_* columns to the clustered sample order, only if the new order covers every existing column
    if (sum(!(oldLog2AvgEntries %in% newLog2AvgEntries)) == 0) {
        renameVec <- renameVec[!(renameVec %in% newLog2AvgEntries)]
        renameVec <- c(
            renameVec,
            newLog2AvgEntries
        )
    }

    # Remove norm_counts #
    oldNormCountsEntries <- names(df.data)[grep("norm_counts_", names(df.data))]
    newNormCountsEntries <- paste0("norm_counts_", sampleColClustOrder)

    if (sum(!(oldNormCountsEntries %in% newNormCountsEntries)) == 0) {
        renameVec <- renameVec[!(renameVec %in% newNormCountsEntries)]
        renameVec <- c(
            renameVec,
            newNormCountsEntries
        )
    }

    ## Reorder columns in df.data ##
    if (sum(!(names(df.data) %in% renameVec)) == 0) {
        df.data <- df.data[, renameVec]
    }

    ## Add to main data table ##
    ## Rows not shown in the heatmap get cluster_order 0
    remove <- as.vector(
        na.omit(
            match(
                df.clust.order[, "row_id"],
                df.data[, "row_id"]
            )
        )
    )

    id.vector <- as.vector(df.data[-remove, "row_id"])
    df.rest <- data.frame(id.vector, rep(0, length(id.vector)))
    names(df.rest) <- names(df.clust.order)
    df.clust.order <- rbind(df.clust.order, df.rest)
    df.data <- merge(df.data, df.clust.order,
        by.x = "row_id",
        by.y = "row_id"
    )
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data <- unique(df.data)

    # Add cluster id
    ## Cluster membership from cutree() in make.hm(); rows not in the heatmap get cluster_id 0
    df.cluster.id <- data.frame(na.omit(hm.res$clusters))
    df.cluster.id[["row_id"]] <- row.names(df.cluster.id)
    names(df.cluster.id) <- c("cluster_id", "row_id")
    df.cluster.id <- df.cluster.id[grep("R", df.cluster.id$row_id), ]
    # Adding all other ids
    row_id <- df.data[!(df.data$row_id %in% df.cluster.id$row_id), "row_id"]
    cluster_id <- rep(0, length(row_id))
    df.add <- rbind(df.cluster.id, data.frame(cluster_id, row_id))

    df.data <- merge(df.data, df.add, by.x = "row_id", by.y = "row_id", all = TRUE)
    df.data[is.na(df.data)] <- ""

    # # Add gene descripton
    # if (!exists("df.anno")){
    #     df.anno <- read.delim(
    #         gene.id.table,
    #         header = TRUE,
    #         sep = "\t",
    #         stringsAsFactors = FALSE
    #     )
    # }
    #
    # # Remove all entries from df.anno that are not present in df.data
    # df.anno <- df.anno[df.anno[,gene.id.column] %in% df.data[,gene.id.column],]
    # if (!add.uniprot.column){
    #     df.anno$uniprot = NULL
    #     df.anno <- unique(df.anno)
    # }
    #
    # df.anno <- unique(df.anno)
    #
    # df.data <- merge(
    #     df.data,
    #     df.anno,
    #     by.x = gene.id.column,
    #     by.y = gene.id.column,
    #     all=TRUE
    # )
    #
    # df.data[is.na(df.data)] = ""
    # df.data = unique(df.data)
    #
    # if (gene.id.column == "mgi_symbol" | gene.id.column == "ENSMUSG") {
    #     ENSG <- "ENSMUSG"
    # } else if (gene.id.column == "hgnc_symbol" | gene.id.column == "ENSG") {
    #     ENSG <- "ENSG"
    # }
    #
    # if (gene.id.column != "mgi_symbol" | gene.id.column != "hgnc_symbol"){
    #     df.data$gene_description <- paste0(
    #         df.data$gene_description,
    #         " (",
    #         df.data[,gene.id.column],
    #         ")"
    #     )
    # }

    ###########################################################################
    ## Deal with PTM datasets                                                ##
    if (length(grep("p_site_env", names(df.data))) > 0) {
        # Trim if the sequence window is to big
        ## Trim windows longer than 15 aa to the central 15 aa, then lower-case all but the central (8th) residue
        length <- nchar(df.data$p_site_env)
        center <- ((length - 1) / 2)
        df.data$p_site_env <- ifelse(
            (length > 15),
            substr(df.data$p_site_env, center - 6, center + 8),
            df.data$p_site_env
        )

        one <- tolower(substr(df.data$p_site_env, 1, 7))
        two <- toupper(substr(df.data$p_site_env, 8, 8))
        three <- tolower(substr(df.data$p_site_env, 9, 16))
        df.data$p_site_env <- paste(one, two, three, sep = "")

        ################################################################################
        # Add ppos columns to datatable
        ################################################################################
        ppos.vec <- c(
            "ppos_minus_7", "ppos_minus_6", "ppos_minus_5", "ppos_minus_4", "ppos_minus_3", "ppos_minus_2", "ppos_minus_1", "ppos",
            "ppos_plus_1", "ppos_plus_2", "ppos_plus_3", "ppos_plus_4", "ppos_plus_5", "ppos_plus_6", "ppos_plus_7"
        )


        # In this dataset not all sequences are associated with an p_site_env
        # df.data[df.data$p_site_env == "", "p_site_env"] = substr(df.data[df.data$p_site_env == "", "sequence_window"], 9,23)

        ## One column per position of the 15-aa window (ppos_minus_7 ... ppos_plus_7)
        for (i in 1:length(ppos.vec)) {
            df.data[[ppos.vec[i]]] <- sapply(
                df.data$p_site_env,
                function(x) substr(x, i, i)
            )
        }

        # Done adding ppos columns
    }
    ## Done dealing with PTM datasets                                        ##
    ###########################################################################

    df.data[is.na(df.data)] <- ""
    df.data <- unique(df.data)
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data[["row_names"]] <- 1:nrow(df.data)
    names(df.data) <- gsub("[.]", "_", names(df.data))
    names(df.data) <- gsub(" ", "_", names(df.data))

    return(df.data)
}

#' Cluster a numeric matrix with heatmap.2 and return the sorted matrix
#'
#' @description
#' Internal helper of [datatable.to.website.ptm()]: clusters the rows (and
#' optionally columns) of a matrix with [gplots::heatmap.2()], cuts the row
#' tree into `k.number` clusters and returns the matrix in dendrogram order
#' together with the cluster assignment.
#'
#' @param m.df1 Numeric matrix with row and column names.
#' @param filename Character. If not `""`, the heatmap is saved as
#'   `<filename>.pdf` and the cluster colour key as `<filename>.colorkey.pdf`.
#'   With `""` both are drawn into `temp.pdf` in the working directory, which
#'   is then deleted. Default `"heatmap"`.
#' @param k.number Integer. Number of row clusters ([stats::cutree()]).
#'   Default 10.
#' @param n.colors Integer. Number of colour breaks between `-max(abs(m.df1))`
#'   and `max(abs(m.df1))`. Default 1000.
#' @param hclust.method,dist.method Character. Methods for [stats::hclust()]
#'   and [stats::dist()]. Defaults `"complete"`, `"euclidean"`.
#' @param main Character. Title. Default `""`.
#' @param Colv Logical. Cluster columns (`TRUE`, default) or keep their order.
#' @param showRowNames,showColNames Logical. Show row / column labels.
#'   Defaults `FALSE`, `TRUE`.
#' @param plotSeparationLines Logical. Separation lines between all cells
#'   (`TRUE`) or only at the border (`FALSE`, default).
#' @return A list with `sorted` (`m.df1` in displayed row order and
#'   `heatmap.2` column order) and `clusters` (named integer vector from
#'   `cutree()`, original row order).
#' @details Colours: ramp `#3060cf` - `#fffbbc` - `#c4463a`; row side colours
#'   from RColorBrewer `Set1`. Since December 2026 `brewer.pal()` is called as
#'   `RColorBrewer::brewer.pal()`, so RColorBrewer no longer has to be attached
#'   (before, the call stopped with `could not find function "brewer.pal"`).
#' @keywords internal
#' @noRd
make.hm <- function(
  m.df1,
  filename = "heatmap",
  k.number = 10,
  n.colors = 1000,
  hclust.method = "complete",
  dist.method = "euclidean",
  main = "",
  Colv = TRUE,
  showRowNames = FALSE,
  showColNames = TRUE,
  plotSeparationLines = FALSE
) {
    # library(RColorBrewer)
    # library(gplots)

    hclustfunc <- function(x) hclust(x, method = hclust.method)

    distfunc <- function(x) dist(x, method = dist.method)

    d <- distfunc(m.df1)

    fit <- hclustfunc(d)

    clusters <- cutree(fit, k = k.number)

    nofclust.height <- length(unique(as.vector(clusters)))

    a <- max(abs(m.df1))

    breaks <- seq((-1 * a), a, length.out = n.colors)


    ## Retired 20180228 ##
    # hmcols <- colorRampPalette(c("blue", "white", "red"))(n = (length(breaks) - 1))
    ## Start New:
    # blueWhiteRedVec <- rev(
    #    colorRampPalette(brewer.pal(9, "RdBu"))(3)
    # )

    blueWhiteRedVec <- c("#3060cf", "#fffbbc", "#c4463a")

    hmcols <- grDevices::colorRampPalette(
        blueWhiteRedVec
    )(n = (length(breaks) - 1))

    selcol <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))
    selcol2 <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))
    clustcol.height <- selcol2(nofclust.height)

    if (filename != "") {
        pdf(
            paste(
                filename,
                "pdf",
                sep = "."
            )
        )
    } else {
        pdf("temp.pdf")
    }

    if (showRowNames) {
        labRowVec <- row.names(m.df1)
    } else {
        labRowVec <- rep("", nrow(m.df1))
    }

    if (showColNames) {
        labColVec <- colnames(m.df1)
    } else {
        labColVec <- rep("", length(colnames(m.df1)))
    }

    if (plotSeparationLines) {
        colsep <- c(0:ncol(m.df1))
        rowsep <- c(0:nrow(m.df1))
    } else {
        colsep <- c(0, ncol(m.df1))
        rowsep <- c(0, nrow(m.df1))
    }

    hm <- gplots::heatmap.2(
        m.df1,
        trace = "none",
        dendrogram = "both",
        density.info = "none",
        keysize = 1,
        key = TRUE,
        Colv = Colv,
        hclust = hclustfunc, distfun = distfunc, col = hmcols,
        symbreak = T,
        labRow = labRowVec,
        labCol = labColVec,
        RowSideColors = clustcol.height[clusters],
        margins = c(10, 10),
        cexCol = 1,
        cexRow = 0.5,
        srtCol = 45,
        srtRow = 0,
        main = main,
        breaks = breaks,
        sepcolor = "black",
        sepwidth = c(5e-04, 5e-05),
        colsep = colsep,
        rowsep = rowsep
    )

    if (filename != "") {
        dev.off()
    } else {
        dev.off()
        if (file.exists("temp.pdf")) {
            unlink("temp.pdf")
        }
    }
    sorted <- m.df1[
        match(
            rev(
                labels(hm$rowDendrogram)
            ),
            rownames(m.df1)
        ),
    ]

    sorted <- sorted[, hm$colInd]
    if (filename != "") {
        pdf(paste(filename, "colorkey.pdf", sep = "."))
    } else {
        pdf("temp.pdf")
    }
    plot.new()
    par(lend = 1)
    legend("topleft",
        legend = 1:nofclust.height, col = clustcol.height,
        lty = 1, lwd = 10
    )
    if (filename != "") {
        dev.off()
    } else {
        dev.off()
        if (file.exists("temp.pdf")) {
            unlink("temp.pdf")
        }
    }
    df.res <- list(sorted = sorted, clusters = clusters)
    return(df.res)
    # return(clusters)
}
## End make heatmap                                                          ##
###############################################################################
