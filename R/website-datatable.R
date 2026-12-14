###############################################################################
## (1) Datatable.to.website.ptm                                              ##
###############################################################################

# df data input
# Requires a logFC mention in the contrast_X_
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
    df.data[is.na(df.data)] <- ""

    # Enable filtering of low count rows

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
    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))] <- apply(
        df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))],
        2,
        as.numeric
    )

    ## End df.lg2.row.avg.table creation for all rows                        ##

    ###########################################################################
    ## Create heatmap parameters and default selections                      ##

    # Data preprocessing accoring to selection #
    if (heatmap.preprocessing == "lg2") {
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ])
        }
    } else if (heatmap.preprocessing == "lg2.row.avg") {
        # Calculate row means
        row_means <- rep(0, nrow(df.lg2.row.avg.table))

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

    # Make col.sorted heatmap ##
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
## End of function                                                           ##
###############################################################################


###############################################################################
## Make heatmap                                                              ##
###############################################################################
# Make heatmap function                                                       #
###############################################################################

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

    selcol <- grDevices::colorRampPalette(brewer.pal(12, "Set3"))
    selcol2 <- grDevices::colorRampPalette(brewer.pal(9, "Set1"))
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
