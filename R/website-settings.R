#' Write the settings.php file of a bioLOGIC website experiment
#'
#' @description
#' Builds the PHP settings array that configures one experiment on the
#' bioLOGIC website (database tables, samples and their colours, heatmap
#' limits, Venn-diagram sliders, scatterplot columns and optionally a time
#' course) and writes it to `<webSiteDir>/<project_id>/settings.php`.
#'
#' @param obj A bioLOGIC analysis object (S4). Used: `parameterList$labname`,
#'   `$cat.ref.db.table`, `$rnaseqdbTableName`, `$geneIDcolumn`,
#'   `$displayPTMcolumn`, `$heamap.headline.text`, `$count.table.headline`,
#'   `$count.table.sidelabel` and `dbDetailList$primDataDB`.
#' @param df.data data.frame. The website table (output of
#'   [datatable.to.website.ptm()]); used to find the Venn, heatmap and
#'   scatterplot columns.
#' @param defaultXcolName,defaultYcolName Character. Columns shown on the
#'   scatterplot axes by default. `NULL` (default) selects the first and
#'   second matched scatterplot columns; see *Note*.
#' @param timepointName Character. Name of the time point column in the
#'   design. If not `NULL`, a time-course block is added; see *Global
#'   variables*. Default `NULL`.
#' @param sample.order Character vector of the sample columns (e.g.
#'   `norm_counts_<sample>`) in display order. `""` uses the sorted
#'   `norm_counts_` columns of `database.table`; see *Global variables*.
#' @param heatmapSampleOrder Character vector of the heatmap columns for the
#'   Venn `experiments` entry. `""` uses the `lg2_avg` columns of `df.data`.
#' @param sample.names Character vector of display names. `""` (default)
#'   derives them from `sample.order` (`norm_counts_` removed, `_` replaced by
#'   spaces).
#' @param count.sample.colors Colours used as sample colours when no variable
#'   `sample.colors` exists; `""` gives `rainbow(length(sample.order))`.
#' @param ptm.colum,count.table.headline,count.table.sidelabel,heamap.headline.text,primDataTable
#'   Not used; the corresponding values are taken from `obj`.
#' @param venn.slider.selector.strings Character vector of regular
#'   expressions; every matching column of `df.data` gets a Venn slider with
#'   its rounded minimum and maximum. At least one column must match.
#' @param plot.selection.strings Character vector of regular expressions
#'   selecting the scatterplot columns.
#' @param webSiteDir Character. Directory of the website's experiment folders.
#' @param upper_heatmap_limit,lower_heatmap_limit Numeric heatmap colour
#'   limits. Defaults 3 and -3.
#' @param project_id Character. Experiment folder name.
#' @param pcaDbTable Character. Name of the PCA table; if not `NULL` a `'pca'`
#'   entry is added. Default `NULL`.
#' @param pointer Character. Heatmap pointer label. Default `"Gene Symbol:"`.
#'
#' @return `NULL`, invisibly. Called to write the file.
#'
#' @section Global variables:
#'   The function reads variables that are not arguments, as defined by the
#'   house analysis templates:
#'   * `sample.colors`: the sample colours. Since December 2026,
#'     `count.sample.colors` is used if no such variable exists; before, the
#'     call stopped with `object 'sample.colors' not found`.
#'   * `Obio`: the analysis object whose `dfDesign` (with columns
#'     `dataseries`, `timepoint`, `sample.id`, `sample.group` and optionally
#'     `dataseries_order`, `ts_color`) builds the time course, only if
#'     `timepointName` is set.
#'   * `database.table`: only if `sample.order = ""`.
#'
#' @section Side effects:
#'   **Changes the working directory to `webSiteDir`** (with [setwd()]) and
#'   does not change it back. Creates `<webSiteDir>/<project_id>` and
#'   overwrites `settings.php` there.
#'
#' @note If `defaultYcolName` is `NULL`, the code assigns the second
#'   scatterplot column to `defaultXcolName` (overriding it) and leaves
#'   `default-y` empty. This long-standing behaviour is kept.
#'
#' @examples
#' \dontrun{
#' sample.colors <- rainbow(16)
#' createSettingsFile(
#'     obj = Obio,
#'     df.data = dfWebsiteTable,
#'     sample.order = paste0("norm_counts_", dfDesign$sample.id),
#'     heatmapSampleOrder = "",
#'     venn.slider.selector.strings = c("contrast_1_logFC", "contrast_1_padj"),
#'     plot.selection.strings = c("_logFC", "_lg10p"),
#'     webSiteDir = "/path/to/biologic/src/experiments",
#'     project_id = "RN19010",
#'     pcaDbTable = "RN19010_PCA"
#' )
#' }
#' @seealso [datatable.to.website.ptm()]
#' @family website functions
#' @export
createSettingsFile <- function(
  obj = "object",
  df.data = "database.table",
  defaultXcolName = NULL,
  defaultYcolName = NULL,
  timepointName = NULL,
  sample.order = "names(database.table)[grep('norm_counts', names(databse.table))]", # set to "" to go with default sorting
  heatmapSampleOrder = "lg2_avg vec",
  sample.names = "", # default is sample.order
  count.sample.colors = "rainbow(length(sample.order))",
  ptm.colum = "display_ptm",
  count.table.headline = "PTM ratio H/L counts for all samples",
  count.table.sidelabel = "Counts",
  venn.slider.selector.strings = 'c("contrast_x_logFC", "constrast_x_padj")',
  plot.selection.strings = 'c(
    "_logFC",
    "_PCA_",
    "_lg10p"
)',
  webSiteDir = "/camp/stp/babs/working/boeings/Stefan/protocol_files/github/biologic/src/experiments",
  upper_heatmap_limit = 3,
  lower_heatmap_limit = -3,
  heamap.headline.text = "heamap.headline.text",
  project_id = "project_id",
  primDataTable = "p123_rna_seq_table",
  pcaDbTable = NULL,
  pointer = "Gene Symbol:"
) {
    ###############################################################################
    ## Create timecourse string from dfDesign                                    ##

    createTSparams <- function(dfDesign = Obio@dfDesign,
                               timepointName = "Timepoint") {
        tsOrder <- as.numeric(sort(unique(dfDesign$timepoint)))
        scriptVec <- as.vector(NULL, mode = "character")
        scriptVec <- c(
            scriptVec,
            "// New Begin: Timecourse",
            "'timecourse_chart' => array(",
            "    'timepoint_name' => 'Day',",
            "    'display_median' => 'calculate_median',",
            paste0("    'timepoint_array' => array(", paste(tsOrder, collapse = ","), "),"),
            "    'datasets' => array("
        )


        if (length(grep("dataseries_order", names(dfDesign))) > 0) {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order", "ts_color")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- rainbow(length(dataseriesVec))
            }
        } else {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "ts_color")])
                dfO <- dfO[order(dfO$dataseries, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dataseriesVec <- sort(unique(dfDesign$dataseries))
                dataseriesColVec <- rainbow(length(dataseriesVec))
            }
        }


        for (i in 1:length(dataseriesVec)) {
            dfTemp <- unique(
                dfDesign[dfDesign$dataseries == dataseriesVec[i], c("sample.id", "dataseries", "sample.group", "timepoint")]
            )

            dfTemp <- dfTemp[order(dfTemp$timepoint, decreasing = F), ]
            timepointVec <- unique(dfTemp$timepoint)
            sampleGroupVec <- unique(dfTemp$sample.group)

            scriptVec <- c(
                scriptVec,
                paste0("'", dataseriesVec[i], "' => array("),
                paste0("    'color' => '", dataseriesColVec[i], "',"),
                paste0("    'sample_group' => array(")
            )

            for (j in 1:length(sampleGroupVec)) {
                dfTemp3 <- unique(dfDesign[dfDesign$sample.group %in% sampleGroupVec, c(timepointName, "sample.group")])
                dfTemp3 <- dfTemp3[order(dfTemp3[, timepointName], decreasing = F), ]
                timepointVec <- as.numeric(dfTemp3[, timepointName])

                dfTemp2 <- unique(dfTemp[dfTemp$sample.group == sampleGroupVec[j], ])
                scriptVec <- c(
                    scriptVec,
                    paste0("'", sampleGroupVec[j], "' => array("),
                    paste0("    'timepoint' =>  ", timepointVec[j], ","),
                    paste0("    'sampleDbCols' =>  array("),
                    paste0(
                        sampleCols <- paste0("'norm_counts_", sort(dfTemp2$sample.id), "_TPM'"),
                        collapse = ","
                    ),
                    ")),"
                )
            }
            scriptVec[length(scriptVec)] <- gsub(")),", ")))),", scriptVec[length(scriptVec)])
        }

        scriptVec[length(scriptVec)] <- gsub(",", ")),", scriptVec[length(scriptVec)])

        scriptVec <- c(
            scriptVec,
            "// New End: Timecourse"
        )


        return(scriptVec)
    }

    ## Create timecourse string                                                  ##
    ###############################################################################


    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
    }

    ## Colours are taken from a variable named sample.colors (set by the house templates).
    ## If no such variable exists, use count.sample.colors instead of failing.
    if (!exists("sample.colors")) {
        sample.colors <- count.sample.colors
    }

    if (sample.names[1] == "" | is.na(sample.names[1])) {
        sample.names <- gsub("norm_counts_", "", sample.order)
        sample.names <- gsub("_", " ", sample.names)
    }

    settingsPhpVec <- c(
        "<?php",
        "",
        "return array(",
        "    'lab' => array(",
        paste0("        'name' => '", obj@parameterList$labname, " DB'"),
        "    ),",
        "",
        "    /*",
        "    * Experiment settings",
        "    */",
        paste0("    'data_db_name' => '", obj@dbDetailList$primDataDB, "',"),
        "    'data_db' => array(",
        paste0("            'cat_table_name' => '", obj@parameterList$cat.ref.db.table, "'"),
        "    ),",
        "",
        paste0("    'rnaseq_db_table' => '", obj@parameterList$rnaseqdbTableName, "',"),
        paste0("    'primary_gene_symbol' => '", obj@parameterList$geneIDcolumn, "',"),
        paste0("    'ptm_display_column' => '", obj@parameterList$displayPTMcolumn, "',"),
        "",
        "    'heatmap' => array(",
        paste0("        'upper_limit' => ", upper_heatmap_limit, ","),
        paste0("        'lower_limit' => ", lower_heatmap_limit, ","),
        paste0("        'headline' => '", obj@parameterList$heamap.headline.text, "',"),
        paste0("        'pointer' => '", pointer, "'"),
        "    ),",
        ""
    )

    ## Add sample array ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    'samples' => array("
    )

    for (i in 1:length(sample.order)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            paste0("        '", sample.order[i], "' => array("),
            paste0("            'color' => '", sample.colors[i], "',"),
            paste0("            'name' => '", sample.names[i], "'"),
            "        )"
        )
        if (i < length(sample.order)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }
    settingsPhpVec <- c(
        settingsPhpVec,
        "    ), // End samples array"
    )

    ## Done adding samples ##

    ## Adding barchart parameters ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    // bar chart",
        "    'count_table' => array(",
        paste0("        'headline' => '", obj@parameterList$count.table.headline, "',"),
        paste0("        'sidelabel' => '", obj@parameterList$count.table.sidelabel, "'"),
        "    ),"
    )
    ## Done adding barchart parameters ##

    ## Adding timecourse parameters ##
    if (!is.null(timepointName)) {
        tempVec <- createTSparams(
            dfDesign = Obio@dfDesign,
            timepointName = timepointName
        )

        settingsPhpVec <- c(
            settingsPhpVec,
            tempVec
        )
    }

    ## Done adding timecourse parameters ##


    ## Adding Venn section ##
    if (heatmapSampleOrder[1] == "") {
        heatmapSampleOrder <- names(df.data)[grep("lg2_avg", names(df.data))]
    }

    heatMapString <- paste(heatmapSampleOrder, collapse = "','")
    heatMapString <- paste0("'", heatMapString, "'")

    settingsPhpVec <- c(
        settingsPhpVec,
        "    // Venn Diagram Parameters",
        "    'venn' => array(",
        paste0("        'experiments' => array(", heatMapString, "),"),
        "",
        "    'table' => array(",
        "        'col_name_start' => 11,",
        "        'low_highlight' => -1,",
        "        'high_highlight' => 1",
        "    ),",
        "",
        "    'selection' => array("
    )

    vennCols <- as.vector(NULL, mode = "character")

    ## Make sure all venn cols are numeric ##
    df.data[, vennCols] <- apply(df.data[, vennCols], 2, as.numeric)

    for (i in 1:length(venn.slider.selector.strings)) {
        vennCols <- c(
            vennCols,
            names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))]
        )
    }

    for (i in 1:length(vennCols)) {
        colMax <- ceiling(max(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))
        colMin <- floor(min(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))

        Vname <- vennCols[i]
        Vname <- substr(Vname, 11, 100)
        Vname <- gsub("^_", "", Vname)
        Vname <- gsub("_", " ", Vname)

        if (is.numeric(colMax) & is.numeric(colMin)) {
            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("        '", vennCols[i], "' => array("),
                paste0("            'name' => '", Vname, "',"),
                paste0("            'slider_min' => ", colMin, ","),
                paste0("            'slider_max' => ", colMax, ","),
                paste0("            'default_low' => ", colMin, ","),
                paste0("            'default_high' => ", colMax, ""),
                "        )"
            )
        }

        if (i < length(vennCols)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }

    settingsPhpVec <- c(
        settingsPhpVec,
        "    )", ## Done with venn array
        "    )," ## Done with venn array
    )
    ## Done adding Venn section

    ## Adding scatterplot ##
    scatterCols <- as.vector(NULL, mode = "character")
    for (i in 1:length(plot.selection.strings)) {
        scatterCols <- c(
            scatterCols,
            names(df.data)[grep(plot.selection.strings[i], names(df.data))]
        )
    }

    if (!is.null(pcaDbTable)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            paste0("'pca' => '", pcaDbTable, "',")
        )
    }

    if (length(scatterCols) > 0) {
        if (is.null(defaultXcolName)) {
            defaultXcolName <- scatterCols[1]
        }

        if (is.null(defaultYcolName)) {
            defaultXcolName <- scatterCols[2]
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            "    'scatterplot' => array(",
            paste0("        'default-x' => '", defaultXcolName, "',"),
            paste0("        'default-y' => '", defaultYcolName, "',"),
            "        'selection' => array("
        )

        for (i in 1:length(scatterCols)) {
            Sname <- scatterCols[i]
            Sname <- substr(Sname, 11, 100)
            Sname <- gsub("^_", "", Sname)
            Sname <- gsub("_", " ", Sname)

            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("            '", scatterCols[i], "' => array("),
                paste0("                'name' => '", Sname, "'"),
                "            )"
            )

            if (i < length(scatterCols)) {
                settingsPhpVec[length(settingsPhpVec)] <- paste0(
                    settingsPhpVec[length(settingsPhpVec)], ","
                )
            }
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "        )", # close scatterplot selection array
            "    )", # close scatterplot  array
            "//End scatterplot" # close scatterplot  array
        )
    }

    ## Done adding scatterplot ##

    ## End of file ##
    settingsPhpVec <- c(
        settingsPhpVec,
        ");"
    )

    ###########################################################################
    ## Create settings.php file                                              ##
    setwd(webSiteDir)
    if (!dir.exists(project_id)) {
        dir.create(project_id)
    }


    if (substr(webSiteDir, nchar(webSiteDir), nchar(webSiteDir)) != "/") {
        webSiteDir <- paste0(
            webSiteDir,
            "/"
        )
    }

    FN <- paste0(
        webSiteDir,
        project_id,
        "/settings.php"
    )

    sink(FN)
    for (i in 1:length(settingsPhpVec)) {
        cat(settingsPhpVec[i])
        cat("\n")
    }
    sink()

    ## Done creating settings.php file                                       ##
    ###########################################################################
}

## End: createSettingsFile()                                                 ##
###############################################################################
