#' Write the result table and the MetaCore input file as text and Excel files
#'
#' @description
#' Writes the per-gene result table of a bioLOGIC analysis object to a
#' tab-separated text file and an Excel workbook, and writes a reduced table
#' (log fold changes and adjusted p-values) as MetaCore input.
#'
#' @param obj A bioLOGIC analysis object (S4) with the slots
#'   `databaseTable` (data.frame, one row per gene), `dfDesign` (design
#'   data.frame; its `comp_*` columns give the number of comparisons) and
#'   `parameterList` with the elements `geneIDcolumn`,
#'   `primaryAlignmentGeneID`, `outputDir` (with trailing `/`) and
#'   `project_id`.
#' @param metaCoreCountFilter Numeric. Rows with `count_cut_off` of at least
#'   this value go into the MetaCore table. Default 1.
#' @param customOutputCols Character vector of columns for the result table,
#'   replacing the default selection. Default `NULL`.
#' @param addedOutputCols Character vector of columns appended to the
#'   selection. Default `NULL`.
#'
#' @return The message string
#'   `"Excel output files create and depoisted in project/outputs folder"`,
#'   invisibly (it is also printed).
#'
#' @details
#' **Result table.** Default columns: gene ID column, primary alignment gene
#' ID, `gene_description`, `gene_type`, all `contrast_*`, `norm_counts_*` and
#' `raw_counts_*` columns, `count_cut_off` and `CoVar`. Columns missing from
#' `databaseTable` are skipped; duplicated rows are removed. In the column
#' names `norm_counts_` and `contrast_<i>_` (for `i` in 1 to the number of
#' `comp_*` design columns) are removed. Written to
#' `<outputDir><project_id>.result.table.txt` and `.result.table.xlsx` (sheet
#' `<project_id>_full_DGE_result_list`, first row frozen, white-on-black
#' header).
#'
#' **MetaCore table.** Rows with `count_cut_off >= metaCoreCountFilter`; the
#' gene ID column plus the `contrast_*` columns without `stat` and `lg10p`;
#' duplicated rows removed; `contrast_<i>_` removed from the names. Written to
#' `<outputDir><project_id>.metacore.input.file.txt`.
#'
#' @note
#' * The file `.metacore.input.file.xlsx` (sheet
#'   `<project_id>_metacore_input_file`) contains the full *result* table, not
#'   the MetaCore table; the MetaCore table is in the `.txt` file. This is the
#'   long-standing behaviour and is kept.
#' * If no `contrast_*` column contains `stat` (or `lg10p`), the MetaCore
#'   table keeps no contrast columns (an empty negative index removes all).
#' * Excel limits sheet names to 31 characters, so `project_id` can have at
#'   most 10 characters (`_full_DGE_result_list` has 21).
#'
#' @section Side effects:
#'   Writes four files into `outputDir`, overwriting existing ones.
#'
#' @examples
#' \dontrun{
#' createAndFormatExcelOutputFiles(Obio, metaCoreCountFilter = 1)
#' }
#' @family output functions
#' @export
createAndFormatExcelOutputFiles <- function(
  obj,
  metaCoreCountFilter = 1,
  customOutputCols = NULL,
  addedOutputCols = NULL
) {
    ###############################################################################
    ## Create Excel output table                                                 ##
    if (length(customOutputCols) > 0) {
        outCols <- customOutputCols
    } else {
        outCols <- c(
            obj@parameterList$geneIDcolumn,
            obj@parameterList$primaryAlignmentGeneID,
            "gene_description",
            "gene_type",
            names(obj@databaseTable)[grep("contrast_", names(obj@databaseTable))],
            names(obj@databaseTable)[grep("norm_counts_", names(obj@databaseTable))],
            names(obj@databaseTable)[grep("raw_counts_", names(obj@databaseTable))],
            "count_cut_off",
            "CoVar"
        )
    }

    if (length(addedOutputCols) > 0) {
        outCols <- c(
            outCols,
            addedOutputCols
        )
    }

    outCols <- outCols[outCols %in% names(obj@databaseTable)]

    dfOutput <- unique(obj@databaseTable[, outCols])

    ## Rename columns ##
    names(dfOutput) <- gsub("norm_counts_", "", names(dfOutput))
    comparisons <- names(obj@dfDesign)[grep("comp_", names(obj@dfDesign))]

    for (i in 1:length(comparisons)) {
        names(dfOutput) <- gsub(
            paste0("contrast_", i, "_"),
            "",
            names(dfOutput)
        )
    }


    outPutFN <- paste0(obj@parameterList$outputDir, obj@parameterList$project_id, ".result.table.txt")

    write.table(
        dfOutput,
        outPutFN,
        row.names = FALSE,
        sep = "\t"
    )

    ## Create Excel file ##
    # library(openxlsx)

    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, paste0(obj@parameterList$project_id, "_full_DGE_result_list"))
    openxlsx::freezePane(wb, paste0(obj@parameterList$project_id, "_full_DGE_result_list"), firstActiveRow = 2)

    ## Filter is inactivated, as it does not appear to be compatible with the current version of Excel
    # addFilter(wb, 1, row = 1, cols = 1:ncol(dfOutput))

    ## Style headers ##
    hs1 <- openxlsx::createStyle(
        fontColour = "#ffffff",
        fgFill = "#000000",
        halign = "CENTER",
        textDecoration = "Bold"
    )

    openxlsx::writeData(wb, 1, dfOutput, startRow = 1, startCol = 1, headerStyle = hs1)

    openxlsx::saveWorkbook(
        wb,
        gsub(".txt", ".xlsx", outPutFN),
        overwrite = TRUE
    )

    ## Done creating Excel output table                                          ##
    ###############################################################################

    ###############################################################################
    ## Create metacore table                                                     ##

    ## Apply minimal filtering ##
    df.metacore <- obj@databaseTable[obj@databaseTable$count_cut_off >= metaCoreCountFilter, ]

    ## select padj and logFC columns only ##
    sel.vec <- names(df.metacore)[grep("contrast_", names(df.metacore))]
    sel.vec <- sel.vec[-grep("stat", sel.vec)]
    sel.vec <- sel.vec[-grep("lg10p", sel.vec)]
    ## Remove contrast_x_ prefix > remove front 11 characters
    sel.vec <- append(obj@parameterList$geneIDcolumn, sel.vec)
    df.metacore <- unique(df.metacore[, sel.vec])

    ## Remove contrast_x_ tag from column labels ##
    comparisons <- names(obj@dfDesign)[grep("comp_", names(obj@dfDesign))]
    for (i in 1:length(comparisons)) {
        names(df.metacore) <- gsub(
            paste0("contrast_", i, "_"),
            "",
            names(df.metacore)
        )
    }

    outPutFN <- paste0(obj@parameterList$outputDir, obj@parameterList$project_id, ".metacore.input.file.txt")

    write.table(
        df.metacore,
        outPutFN,
        row.names = FALSE,
        sep = "\t"
    )

    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, paste0(obj@parameterList$project_id, "_metacore_input_file"))

    ## Style headers ##
    hs1 <- openxlsx::createStyle(
        fgFill = "#4F81BD",
        halign = "CENTER",
        textDecoration = "Bold",
        border = "Bottom",
        fontColour = "white"
    )

    openxlsx::writeData(wb, 1, dfOutput, startRow = 1, startCol = 1, headerStyle = hs1)

    openxlsx::saveWorkbook(
        wb,
        gsub(".txt", ".xlsx", outPutFN),
        overwrite = TRUE
    )


    ## Done creating Metacore input file                                         ##
    ###############################################################################

    ###############################################################################
    ## Metacore analysis                                                         ##

    ## Open file in excel and save as metacore.input.file.xls (2003)
    # print("Perform enrichment analysis by subsetting data to logFC cut off: 1, padj 0.05")
    ## Select Workflows & Reports
    ## Select Enrichment analysis
    ## Set threshold: Threshold 1 p-value 0.05 direction both
    ## Run analysis
    ## If necessary, repeat with lower theshold
    ## If successful hit Get report button and safe as
    # print(paste0(project.code, ".metacore.results.enrichment.analysis.xls"))

    ## Next do transcription factor target analysis ##
    ## Select One-click Analysis > Transcription Factors
    ## Set FDR threshold to 0.05
    # print(paste0("Export result table as: ", project.code, ".metacore.TF.analysis.", "logFC_nonAligned_vs_aligned"))

    ## Save results as p111.metacore.result.

    ## For selected TF targets, export MC results an curate into project category ##
    ## Select transcription factor of interest (Object name)
    ## Limit selection: Direction: Outgoing Effect Activation Mechanism influence on expression and transcription
    ## regulation >> Aplly >> Build Network
    ## Select additional options
    ## Pre filters Interaction types transcription regulation
    ## Additional options Directions: Downstream
    ## Hit build network
    ## Select all >> File >> Export >> safe as [TFname.mc.targets.xls]


    ## End Module add metacore results                                           ##
    ###############################################################################
    print("Excel output files create and depoisted in project/outputs folder")
}

## End: (7c) Create Excel output tables                                      ##
###############################################################################
