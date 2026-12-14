#' bioLOGIC: download and upload bioLOGIC project data
#'
#' The package connects R to the bioLOGIC MySQL database of the Crick BABS
#' analysis projects. It is standalone: it does not depend on
#' biologicSeqTools2, which holds the full analysis workflow.
#'
#' @section Downloading project data (report readers):
#' The data-access chapter of each project report lists the access values
#' issued for the project (user, password, host, database, port) and the
#' names of its tables. [import.db.table.from.db()] downloads one table into a
#' data.frame:
#' * `<project>_designTable`: samples, groups and comparisons;
#' * `<project>_bulk_rna_seq_table`: one row per gene with every statistic of
#'   every comparison and the normalised counts;
#' * `<project>_count_table`: raw counts;
#' * `<project>_PCA`: principal component scores per sample.
#'
#' [retrieve.gene.category.from.db()] returns the genes of one gene category.
#'
#' @section Building a bioLOGIC website (analysts):
#' [datatable.to.website.ptm()] adds heatmap clustering and the website
#' columns to a results table; [upload.datatable.to.database()] and
#' [upload.pca.table.to.db()] upload the tables; [createSettingsFile()] writes
#' the website's `settings.php`; [createAndFormatExcelOutputFiles()] writes
#' the result table as text and Excel files.
#'
#' @section Required packages:
#' DBI and RMySQL are installed with the package. openxlsx (Excel output),
#' gplots and RColorBrewer (heatmap clustering) and scales (PCA colours) are
#' only needed by the analyst functions and are listed under Suggests.
#'
#' @section Global variables used by some functions:
#' [createSettingsFile()] reads `sample.colors`, `Obio` and `database.table`
#' and [upload.pca.table.to.db()] reads `db.pwd` from the calling environment
#' chain (usually the global environment set up by the house templates). The
#' help page of each function lists the variables it reads.
#'
#' @keywords internal
"_PACKAGE"
