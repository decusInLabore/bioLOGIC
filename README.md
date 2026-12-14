# bioLOGIC

Download the data of a Crick BABS analysis project from the bioLOGIC database
into R, and (for analysts) prepare and upload the tables of a bioLOGIC website.

The package is standalone. It does not depend on
[biologicSeqTools2](https://github.com/decusInLabore/biologicSeqTools2), which
holds the full analysis workflow.

## Installation

```r
# install.packages("devtools")
devtools::install_github("decusinlabore/bioLOGIC")
```

DBI and RMySQL are installed with the package. On Linux, RMySQL needs the
MySQL/MariaDB client library (`libmariadb-dev` or `libmysqlclient-dev`).

## Download a project's data

The data-access chapter of each project report lists the access values issued
for the project and the names of its tables. Paste them in and download:

```r
library(bioLOGIC)

## Access values from the project report
username <- "<user>"
pass     <- "<password>"
host     <- "<host>"
db       <- "<database>"
port     <- 6008

## Tables of the project
designTB <- "RN19010_designTable"
mainTB   <- "RN19010_bulk_rna_seq_table"
countTB  <- "RN19010_count_table"
pcaTB    <- "RN19010_PCA"

dfDesign   <- import.db.table.from.db(dbname = db, dbtable = designTB,
                                      host = host, user = username, password = pass, port = port)
dfMainData <- import.db.table.from.db(dbname = db, dbtable = mainTB,
                                      host = host, user = username, password = pass, port = port)
dfCounts   <- import.db.table.from.db(dbname = db, dbtable = countTB,
                                      host = host, user = username, password = pass, port = port)
dfPCA      <- import.db.table.from.db(dbname = db, dbtable = pcaTB,
                                      host = host, user = username, password = pass, port = port)

## Expression of one gene across the samples
gene <- "Cyp1a1"
cols <- paste0("norm_counts_", dfDesign$sample_id)
setNames(as.numeric(dfMainData[dfMainData$mgi_symbol == gene, cols]), dfDesign$sample_id)
```

The main table uses the column names of the bioLOGIC viewer:
`contrast_<n>_<quantity>_<comparison>` with the quantities `logFC`, `stat`,
`padj`, `lg10p` and `lg2BaseMean`, and `norm_counts_<sample>` for the
normalised counts.

## Functions

| Function | Purpose |
|---|---|
| `import.db.table.from.db()` | Download a complete database table into a data.frame |
| `retrieve.gene.category.from.db()` | Genes of one gene category from the reference database |
| `datatable.to.website.ptm()` | Add heatmap clustering and website columns to a results table |
| `upload.datatable.to.database()` | Upload a table in chunks and set the MySQL column types |
| `upload.pca.table.to.db()` | Upload the sample PCA table for the website |
| `createSettingsFile()` | Write the website's `settings.php` |
| `createAndFormatExcelOutputFiles()` | Write the result table as text and Excel files |

See `vignette("bioLOGIC")` and the help page of each function.

## Development notes

The December 2026 review (code split into topic files, documentation, a
vectorised `datatable.to.website.ptm()`, and crash fixes) did not change the
results of any call that completed before. See `NEWS.md` and
`dev/REVIEW_2026-12.md`.
