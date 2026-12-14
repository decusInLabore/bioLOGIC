# bioLOGIC 0.1.0 (December 2026)

Review and documentation release. Function names, arguments, defaults and
return values are unchanged; every call that completed before gives the same
result. Verified with an equivalence harness on the RN19010 project (the four
downloads of the report's data-access block, read-only) and fixture calls of
all other functions (see `dev/REVIEW_2026-12.md`).

## Documentation and packaging

* All exported functions are documented (`?import.db.table.from.db` etc.),
  with a package help page (`?bioLOGIC`), a vignette and a README that start
  with the report's data-download workflow.
* `R/biologicPackageFunctions.r` is split into topic files and formatted with
  styler; the code is otherwise unchanged except as listed below.
* DESCRIPTION: real title, author and description; `License: MIT + file
  LICENSE` (full text in `LICENSE.md`); DBI and RMySQL under Imports so that
  `devtools::install_github()` installs them; the analyst-only packages under
  Suggests.
* `.Rhistory` removed from the repository.

## Speed

* `datatable.to.website.ptm()`: vectorised (same code as in
  biologicSeqTools2 0.1.0); identical results.
* `upload.datatable.to.database()`: chunks are taken by row index instead of
  copying the remaining table after every chunk.

## Crash and hang fixes (calls that used to fail now complete or stop with a clear error)

* `import.db.table.from.db()`: a table with duplicated rows was downloaded
  forever (`SELECT DISTINCT` never reaches `COUNT(*)`); the function now stops
  after 10 attempts with an informative error. The `warn` option is restored
  also when the function stops.
* `upload.datatable.to.database()`:
  * the upload connections now use `port`; before, they went to port 3306 and
    failed on servers listening on another port (the Crick server uses 6008);
  * a chunk that keeps failing is retried 10 times with a growing pause
    instead of forever;
  * `startOnlyWithConnectionCount1 = TRUE` no longer stops with an "unused
    argument" error (and no open connection of the user counts as 0);
  * a first `db.col.parameter.list` element that matches no column no longer
    stops the function after the upload.
* `upload.pca.table.to.db()`: uses `password` when no variable `db.pwd` exists
  (it stopped with `object 'db.pwd' not found`); `dbWriteTable()` is called as
  `DBI::dbWriteTable()`.
* `createSettingsFile()`: uses `count.sample.colors` when no variable
  `sample.colors` exists (it stopped with an error).
* Internal `make.hm()`: `RColorBrewer::brewer.pal()`, so RColorBrewer no longer
  has to be attached; internal `killDbConnections()`: `DBI::dbListConnections()`.

## Known issues kept (changing them would change output)

* `createAndFormatExcelOutputFiles()` writes the full result table into the
  `.metacore.input.file.xlsx` workbook (the MetaCore table is in the `.txt`).
* `createSettingsFile()` with `defaultYcolName = NULL` overwrites
  `defaultXcolName` and leaves `default-y` empty, and changes the working
  directory to `webSiteDir`.
* `upload.pca.table.to.db()` prefers a variable `db.pwd` over `password` for
  the connection that writes the table, and does not close its connections.
