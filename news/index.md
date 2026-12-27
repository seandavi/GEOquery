# Changelog

## GEOquery 2.83.2

### Bug fixes

- [`getRNASeqQuantGenomeInfo()`](http://seandavi.github.io/GEOquery/reference/getRNASeqQuantGenomeInfo.md)
  returns the genome build and species again, and
  [`getRNASeqData()`](http://seandavi.github.io/GEOquery/reference/getRNASeqData.md)
  records them in `metadata()$genomeInfo`. Both had been `NULL` since
  NCBI changed the GEO download page to link to its FTP site.

## GEOquery 2.83.1

### New features

- Objects built from a GSE Series Matrix file now record where the data
  came from: source URL, whether it was downloaded, copied from the
  cache or already on disk, file size, md5, the series’ last update
  date, retrieval time and GEOquery version. Read it with the new
  [`geoMetadata()`](http://seandavi.github.io/GEOquery/reference/geoMetadata.md)
  accessor, which works on both `SummarizedExperiment` and
  `ExpressionSet` results. This replaces the proposed JSON fetch
  receipt; thanks to [@SproutSeeds](https://github.com/SproutSeeds),
  whose work on [\#231](https://github.com/seandavi/GEOquery/issues/231)
  shaped the design
  ([\#224](https://github.com/seandavi/GEOquery/issues/224),
  [\#221](https://github.com/seandavi/GEOquery/issues/221), ADR-0009).

### Bug fixes

- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  on a Series Matrix file no longer drops the last `!Series_` header
  field (often `relation`) from `experimentData()@other`.

- [`getGEOSuppFiles()`](http://seandavi.github.io/GEOquery/reference/getGEOSuppFiles.md)
  and
  [`getGEOSuppFileURL()`](http://seandavi.github.io/GEOquery/reference/getGEOSuppFileURL.md)
  now find supplementary files for platforms (GPL). The URL used
  `/geo/platform/` instead of NCBI’s `/geo/platforms/` directory and
  returned 404
  ([\#241](https://github.com/seandavi/GEOquery/issues/241),
  [@chenyangsu](https://github.com/chenyangsu)).

## GEOquery 2.82.0

Summary of changes since 2.80.0 (Bioconductor 3.23). Entries for each
2.81.x development version below have the details.

### Breaking changes

- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  returns `SummarizedExperiment` objects by default for GSE Series
  Matrix records (previously `ExpressionSet`). Pass
  `returnType = "ExpressionSet"` for the old behavior, or convert
  existing results with
  [`as_SummarizedExperiment()`](http://seandavi.github.io/GEOquery/reference/as_SummarizedExperiment.md).
  SOFT-format results (`GSE`, `GSM`, `GPL`, `GDS` objects) are unchanged
  ([\#168](https://github.com/seandavi/GEOquery/issues/168)).

### New features

- **Single-cell data.**
  [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  and
  [`readGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/readGEOSingleCell.md)
  load GEO single-cell supplementary files (10x Matrix Market, 10x HDF5,
  AnnData `.h5ad`, and `.rds` Seurat/`SingleCellExperiment` objects)
  into `SingleCellExperiment`, or Seurat with `as = "Seurat"`. They work
  from a GSE or a GSM, find files at the series or sample level, combine
  samples with `by = "sample"`, `"platform"` or `"all"`, and attach each
  sample’s GEO metadata to `colData`.
  [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md)
  and
  [`geoSingleCellUnits()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellUnits.md)
  show what a study contains before downloading
  ([\#158](https://github.com/seandavi/GEOquery/issues/158),
  [\#190](https://github.com/seandavi/GEOquery/issues/190),
  [\#195](https://github.com/seandavi/GEOquery/issues/195)-#197,
  [\#210](https://github.com/seandavi/GEOquery/issues/210)).
- **Raw sequencing data.**
  [`geoToSRA()`](http://seandavi.github.io/GEOquery/reference/geoToSRA.md)
  maps a GSE or GSM to its SRA study, experiment, run and sample
  accessions ([\#219](https://github.com/seandavi/GEOquery/issues/219)).
- **Private records.**
  [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  and
  [`getGEOfile()`](http://seandavi.github.io/GEOquery/reference/getGEOfile.md)
  take a reviewer access `token` for embargoed GEO records
  ([\#154](https://github.com/seandavi/GEOquery/issues/154)).
- **Persistent cache.** `options(GEOquery.cache = TRUE)` caches
  downloads across sessions with BiocFileCache;
  [`geoCache()`](http://seandavi.github.io/GEOquery/reference/geoCache.md)
  and
  [`clearGEOCache()`](http://seandavi.github.io/GEOquery/reference/clearGEOCache.md)
  manage it. Off by default
  ([\#171](https://github.com/seandavi/GEOquery/issues/171)).
- **Faster search.**
  [`searchGEO()`](http://seandavi.github.io/GEOquery/reference/searchGEO.md)
  uses NCBI’s batched JSON esummary and returns stable, structured
  columns ([\#223](https://github.com/seandavi/GEOquery/issues/223)).
- **Sturdier downloads.** Files stream to disk, retry transient HTTP and
  connection failures, and respect `options(GEOquery.download.timeout)`
  (default 300 s)
  ([\#147](https://github.com/seandavi/GEOquery/issues/147),
  [\#173](https://github.com/seandavi/GEOquery/issues/173)).
- **Typed errors.** Failures raise `geoquery_error` subclasses
  (`geoquery_download_error`, `geoquery_private_accession`,
  `geoquery_parse_error`, `geoquery_bad_accession`,
  `geoquery_ncbi_challenge`), so they can be handled with
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html)
  ([\#170](https://github.com/seandavi/GEOquery/issues/170),
  [\#230](https://github.com/seandavi/GEOquery/issues/230)).
- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  gains `encoding` for non-UTF-8 records
  ([\#148](https://github.com/seandavi/GEOquery/issues/148)), and
  [`getGEOSuppFiles()`](http://seandavi.github.io/GEOquery/reference/getGEOSuppFiles.md)
  gains `quiet`
  ([\#68](https://github.com/seandavi/GEOquery/issues/68)).

### Deprecated

- [`GDS2MA()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  is deprecated in favor of
  [`GDS2eSet()`](http://seandavi.github.io/GEOquery/reference/coercion.md).
  `limma` moves to `Suggests`
  ([\#217](https://github.com/seandavi/GEOquery/issues/217)).

### Bug fixes

- [`getRNASeqData()`](http://seandavi.github.io/GEOquery/reference/getRNASeqData.md)
  works again for human series: NCBI now blocks the shared gene
  annotation download with a reCAPTCHA page, so the annotation is read
  from the GEO FTP mirror. Mouse series still get a clear
  `geoquery_ncbi_challenge` error
  ([\#230](https://github.com/seandavi/GEOquery/issues/230),
  [\#235](https://github.com/seandavi/GEOquery/issues/235)).
- Series Matrix records with duplicate feature IDs (e.g. GSE136400) no
  longer fail ([\#98](https://github.com/seandavi/GEOquery/issues/98)).
- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  reports private or not-yet-public accessions clearly instead of
  mis-parsing them
  ([\#58](https://github.com/seandavi/GEOquery/issues/58)).
- `getGEO(parseCharacteristics = FALSE)` now skips characteristics
  parsing ([\#60](https://github.com/seandavi/GEOquery/issues/60)).
- Malformed sample lines in Series Matrix files (e.g. GSE425) parse
  correctly ([\#162](https://github.com/seandavi/GEOquery/issues/162)).
- [`GDS2eSet()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  handles `NA` IDs (e.g. GDS3666)
  ([\#21](https://github.com/seandavi/GEOquery/issues/21)).
- Supplementary-file URLs are no longer mangled
  ([\#131](https://github.com/seandavi/GEOquery/issues/131)).
- [`getGSEDataTables()`](http://seandavi.github.io/GEOquery/reference/getGSEDataTables.md)
  always returns a list
  ([\#80](https://github.com/seandavi/GEOquery/issues/80)), and
  metadata-only SOFT files parse
  ([\#14](https://github.com/seandavi/GEOquery/issues/14)).
- Printing `GSM`, `GPL` and `GDS` objects shows the data table again
  ([\#215](https://github.com/seandavi/GEOquery/issues/215)).

### Documentation

- Six vignettes, available offline: *Getting started*, *Understanding
  GEO data formats*, *Finding and downloading data*, *RNA-seq
  quantifications*, *Single-cell data from GEO*, and *From GEO to
  downstream analysis*.

## GEOquery 2.81.36

### Documentation

- Added the 2.82.0 release summary above. The package `Description` now
  says Series Matrix files parse to `SummarizedExperiment` by default,
  matching
  [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md).

## GEOquery 2.81.35

### Bug fixes

- [`getRNASeqData()`](http://seandavi.github.io/GEOquery/reference/getRNASeqData.md)
  works again for human series. NCBI blocks the shared gene annotation
  table on its web download endpoint with a reCAPTCHA page, so the
  annotation is now read from the GEO FTP mirror
  (`geo/rnaseq_counts/annot/`) instead. Mouse annotation is not on the
  mirror yet, so mouse series still get the clear
  `geoquery_ncbi_challenge` error
  ([\#230](https://github.com/seandavi/GEOquery/issues/230),
  [\#235](https://github.com/seandavi/GEOquery/issues/235)).

## GEOquery 2.81.34

### Bug fixes

- `R CMD check` no longer depends on NCBI E-utilities being healthy. The
  [`searchFieldsGEO()`](http://seandavi.github.io/GEOquery/reference/searchFieldsGEO.md)
  and
  [`hasRNASeqQuantifications()`](http://seandavi.github.io/GEOquery/reference/hasRNASeqQuantifications.md)
  examples are now in `\donttest{}`, and the live
  [`searchFieldsGEO()`](http://seandavi.github.io/GEOquery/reference/searchFieldsGEO.md)
  test is gated with `skip_if_no_integration()` like the rest of the
  network suite. A new offline test checks how
  [`searchFieldsGEO()`](http://seandavi.github.io/GEOquery/reference/searchFieldsGEO.md)
  reshapes a canned EInfo result. On the Bioconductor 3.24 `taishan`
  builder, EInfo returned an HTML error page instead of XML, and the
  example and the test both failed with
  `Opening and ending tag mismatch: br line 196 and p`.
- NCBI’s reCAPTCHA bot-check page (served as HTTP 200 HTML) is now
  detected and reported as a `geoquery_ncbi_challenge` error (a subclass
  of `geoquery_download_error`) that names the blocked URL and points to
  [\#230](https://github.com/seandavi/GEOquery/issues/230). It is caught
  in `downloadFile()`, the RNA-seq raw-counts and annotation readers,
  and the GEO download listing page, and the page is never cached.
  Before this,
  [`getRNASeqData()`](http://seandavi.github.io/GEOquery/reference/getRNASeqData.md)
  failed with `invalid 'row.names' length` because the shared
  `Human.GRCh38.p13.annot.tsv.gz` annotation URL, which has no `acc=`,
  is still blocked. The RNA-seq readers now fetch through
  `downloadFile()`, so they also get its retries. This makes the failure
  clear; it does not fix the NCBI block
  ([\#230](https://github.com/seandavi/GEOquery/issues/230) stays open).
- `test_geo_rnaseq.R` no longer calls NCBI at file load. A top-level
  [`getGSEDownloadPageURLs()`](http://seandavi.github.io/GEOquery/reference/getGSEDownloadPageURLs.md)
  call ran on every `R CMD check`, outside any skip; it now runs inside
  the gated tests.

## GEOquery 2.81.33

### Bug fixes

- [`getRNASeqQuantGenomeInfo()`](http://seandavi.github.io/GEOquery/reference/getRNASeqQuantGenomeInfo.md)
  and
  [`getRNASeqQuantResults()`](http://seandavi.github.io/GEOquery/reference/getRNASeqQuantResults.md)
  now fail with a clear message naming the missing file and the GEO
  download page to check, when that page does not list the expected
  RNA-seq quantification files. Previously a missing gene annotation
  table produced a silent `NULL` genome info, or an empty URL handed to
  [`readr::read_tsv()`](https://readr.tidyverse.org/reference/read_delim.html),
  so the failure surfaced far from its cause
  ([\#229](https://github.com/seandavi/GEOquery/issues/229)).

## GEOquery 2.81.32

### Bug fixes

- Downloads now retry when the connection itself fails, not only when
  the server returns a retryable status. NCBI refuses connections under
  load, which surfaces as a curl transport error with no HTTP response —
  a case `httr2` does not retry unless asked. This was the cause of
  intermittent `Couldn't connect to server [www.ncbi.nlm.nih.gov]`
  failures that aborted after ~65ms with no second attempt.

### New features

- [`geoToSRA()`](http://seandavi.github.io/GEOquery/reference/geoToSRA.md)
  resolves a GEO Series or Sample (`GSE`/`GSM`) to its underlying
  Sequence Read Archive accessions — returning a tidy `data.frame` of
  `geo_accession`, `srp`, `srx`, `srr`, `srs`
  (study/experiment/run/sample) by cross-referencing NCBI Entrez (`gds`
  → `sra`). This is the accession-linking bridge to raw sequencing data;
  it downloads no sequence files. See ADR-0008
  ([\#219](https://github.com/seandavi/GEOquery/issues/219)).
- [`searchGEO()`](http://seandavi.github.io/GEOquery/reference/searchGEO.md)
  now uses a batched **JSON** esummary backend
  (`esummary db=gds&retmode=json&version=2.0`) instead of fetching and
  string-parsing one text record at a time. This is faster on large
  result sets and returns structured, stably-named columns: `Accession`,
  `Title`, `Summary`, `Organism`, `Type`, `GPL`, `n_samples`, `PDAT`,
  `suppFile`, `FTPLink`, `SeriesTitle`, `entryType`, and `ID`. Adds a
  lightweight `jsonlite` dependency
  ([\#223](https://github.com/seandavi/GEOquery/issues/223)).

### Internal

- Downloaded and cached files can now be integrity-checked against an
  expected MD5. `downloadFile()` gains an opt-in `md5=` argument; a
  mismatch emits a structured `geoquery_checksum_mismatch` warning
  (advisory, not an error) and the corrupt file is not cached.
  Foundational for the raw-file resolver and fetch receipt
  ([\#222](https://github.com/seandavi/GEOquery/issues/222)).

## GEOquery 2.81.31 (2026-07-18)

### Deprecated

- [`GDS2MA()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  is deprecated and now warns; it will be removed in a future release.
  Its `limma::MAList` return type is superseded by
  [`GDS2eSet()`](http://seandavi.github.io/GEOquery/reference/coercion.md)’s
  `ExpressionSet` (coercible to `SummarizedExperiment` and other
  downstream structures). `limma` moves from `Imports` to `Suggests`
  accordingly, so it is no longer installed with GEOquery;
  [`GDS2MA()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  errors with a clear message if `limma` is absent
  ([\#217](https://github.com/seandavi/GEOquery/issues/217)).

## GEOquery 2.81.30 (2026-07-18)

### Internal

- Dropped the `rvest` and `stringr` dependencies (no user-facing
  change). GEO download-page link parsing now uses `xml2` (already a
  dependency) and the remaining string helpers use base R; the extracted
  `.extractGeoDownloadLinks()` is covered by a new offline test
  ([\#216](https://github.com/seandavi/GEOquery/issues/216)).

## GEOquery 2.81.29 (2026-07-18)

### Bug fixes

- Printing a `GSM`, `GPL`, or `GDS` object now shows the leading rows of
  its data table again. A corrupted definition of the internal
  [`printHead()`](https://rdrr.io/pkg/limma/man/printHead.html) helper
  had made it return a function instead of printing, so the “Data Table”
  preview in the [`show()`](https://rdrr.io/r/methods/show.html) method
  was broken ([\#215](https://github.com/seandavi/GEOquery/issues/215)).

## GEOquery 2.81.28 (2026-07-17)

### Documentation

- Restructured the vignettes into a coherent six-document set, all
  installed with the package: *Getting started*, *Understanding GEO data
  formats*, *Finding and downloading data* (new — covers
  [`searchGEO()`](http://seandavi.github.io/GEOquery/reference/searchGEO.md),
  download control, persistent caching/reproducibility, and
  reviewer-token access), *RNA-seq quantifications*, *Single-cell data
  from GEO*, and *From GEO to downstream analysis*. The in-depth
  articles are now built as vignettes (previously website-only) so they
  are available offline and on the Bioconductor landing page. Vignette
  code is precompiled from `*.qmd.orig` sources (see
  `dev/precompute-vignettes.R`) so it shows real GEO output while
  package/CI builds make no network calls.

## GEOquery 2.81.27 (2026-07-17)

### New features

- [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  now attaches each sample’s GEO metadata — the parsed
  `characteristics_*` fields (age, sex, genotype, tissue, treatment, …),
  `title`, and source name — to the returned object’s `colData`,
  broadcast across that sample’s cells, controlled by a new
  `addSampleMeta` argument (default `TRUE`). The columns are prefixed
  `sample.` to avoid clashing with the importer’s own `colData`, and
  they survive combining across samples (`by = "platform"` /
  `by = "all"`), which now reconciles differing `colData` columns
  (union, NA-filled). The metadata comes from the Series Matrix pData (a
  GSE) or the GSM SOFT record (a lone GSM); whole-study files with no
  GSM get nothing. Previously the single-cell matrices carried no
  phenotype information at all
  ([\#210](https://github.com/seandavi/GEOquery/issues/210), split from
  [\#158](https://github.com/seandavi/GEOquery/issues/158)).

## GEOquery 2.81.26 (2026-07-17)

### New features

- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  and
  [`getGEOfile()`](http://seandavi.github.io/GEOquery/reference/getGEOfile.md)
  gain a `token` argument for fetching **private/embargoed** GEO records
  with an NCBI GEO reviewer access token (obtained from the “Reviewer
  access” link on the private GSE’s page). Because private records are
  not published to the GEO FTP tree, a token forces the SOFT (`acc.cgi`)
  download path and appends the token to the request; for a GSE this
  returns a `GSE` S4 object (as with `GSEMatrix = FALSE`) rather than a
  `SummarizedExperiment`. See ADR-0007
  ([\#154](https://github.com/seandavi/GEOquery/issues/154)).

## GEOquery 2.81.25 (2026-07-17)

### Bug fixes

- Series Matrix records whose `ID_REF` repeats a feature identifier
  (common when the IDs are gene symbols, e.g. GSE136400 with `CXXC1`
  twice) no longer fail with
  `duplicate row.names: ... AnnotatedDataFrame 'initialize' could not update varMetadata`.
  Duplicate feature IDs are now made unique with
  [`make.unique()`](https://rdrr.io/r/base/make.unique.html), mirroring
  the existing guard in
  [`GDS2eSet()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  ([\#98](https://github.com/seandavi/GEOquery/issues/98)).
- `getGEO(filename=)` on a metadata-only SOFT file — such as the
  truncated output of `getGEOfile(amount = "quick")` or `"brief"`, which
  contains no `^SAMPLE`/`^PLATFORM` entities — now returns a `GSE`
  object with empty sample/platform lists instead of erroring with
  `invalid 'n' argument` / `NA/NaN argument`
  ([\#14](https://github.com/seandavi/GEOquery/issues/14)).
- [`getGSEDataTables()`](http://seandavi.github.io/GEOquery/reference/getGSEDataTables.md)
  now always returns a list of data.frames, including when a Series
  carries exactly one `<Data-Table>` (previously a single-table Series
  such as GSE98638 was mis-simplified into a character matrix). This
  makes series-level annotation tables — e.g. a single-cell study’s
  per-cell “Listing of Individual Cells” table — reliably accessible
  ([\#80](https://github.com/seandavi/GEOquery/issues/80)).

### New features

- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  gains an `encoding` argument (`"unknown"` (default), `"UTF-8"`, or
  `"Latin-1"`) for the occasional non-UTF-8 GEO record. It sets the
  character encoding used by the underlying
  [`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html)
  reads for the duration of the call; the same override is available
  globally via `options(GEOquery.encoding = ...)`
  ([\#148](https://github.com/seandavi/GEOquery/issues/148)).

## GEOquery 2.81.24 (2026-07-17)

### Bug fixes

- [`extractFilenameFromDownloadURL()`](http://seandavi.github.io/GEOquery/reference/extractFilenameFromDownloadURL.md)
  — and therefore
  [`getRNASeqQuantGenomeInfo()`](http://seandavi.github.io/GEOquery/reference/getRNASeqQuantGenomeInfo.md)
  — no longer errors when handed an empty (zero-length) URL, as happens
  when a Series has no NCBI-computed RNA-seq annotation link. It now
  returns `NULL` as documented instead of raising an
  [`httr2::url_parse()`](https://httr2.r-lib.org/reference/url_parse.html)
  error ([\#207](https://github.com/seandavi/GEOquery/issues/207)).

### Testing / infrastructure

- Added deterministic, network-free unit tests for the pure helper
  functions in the RNA-seq (`R/rnaseq.R`), Entrez-search
  (`R/searchGEO.R`), SOFT-parsing (`R/parseGEO.R`), supplemental-file,
  GDS-conversion, and file-open code paths, raising baseline coverage
  ([\#207](https://github.com/seandavi/GEOquery/issues/207)).
- New `skip_if_geo_offline()` test helper (mirroring BiocPkgTools’
  `skip_if_bioc_offline()`) probes NCBI GEO reachability so
  network-dependent tests run when the host is up and skip cleanly when
  it is not ([\#207](https://github.com/seandavi/GEOquery/issues/207),
  [\#169](https://github.com/seandavi/GEOquery/issues/169)).

## GEOquery 2.81.23 (2026-06-16)

### New features

- Seurat interoperability for single-cell data (optional; `Seurat` in
  `Suggests`).
  [`readGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/readGEOSingleCell.md)
  now reads `.rds` supplementary files containing a Seurat or
  `SingleCellExperiment` object (detected by class; Seurat coerced to
  `SingleCellExperiment`), so `.rds` is now a loadable single-cell
  format. Both
  [`readGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/readGEOSingleCell.md)
  and
  [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  gain `as = "Seurat"` to return Seurat objects (coerced at the output
  boundary). `SingleCellExperiment` remains the internal representation;
  see ADR-0006
  ([\#195](https://github.com/seandavi/GEOquery/issues/195),
  [\#196](https://github.com/seandavi/GEOquery/issues/196),
  [\#197](https://github.com/seandavi/GEOquery/issues/197)).

## GEOquery 2.81.22 (2026-06-14)

### New features

- [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md)
  and
  [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  now handle the common case where a Series ships only a
  `GSE..._RAW.tar` at the series level and the per-sample files live in
  each sample’s own GSM suppl directory (e.g. GSE132771). When the
  series level has no loadable single-cell units, the manifest falls
  back to enumerating the Series’ samples (via
  [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md))
  and inventorying each GSM suppl directory. Both functions also accept
  a GSM accession directly (`getGEOSingleCell("GSM3891612")`), and
  [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md)
  gains a `samples` argument to restrict to specific GSMs without
  enumerating the whole Series. Unit files are downloaded by URL, so the
  readers work whether the data lives at the series or sample level
  ([\#190](https://github.com/seandavi/GEOquery/issues/190)).
- [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  gains a `by` argument — one of `"sample"` (default; a named list of
  one `SingleCellExperiment` per sample), `"platform"` (a named list
  keyed by platform/GPL, each platform’s samples combined), or `"all"`
  (a single combined object) — replacing the previous `combine` flag. A
  GEO Series can span multiple platforms (e.g. GSE132771 mixes mouse and
  human), and the platform is the natural feature-compatibility
  boundary, so `by = "platform"` is the right way to combine a
  multi-platform study; the return shape is determined by the argument,
  not the data.
  [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md)
  now reports a `platform` (GPL) column per sample, and
  [`geoSingleCellUnits()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellUnits.md)
  treats each whole-study single file as its own unit so a study’s
  several `.h5ad` files are no longer merged into one bogus unit.
  Gzipped single-file formats (`.h5ad.gz`, `.h5.gz`) are recognized and
  transparently decompressed before reading. loom is reported but
  flagged not loadable, no built-in reader (`.rds`/Seurat support
  follows in 2.81.23)
  ([\#190](https://github.com/seandavi/GEOquery/issues/190)).

### Bug Fixes

- Combining single-cell samples
  (`getGEOSingleCell(by = "platform"|"all")`) no longer fails with a
  cryptic `cbind` error (`'mcols' ... do not match` or
  `subscript contains invalid names`) when a Series’ samples have
  heterogeneous feature annotation — common in single-cell studies
  (e.g. GSE132771 mixes 10x CellRanger v2 `genes.tsv` with v3
  `features.tsv`, giving different rowData columns). Samples are
  restricted to their shared features and given one canonical rowData
  before binding; when they share no features (so a single combined
  object is impossible) a clear, actionable error is raised
  ([\#190](https://github.com/seandavi/GEOquery/issues/190)).

## GEOquery 2.81.21 (2026-06-13)

### Breaking changes

- **[`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  now returns `SummarizedExperiment` objects by default** for GSE Series
  Matrix records (previously `ExpressionSet`). Update downstream code
  from
  [`exprs()`](https://rdrr.io/pkg/Biobase/man/exprs.html)/[`pData()`](https://rdrr.io/pkg/Biobase/man/phenoData.html)/[`fData()`](https://rdrr.io/pkg/Biobase/man/featureData.html)
  to
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)/[`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)/[`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  or pass `returnType = "ExpressionSet"` to keep the old behavior.
  Existing results can also be converted with
  [`as_SummarizedExperiment()`](http://seandavi.github.io/GEOquery/reference/as_SummarizedExperiment.md).
  SOFT-format results (GDS/GPL/GSM/GSE S4 objects) are unaffected. See
  ADR-0002 and ADR-0005
  ([\#168](https://github.com/seandavi/GEOquery/issues/168)).

### New features

- Optional persistent download cache backed by **BiocFileCache**. Set
  `options(GEOquery.cache = TRUE)` to have downloads keyed on their URL
  and reused across sessions (location defaults to
  `tools::R_user_dir("GEOquery", "cache")`, overridable via
  `options(GEOquery.cache.path = ...)`). New
  [`geoCache()`](http://seandavi.github.io/GEOquery/reference/geoCache.md)
  and
  [`clearGEOCache()`](http://seandavi.github.io/GEOquery/reference/clearGEOCache.md)
  expose and clear it. Off by default for now, preserving the historical
  `destdir` behavior
  ([\#171](https://github.com/seandavi/GEOquery/issues/171)).
- New
  [`readGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/readGEOSingleCell.md)
  and
  [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  read GEO single-cell supplementary data into `SingleCellExperiment`
  objects: 10x Matrix Market and 10x HDF5 via **TENxIO**, AnnData
  `.h5ad` via **anndataR** (optional `Suggests`).
  [`getGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/getGEOSingleCell.md)
  returns a named list of per-sample objects (combine with care) and
  reports which units it loads and skips. loom, files inside `_RAW.tar`,
  and idiosyncratic layouts are intentionally out of scope — use
  [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md) +
  [`readGEOSingleCell()`](http://seandavi.github.io/GEOquery/reference/readGEOSingleCell.md)
  for those ([\#158](https://github.com/seandavi/GEOquery/issues/158),
  [\#190](https://github.com/seandavi/GEOquery/issues/190)).
- New
  [`geoSingleCellManifest()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellManifest.md)
  inventories a GSE’s supplementary files and classifies them by
  single-cell format (10x Matrix Market triplet, 10x HDF5, AnnData h5ad,
  loom, Seurat rds, tar), grouping by GSM sample — so you can see what a
  single-cell study contains before downloading.
  [`geoSingleCellUnits()`](http://seandavi.github.io/GEOquery/reference/geoSingleCellUnits.md)
  collapses the manifest into loadable units (per sample + format) and
  flags completeness (e.g. an incomplete 10x triplet). Steps toward
  single-cell readers (ADR-0004)
  ([\#158](https://github.com/seandavi/GEOquery/issues/158),
  [\#188](https://github.com/seandavi/GEOquery/issues/188),
  [\#189](https://github.com/seandavi/GEOquery/issues/189)).
- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  gains a `returnType` argument. With
  `returnType = "SummarizedExperiment"`, GSE Series Matrix results are
  returned as `SummarizedExperiment` objects instead of `ExpressionSet`.
  The default remains `"ExpressionSet"` for now (with a one-time notice)
  and will switch to `"SummarizedExperiment"` in a future release. A new
  exported
  [`as_SummarizedExperiment()`](http://seandavi.github.io/GEOquery/reference/as_SummarizedExperiment.md)
  coerces an existing `ExpressionSet` result without re-downloading. See
  ADR-0002 ([\#168](https://github.com/seandavi/GEOquery/issues/168)).
- Downloads now stream to disk instead of buffering the entire response
  in memory, retry on transient HTTP errors, and honor a configurable
  `GEOquery.download.timeout` option (default 300 seconds) — replacing
  the previous enforced 120-second floor that ignored lower user
  timeouts. Failures raise a typed `geoquery_download_error` carrying
  the URL and HTTP status.
  [`getDirListing()`](http://seandavi.github.io/GEOquery/reference/getDirListing.md)
  now uses the same httr2 layer
  ([\#147](https://github.com/seandavi/GEOquery/issues/147),
  [\#173](https://github.com/seandavi/GEOquery/issues/173)).
- GEOquery now raises typed error conditions — `geoquery_error` and
  subclasses (`geoquery_private_accession`, `geoquery_download_error`,
  `geoquery_parse_error`, `geoquery_bad_accession`) — so failures can be
  handled programmatically with
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html)
  ([\#170](https://github.com/seandavi/GEOquery/issues/170),
  [\#184](https://github.com/seandavi/GEOquery/issues/184),
  [\#186](https://github.com/seandavi/GEOquery/issues/186)).
- [`getGEOSuppFiles()`](http://seandavi.github.io/GEOquery/reference/getGEOSuppFiles.md)
  gains a `quiet` argument (defaulting to the `GEOquery.quiet` option,
  or `FALSE`) to suppress informational messages such as “No
  supplemental files found” and “Using locally cached version”
  ([\#68](https://github.com/seandavi/GEOquery/issues/68),
  [\#182](https://github.com/seandavi/GEOquery/issues/182)).

### Documentation

- The S4 class and accessor documentation is filled in: the `GEOData`
  accessors (`Meta`, `Table`, `Columns`, `dataTable`, `Accession`,
  `GSMList`, `GPLList`) now have real descriptions, return values, and
  examples, and the class pages no longer imply constructing objects
  with [`new()`](https://rdrr.io/r/methods/new.html) — they are returned
  by
  [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  ([\#103](https://github.com/seandavi/GEOquery/issues/103),
  [\#192](https://github.com/seandavi/GEOquery/issues/192)).

- Documentation is reorganized into narrative pkgdown **articles** —
  *Understanding GEO data formats*, *RNA-seq quantifications*,
  *Single-cell data from GEO*, and *From GEO to downstream analysis* —
  that cover the *why* (entity types, file formats) and downstream
  workflows with links to other Bioconductor packages. The package
  vignette is now a concise quick-start that indexes them; the articles
  render on the pkgdown site and are excluded from `R CMD check`
  ([\#156](https://github.com/seandavi/GEOquery/issues/156),
  [\#191](https://github.com/seandavi/GEOquery/issues/191)).

- The package `DESCRIPTION` and `biocViews` now describe GEOquery’s
  actual scope (microarray, RNA-seq, and single-cell; GEO Series Matrix
  files parsed to `ExpressionSet` by default) instead of microarray-only
  ([\#71](https://github.com/seandavi/GEOquery/issues/71),
  [\#181](https://github.com/seandavi/GEOquery/issues/181)).

### Bug Fixes

- Supplemental-file URLs are now built with a small `url_join()` helper
  instead of [`file.path()`](https://rdrr.io/r/base/file.path.html),
  which mangled `https://` into `https:/` and produced double slashes.
  Affects `getGEOSuppFiles(fetch_files = FALSE)` and
  [`getGEOSeriesFileListing()`](http://seandavi.github.io/GEOquery/reference/getGEOSeriesFileListing.md)
  ([\#131](https://github.com/seandavi/GEOquery/issues/131),
  [\#178](https://github.com/seandavi/GEOquery/issues/178)).
- [`GDS2eSet()`](http://seandavi.github.io/GEOquery/reference/coercion.md)
  no longer fails when a GDS has an `NA` (or empty) value in its
  `ID_REF` column (e.g. GDS3666). Such values are replaced with a usable
  feature name instead of producing “row names contain missing values”
  ([\#21](https://github.com/seandavi/GEOquery/issues/21),
  [\#177](https://github.com/seandavi/GEOquery/issues/177)).
- [`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
  now fails with a clear message when an accession is private,
  embargoed, or not yet public (NCBI returns an HTML page) instead of
  mis-parsing it or, in older versions, looping. `findFirstEntity()` is
  also hardened against a multi-line edge case that could error and
  against unbounded reads
  ([\#58](https://github.com/seandavi/GEOquery/issues/58),
  [\#176](https://github.com/seandavi/GEOquery/issues/176)).
- `getGEO(parseCharacteristics = FALSE)` now actually skips
  characteristics parsing. The flag was accepted at the top level but
  dropped before reaching
  [`parseGSEMatrix()`](http://seandavi.github.io/GEOquery/reference/parseGSEMatrix.md);
  it is now threaded through `getAndParseGSEMatrices()` and
  [`parseGEO()`](http://seandavi.github.io/GEOquery/reference/parseGEO.md)
  ([\#60](https://github.com/seandavi/GEOquery/issues/60),
  [\#175](https://github.com/seandavi/GEOquery/issues/175)).
- Fixed error when parsing GSE matrix files with malformed or empty
  lines between sample metadata (e.g., GSE425). Sample lines are now
  extracted directly using pattern matching to avoid issues with
  irregular file formatting
  ([\#162](https://github.com/seandavi/GEOquery/issues/162)).

## GEOquery 2.75.0 (2024-10-01)

### New Features

- RNAseq data support for GEOquery. Now you can use RNASeq
  quantification data prepared by NCBI.
- Basic search in GEO database. Now you can search for datasets in GEO
  database using GEOquery.
- browseGEO() function to open a web browser with a GEO accession.

### Bug Fixes or Improvements

Not an exhaustive list, but some highlights:

- Using httr2 instead of curl for better control over HTTP requests.
- Removed dead gunzip code.
