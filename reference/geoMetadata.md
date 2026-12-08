# Fetch provenance for a GEO Series Matrix result

[`getGEO()`](http://seandavi.github.io/GEOquery/reference/getGEO.md)
attaches a small provenance record to each object it builds from a GSE
Series Matrix file. `geoMetadata()` returns that record wherever the
container keeps it: `metadata(x)$geo` for a `SummarizedExperiment`
(including `SingleCellExperiment`) and `experimentData(x)@other$geo` for
an `ExpressionSet`.

## Usage

``` r
geoMetadata(object)

# S4 method for class 'SummarizedExperiment'
geoMetadata(object)

# S4 method for class 'ExpressionSet'
geoMetadata(object)
```

## Arguments

- object:

  A `SummarizedExperiment` or `ExpressionSet`, such as an element of the
  list returned by `getGEO("GSE...")`.

## Value

A named list as described above, or `NULL` if none is attached.

## Details

The record is a named list with:

- accession:

  The GSE accession requested.

- file:

  Series Matrix file name.

- url:

  URL the file is published at on the NCBI GEO FTP site.

- source:

  `"download"` (fetched from NCBI during the call), `"cache"` (copied
  from the persistent cache, see
  [`geoCache()`](http://seandavi.github.io/GEOquery/reference/geoCache.md))
  or `"local"` (already in `destdir`, so not fetched during the call).

- bytes:

  Size of the file as read, in bytes.

- md5:

  MD5 checksum of the file as read.

- last_update_date:

  The series' last update date, from the file's own header
  (`!Series_last_update_date`), or `NA`.

- retrieved_at:

  UTC time the file was read, ISO 8601.

- geoquery_version:

  GEOquery version that read the file.

GEO does not version its records, so this record cannot recover an older
version of the data. It shows what you read, and lets you check whether
a later download (compare `md5` or `last_update_date`) differs.

Only the Series Matrix path records provenance. Objects from other
sources return `NULL`.

## Examples

``` r
if (FALSE) { # \dontrun{
se <- getGEO("GSE2553")[[1]]
geoMetadata(se)$md5
} # }
```
