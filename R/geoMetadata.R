# Fetch provenance attached to Series Matrix results (#224). One record per
# Series Matrix file: where it came from, its size and md5, GEO's own
# last-update date, and when and with which GEOquery version it was read.
# This replaces the side-file "fetch receipt" idea (#221, #231): the record
# travels with the object instead of living in a separate file.

.utc_now <- function() {
    format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

# Build the provenance record for one Series Matrix file. `source` is
# "download" (fetched from NCBI in this call), "cache" (copied from the
# persistent GEOquery cache) or "local" (already present in destdir, so not
# fetched in this call; `url` is then where the file is published, not proof
# of where the local copy came from).
.geo_fetch_record <- function(accession, path, url, source,
    last_update_date = NA_character_) {
    list(
        accession = accession,
        file = basename(path),
        url = url,
        source = source,
        bytes = unname(as.numeric(file.size(path))),
        md5 = unname(as.character(tools::md5sum(path))),
        last_update_date = if (length(last_update_date)) {
            as.character(last_update_date[[1]])
        } else {
            NA_character_
        },
        retrieved_at = .utc_now(),
        geoquery_version = as.character(utils::packageVersion("GEOquery"))
    )
}

# Store a provenance record on an ExpressionSet (experimentData()@other$geo).
.set_geo_metadata_eset <- function(eset, record) {
    ed <- Biobase::experimentData(eset)
    ed@other$geo <- record
    Biobase::experimentData(eset) <- ed
    eset
}

#' Fetch provenance for a GEO Series Matrix result
#'
#' `getGEO()` attaches a small provenance record to each object it builds
#' from a GSE Series Matrix file. `geoMetadata()` returns that record
#' wherever the container keeps it: `metadata(x)$geo` for a
#' `SummarizedExperiment` (including `SingleCellExperiment`) and
#' `experimentData(x)@other$geo` for an `ExpressionSet`.
#'
#' The record is a named list with:
#' \describe{
#'   \item{accession}{The GSE accession requested.}
#'   \item{file}{Series Matrix file name.}
#'   \item{url}{URL the file is published at on the NCBI GEO FTP site.}
#'   \item{source}{`"download"` (fetched from NCBI during the call),
#'     `"cache"` (copied from the persistent cache, see [geoCache()]) or
#'     `"local"` (already in `destdir`, so not fetched during the call).}
#'   \item{bytes}{Size of the file as read, in bytes.}
#'   \item{md5}{MD5 checksum of the file as read.}
#'   \item{last_update_date}{The series' last update date, from the file's
#'     own header (`!Series_last_update_date`), or `NA`.}
#'   \item{retrieved_at}{UTC time the file was read, ISO 8601.}
#'   \item{geoquery_version}{GEOquery version that read the file.}
#' }
#'
#' GEO does not version its records, so this record cannot recover an older
#' version of the data. It shows what you read, and lets you check whether a
#' later download (compare `md5` or `last_update_date`) differs.
#'
#' Only the Series Matrix path records provenance. Objects from other sources
#' return `NULL`.
#'
#' @param object A `SummarizedExperiment` or `ExpressionSet`, such as an
#'   element of the list returned by `getGEO("GSE...")`.
#' @return A named list as described above, or `NULL` if none is attached.
#' @examples
#' \dontrun{
#' se <- getGEO("GSE2553")[[1]]
#' geoMetadata(se)$md5
#' }
#' @rdname geoMetadata
#' @export
setGeneric("geoMetadata", function(object) standardGeneric("geoMetadata"))

#' @rdname geoMetadata
#' @export
setMethod("geoMetadata", "SummarizedExperiment", function(object) {
    S4Vectors::metadata(object)$geo
})

#' @rdname geoMetadata
#' @export
setMethod("geoMetadata", "ExpressionSet", function(object) {
    Biobase::experimentData(object)@other$geo
})
