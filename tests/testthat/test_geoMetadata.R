# Fetch provenance on Series Matrix results (#224). Offline: getDirListing()
# and downloadFile() are mocked, and the "download" writes a synthetic
# series matrix.

fake_series_matrix_lines <- function() {
    # Values are quoted, as in real GEO Series Matrix files.
    c(
        "!Series_title\t\"synthetic\"",
        "!Series_geo_accession\t\"GSE000001\"",
        "!Series_last_update_date\t\"Mar 01 2024\"",
        "!Sample_title\t\"sampleA\"\t\"sampleB\"",
        "!Sample_geo_accession\t\"GSM000001\"\t\"GSM000002\"",
        "!Sample_platform_id\t\"GPL000001\"\t\"GPL000001\"",
        "!series_matrix_table_begin",
        "\"ID_REF\"\t\"GSM000001\"\t\"GSM000002\"",
        "\"p1\"\t1.5\t2.5",
        "\"p2\"\t3.5\t4.5",
        "!series_matrix_table_end"
    )
}

local_tempdir <- function(env = parent.frame()) {
    d <- tempfile("geoMetadata-")
    dir.create(d)
    do.call(on.exit, list(substitute(unlink(d, recursive = TRUE)), add = TRUE),
        envir = env)
    d
}

local_fake_gse_fetch <- function(source = "download", env = parent.frame()) {
    testthat::local_mocked_bindings(
        getDirListing = function(url) "GSE1_series_matrix.txt",
        downloadFile = function(url, destfile, ...) {
            writeLines(fake_series_matrix_lines(), destfile)
            invisible(structure(TRUE, source = source))
        },
        .package = "GEOquery",
        .env = env
    )
}

test_that("getGEO attaches fetch provenance to a SummarizedExperiment", {
    local_fake_gse_fetch()
    dest <- local_tempdir()
    se <- suppressMessages(getGEO("GSE1", destdir = dest, getGPL = FALSE))[[1]]

    rec <- geoMetadata(se)
    expect_type(rec, "list")
    expect_named(rec, c("accession", "file", "url", "source", "bytes", "md5",
        "last_update_date", "retrieved_at", "geoquery_version"))
    path <- file.path(dest, "GSE1_series_matrix.txt")
    expect_equal(rec$accession, "GSE1")
    expect_equal(rec$file, "GSE1_series_matrix.txt")
    expect_equal(rec$url,
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE1/matrix/GSE1_series_matrix.txt")
    expect_equal(rec$source, "download")
    expect_equal(rec$bytes, as.numeric(file.size(path)))
    expect_equal(rec$md5, unname(as.character(tools::md5sum(path))))
    expect_equal(rec$last_update_date, "Mar 01 2024")
    expect_match(rec$retrieved_at, "^\\d{4}-\\d{2}-\\d{2}T\\d{2}:\\d{2}:\\d{2}Z$")
    expect_equal(rec$geoquery_version, as.character(utils::packageVersion("GEOquery")))
    expect_identical(S4Vectors::metadata(se)$geo, rec)
})

test_that("getGEO attaches fetch provenance to an ExpressionSet", {
    local_fake_gse_fetch(source = "cache")
    dest <- local_tempdir()
    eset <- suppressMessages(getGEO("GSE1", destdir = dest, getGPL = FALSE,
        returnType = "ExpressionSet"))[[1]]

    rec <- geoMetadata(eset)
    expect_equal(rec$source, "cache")
    expect_identical(Biobase::experimentData(eset)@other$geo, rec)
})

test_that("a file already in destdir is recorded as local", {
    local_fake_gse_fetch()
    dest <- local_tempdir()
    writeLines(fake_series_matrix_lines(), file.path(dest, "GSE1_series_matrix.txt"))
    se <- suppressMessages(getGEO("GSE1", destdir = dest, getGPL = FALSE))[[1]]
    expect_equal(geoMetadata(se)$source, "local")
})

test_that("geoMetadata returns NULL when nothing is attached", {
    se <- SummarizedExperiment::SummarizedExperiment(matrix(1:4, 2))
    expect_null(geoMetadata(se))
    eset <- Biobase::ExpressionSet(matrix(1:4, 2,
        dimnames = list(c("a", "b"), c("x", "y"))))
    expect_null(geoMetadata(eset))
})

test_that("as_SummarizedExperiment carries provenance across", {
    eset <- Biobase::ExpressionSet(matrix(1:4, 2,
        dimnames = list(c("a", "b"), c("x", "y"))))
    eset <- GEOquery:::.set_geo_metadata_eset(eset, list(md5 = "abc"))
    se <- as_SummarizedExperiment(eset)
    expect_equal(geoMetadata(se), list(md5 = "abc"))
})

test_that("downloadFile reports its source", {
    res <- httr2::with_mocked_responses(
        function(req) httr2::response(200, body = charToRaw("payload")),
        GEOquery:::downloadFile("https://example.com/f", tempfile())
    )
    expect_equal(attr(res, "source"), "download")
})

test_that("parseGSEMatrix keeps the last !Series_ header line", {
    f <- tempfile(fileext = ".txt")
    writeLines(fake_series_matrix_lines(), f)
    other <- Biobase::experimentData(
        GEOquery:::parseGSEMatrix(f, getGPL = FALSE)$eset)@other
    expect_equal(other$last_update_date, "Mar 01 2024")
    expect_equal(other$title, "synthetic")
})
