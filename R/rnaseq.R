#' get all download links from a GEO accession
#'
#' This function gets all download links from a GEO accession number.
#'
#' @param gse GEO accession number
#'
#' @return A character vector with all download links
#'
#' @keywords internal
getGSEDownloadPageURLs <- function(gse) {
  url <- "https://ncbi.nlm.nih.gov/geo/download/"
  html <- .geo_request(url) |>
    httr2::req_url_query(acc = gse) |>
    httr2::req_perform() |>
    httr2::resp_body_string()
  # The listing page is not covered by NCBI's bot-check exception (#230).
  if (.is_ncbi_challenge(html)) {
    .abort_ncbi_challenge(paste0(url, "?acc=", gse))
  }
  .extractGeoDownloadLinks(html)
}

# Parse the <a href> links out of a GEO download page and normalize them to
# absolute https URLs. Split out from getGSEDownloadPageURLs() so the parsing
# can be tested offline.
.extractGeoDownloadLinks <- function(html) {
  links <- xml2::read_html(html) |>
    xml2::xml_find_all("//a") |>
    xml2::xml_attr("href")
  links <- sub("^/geo/", "https://www.ncbi.nlm.nih.gov/geo/", links)
  links <- sub("^ftp://", "https://", links)
  class(links) <- c("geoDownloadLinks", class(links))
  links
}


#' Get the link to the raw counts file from GEO
#'
#' This function extracts the link to the raw counts file from a
#' geoDownloadLinks object.
#'
#' @param links A geoDownloadLinks object
#'
#' @return A character vector with the link to the raw counts file
#'
#' @keywords internal
getRNAQuantRawCountsURL <- function(links) {
  if (!inherits(links, "geoDownloadLinks")) {
    stop("Input must be a geoDownloadLinks object")
  }
  link <- grep("raw_counts", links, value = TRUE)
  return(link)
}

#' Get the RNA-seq quantification annotation link
#'
#' This function extracts the link to the RNA-seq quantification annotation
#' file from a geoDownloadLinks object.
#'
#' @param links A geoDownloadLinks object
#'
#' @return A character vector with the link to the annotation file
#'
#' @keywords internal
getRNAQuantAnnotationURL <- function(links) {
  if (!inherits(links, "geoDownloadLinks")) {
    stop("Input must be a geoDownloadLinks object")
  }
  link <- grep("annot.tsv.gz", links, value = TRUE)
  return(link)
}

# The RNA-seq URL extractors return character(0) when the download page does
# not list the file -- the accession has no processed counts, or NCBI served a
# partial page. Left unchecked, that empty URL flows on and surfaces far from
# its cause: readr::read_tsv() on nothing, or a silent NULL genome info. Fail
# here instead, naming the file and where to look (#229).
.requireDownloadLink <- function(link, gse, what) {
  if (length(link) == 0) {
    stop(
      "No '", what, "' file found for ", gse, ".\n",
      "Navigate to: \n  https://www.ncbi.nlm.nih.gov/geo/download/?acc=", gse,
      "\nand check if the '", what, "' section is available."
    )
  }
  link
}

#' Extract filename from a GEO download URL
#'
#' This function extracts the filename from a GEO download URL.
#' The filename is either a query parameter called "file" (web download
#' links) or the last part of the path (FTP links, which NCBI has used on the
#' download page since late 2026). If neither is found, the function
#' returns NULL.
#'
#' The idea is to use this function to extract filenames that
#' contain important metadata from the GEO RNA-seq quantification.
#'
#' In particular, the filename is expected to contain the genome build
#' and species information that we can attach to the SummarizedExperiment.
#'
#' @param url A GEO download URL
#'
#' @return A character vector with the filename
#'
#' @keywords internal
extractFilenameFromDownloadURL <- function(url) {
  # get a query parameter called "file" and its value from
  # the URL

  # example URL: https://www.ncbi.nlm.nih.gov/geo/download/\
  # ?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz

  # httr2::url_parse() requires a single, non-empty string; guard against
  # zero-length / NA / empty input so callers get NULL instead of an error
  if (length(url) != 1L || is.na(url) || !nzchar(url)) {
    return(NULL)
  }
  parsed <- httr2::url_parse(url)
  fname <- NULL
  if ("query" %in% names(parsed)) {
    if ("file" %in% names(parsed$query)) {
      fname <- parsed$query$file
    }
  }
  if (is.null(fname) && grepl("\\.gz$", parsed$path)) {
    fname <- basename(parsed$path)
  }
  fname
}

#' Extract genome build and species from a GEO download URL
#'
#' This function extracts the genome build and species information
#' from a GEO download URL. The genome build and species information
#' is expected to be in the filename of the download URL.
#'
#' @param url A GEO annotation file download URL
#'
#' @return A character vector with the genome build and species information
#'
#' @keywords internal
urlExtractRNASeqQuantGenomeInfo <- function(url) {
  fname <- extractFilenameFromDownloadURL(url)
  if (is.null(fname)) {
    return(NULL)
  }
  splits <- strsplit(fname, "\\.")[[1]]
  genome_build <- paste0(splits[2], ".", splits[3])
  species <- splits[1]
  return(c(genome_build = genome_build, species = species, fname = fname))
}

#' Extract genome build and species for GEO RNA-seq quantification
#'
#' This function extracts the genome build and species information
#' for a GEO RNA-seq quantification.
#'
#' @param gse GEO accession number
#'
#' @return A character vector with the genome build and species information
#'
#' @examples
#' \dontrun{
#' getRNASeqQuantGenomeInfo("GSE164073")
#'
#' }
#' @export
getRNASeqQuantGenomeInfo <- function(gse) {
  links <- getGSEDownloadPageURLs(gse)
  annotation_link <- .requireDownloadLink(
    getRNAQuantAnnotationURL(links), gse, "gene annotation table"
  )
  metadata <- urlExtractRNASeqQuantGenomeInfo(annotation_link)
  return(metadata)
}


#' Read RNA-seq quantification annotation from GEO
#'
#' This function reads the annotation file from a GEO link. The annotation
#' file is expected to be a tab-separated file with the first column
#' containing the gene IDs and the remaining columns containing the
#' annotation information.
#'
#' @param link A link to the annotation file
#'
#' @return A data frame of annotation information with gene IDs as row names
#'
#' @keywords internal
readRNAQuantAnnotation <- function(link) {
  # NCBI serves the shared annotation files on the web download endpoint
  # behind a Google reCAPTCHA page (#235). Read the FTP mirror copy instead
  # when it exists (currently human only); otherwise downloadFile() rejects
  # the bot-check page with a clear error (#230).
  fname <- extractFilenameFromDownloadURL(link)
  if (!is.null(fname) && !startsWith(link, "https://ftp.")) {
    ftp <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/", fname)
    resp <- .geo_request(ftp) |>
      httr2::req_method("HEAD") |>
      httr2::req_error(is_error = function(resp) FALSE) |>
      httr2::req_perform()
    if (httr2::resp_status(resp) == 200) link <- ftp
  }
  path <- .downloadRNAQuantFile(link)
  on.exit(unlink(path))
  annotation <- as.data.frame(readr::read_tsv(path, show_col_types = FALSE))
  rownames(annotation) <- as.character(annotation$GeneID)
  return(annotation)
}


# Download an RNA-seq quantification file to a temp path via downloadFile(),
# which retries transient NCBI failures and rejects bot-check pages (#230).
# Previously readr fetched the URL itself and parsed whatever came back. The
# extension tells readr whether to decompress.
.downloadRNAQuantFile <- function(link) {
  ext <- if (grepl("\\.gz($|&)", link)) ".tsv.gz" else ".tsv"
  path <- tempfile(fileext = ext)
  downloadFile(link, destfile = path)
  path
}


#' Read raw counts from GEO
#'
#' This function reads the raw counts from a GEO link. The raw counts
#' are expected to be in a tab-separated file with the first column
#' containing the gene IDs and the remaining columns containing the
#' raw counts.
#'
#' This function reads the raw counts and returns a matrix with the
#' gene IDs as the row names, ready for use in creating a
#' SummarizedExperiment.
#'
#' @param link A link to the raw counts file
#'
#' @return A matrix of raw counts with gene IDs as row names
#'
#' @keywords internal
readRNAQuantRawCounts <- function(link) {
  path <- .downloadRNAQuantFile(link)
  on.exit(unlink(path))
  quants <- readr::read_tsv(path, show_col_types = FALSE)
  gene_ids <- as.character(quants$GeneID)
  quants <- as.matrix(quants[, -1])
  rownames(quants) <- gene_ids
  return(quants)
}


#' Get RNA-seq quantification and annotation from GEO
#'
#' This function downloads the raw counts and annotation files from GEO
#' for a given GEO accession number.
#'
#' @param gse GEO accession number
#'
#' @return A list with two elements: quants (a matrix of raw counts) and
#' annotation (a data frame of annotation information).
#'
#' @keywords internal
getRNASeqQuantResults <- function(gse) {
  links <- getGSEDownloadPageURLs(gse)
  raw_counts_link <- .requireDownloadLink(
    getRNAQuantRawCountsURL(links), gse, "Series RNA-seq raw counts matrix"
  )
  annotation_link <- .requireDownloadLink(
    getRNAQuantAnnotationURL(links), gse, "gene annotation table"
  )
  quants <- readRNAQuantRawCounts(raw_counts_link)
  annotation <- readRNAQuantAnnotation(annotation_link)
  return(list(quants = quants, annotation = annotation))
}

#' Browse GEO search website for RNA-seq datasets
#'
#' This function opens a browser window to the NCBI GEO website
#' with a search for RNA-seq datasets. It is included as a convenience
#' function to remind users of how to search for RNA-seq datasets using
#' the NCBI GEO website and an "rnaseq counts" filter.
#'
#' @examples
#' \dontrun{
#' browseWebsiteRNASeqSearch()
#' }
#' @export
browseWebsiteRNASeqSearch <- function() {
  browseURL(
    "https://ncbi.nlm.nih.gov/gds?term=%22rnaseq%20counts%22%5BFilter%5D"
  )
}


#' Does a GEO accession have RNA-seq quantifications?
#'
#' This function checks if a GEO accession number has RNA-seq quantifications
#' available. It does this by checking if the GEO accession number has a
#' "RNA-Seq raw counts" link available on the GEO download page.
#'
#' @param accession GEO accession number
#'
#' @return TRUE if the GEO accession number has RNA-seq quantifications
#' available, FALSE otherwise.
#'
#' @examples
#' \donttest{
#' hasRNASeqQuantifications("GSE164073")
#' }
#'
#' @export
hasRNASeqQuantifications <- function(accession) {
  links <- getGSEDownloadPageURLs(accession)
  raw_counts_link <- getRNAQuantRawCountsURL(links)
  if (length(raw_counts_link) > 0) {
    return(TRUE)
  } else {
    return(FALSE)
  }
}

#' Get GEO RNA-seq quantifications as a SummarizedExperiment object
#'
#' For human and mouse GEO datasets, NCBI GEO attempts to process
#' the raw data and provide quantifications in the form of raw counts
#' and an annotation file. This function downloads the raw counts and
#' annotation files from GEO and merges that with the metadata from the GEO
#' object to create a SummarizedExperiment.
#'
#' @details
#' A major barrier to fully exploiting and reanalyzing the massive volumes
#' of public RNA-seq data archived by SRA is the cost and effort required to
#' consistently process raw RNA-seq reads into concise formats that summarize
#' the expression results. To help address this need, the NCBI SRA and GEO
#' teams have built a pipeline that precomputes RNA-seq gene expression counts
#' and delivers them as count matrices that may be incorporated into commonly
#' used differential expression analysis and visualization software.
#'
#' The pipeline processes RNA-seq data from SRA using the HISAT2 aligner and
#' and then generates gene expression counts using the featureCounts program.
#'
#' See the
#' [GEO documentation](https://ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html)
#' for more details.
#'
#' @import SummarizedExperiment
#'
#'
#' @param accession GEO accession number
#'
#' @return A SummarizedExperiment object with the raw counts as the counts
#' assay, the annotation as the rowData, and the metadata from GEO as
#' the colData.
#'
#'
#' @examples
#' \dontrun{
#' se <- getRNASeqData("GSE164073")
#' se
#'
#' }
#' @export
getRNASeqData <- function(accession) {
  quantifications <- getRNASeqQuantResults(accession)
  se <- as(
    getGEO(accession)[[1]],
    "SummarizedExperiment"
  )
  names_matching <- intersect(
    colnames(quantifications$quants),
    rownames(SummarizedExperiment::colData(se))
  )
  old_metadata <- S4Vectors::metadata(se)
  old_metadata$genomeInfo <- getRNASeqQuantGenomeInfo(accession)
  old_metadata$created_at <- Sys.time()
  new_se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = quantifications$quants[, names_matching]),
    rowData = quantifications$annotation,
    colData = SummarizedExperiment::colData(se)[names_matching, ],
    metadata = old_metadata
  )
  new_se
}
