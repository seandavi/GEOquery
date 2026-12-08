# ADR-0009: Record fetch provenance on the returned object, not in a receipt file

- Status: accepted
- Date: 2026-12-08
- Deciders: Sean Davis

## Context

Nothing recorded what a `getGEO()` call actually read: the source URL, the
file's size and checksum, GEO's own last-update date, or the GEOquery version.
#221 proposed an opt-in JSON "fetch receipt" written beside the download, and
#231 implemented it (about 1000 lines, in the download path). Review found
problems with any receipt design: choosing output paths, overwrite behavior
across repeated calls, and what to do when the write fails after the data was
already retrieved. A listener/event design was floated to fix those, at the
cost of more exported API.

GEO does not version its records. A receipt can show that a record changed
since it was read, but it cannot recover the earlier version. Recovering it
needs the bytes, which the persistent cache (`GEOquery.cache`, #171) or the
user's own archive already keeps.

## Decision

We will not write receipt files. Each object built from a GSE Series Matrix
file carries one provenance record (#224):

`accession, file, url, source ("download" | "cache" | "local"), bytes, md5,
last_update_date, retrieved_at (UTC, ISO 8601), geoquery_version`

It lives in `metadata(x)$geo` for `SummarizedExperiment` (and subclasses) and
in `experimentData(x)@other$geo` for `ExpressionSet`. `geoMetadata(x)` reads
it from either container. `as_SummarizedExperiment()` carries it across.
Adding fields later is compatible; renaming or removing one needs a new ADR.

## Consequences

- Provenance travels with the data and is saved by `saveRDS()` with it; there
  is no side file, path policy or write failure to handle.
- Computing `md5` reads each Series Matrix file once more. These files are
  small next to the parse itself.
- For `source = "local"` the file was already in `destdir`; `url` is where it
  is published, not proof of where the local copy came from.
- Out of scope: SOFT objects, `getGEOSuppFiles()`, RNA-seq, single-cell, the
  nested GPL fetch, and Seurat. Any of these can adopt the same record later.

## Alternatives considered

- **JSON receipt via an option (#231).** Rejected for the reasons above; its
  stated goal, exact reproduction, is not reachable without keeping the bytes.
- **Fetch-event listener registry with the receipt as one listener.** Cleaner
  than the option, but adds a public event API with no second consumer.
