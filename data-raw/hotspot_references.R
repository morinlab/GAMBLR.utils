# Builds inst/extdata/hotspot_references.tsv: one row per paper cited by the curated hotspot manifest
# (inst/extdata/hotspot_regions.grch37.tsv, columns first_report and functional), with its PubMed
# metadata, so tools can name the papers without a network call.
#
# Run from the package root after editing the manifest's citations:
#   LC_ALL=en_US.UTF-8 Rscript data-raw/hotspot_references.R [path/to/morinlab.bib]
# Run it in a UTF-8 locale, or accented author names and Greek letters are written as <U+00FC> escapes.
# With a BibTeX file, each paper's citekey is filled in where its DOI matches an entry.

args <- commandArgs(trailingOnly = TRUE)
bib_file <- if (length(args)) args[1] else NA_character_

manifest <- utils::read.delim("inst/extdata/hotspot_regions.grch37.tsv", colClasses = "character")
ids <- unique(unlist(strsplit(c(manifest$first_report, manifest$functional), ";")))
ids <- sort(ids[!is.na(ids) & nzchar(ids)])

fetch <- function(chunk) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=",
                paste(chunk, collapse = ","))
  res <- jsonlite::fromJSON(url)$result
  do.call(rbind, lapply(chunk, function(i) {
    d <- res[[i]]
    if (is.null(d) || !is.null(d$error)) stop("PubMed has no record for PMID ", i)
    a <- d$articleids
    doi <- if (is.data.frame(a)) a$value[a$idtype == "doi"] else character(0)
    authors <- if (is.data.frame(d$authors)) d$authors$name else character(0)
    data.frame(pmid = i,
               first_author = if (length(authors)) sub(" [A-Z]+$", "", authors[1]) else "",
               year = substr(d$pubdate, 1, 4), journal = d$source, title = sub("\\.$", "", d$title),
               doi = if (length(doi)) doi[1] else "", stringsAsFactors = FALSE)
  }))
}
refs <- do.call(rbind, lapply(split(ids, ceiling(seq_along(ids) / 100)), fetch))

refs$citekey <- ""
if (!is.na(bib_file)) {
  bib <- readLines(bib_file, warn = FALSE)
  key_line <- grep("^@[A-Za-z]+\\{", bib)
  keys <- sub("^@[A-Za-z]+\\{([^,]+),.*", "\\1", bib[key_line])
  doi_line <- grep("^\\s*doi\\s*=", bib, ignore.case = TRUE)
  dois <- tolower(trimws(sub(".*=\\s*[{\"]([^}\"]+).*", "\\1", bib[doi_line])))
  owner <- keys[findInterval(doi_line, key_line)]
  hit <- match(tolower(refs$doi), dois)
  refs$citekey[!is.na(hit) & nzchar(refs$doi)] <- owner[hit[!is.na(hit) & nzchar(refs$doi)]]
}
refs$title <- gsub("[\t\r\n]+", " ", refs$title)
utils::write.table(refs, "inst/extdata/hotspot_references.tsv", sep = "\t", quote = FALSE, row.names = FALSE,
                   fileEncoding = "UTF-8")
message(nrow(refs), " papers; ", sum(nzchar(refs$citekey)), " with a citekey")
