#' Find SVs that recur in tumour-only genomes and never in tumour-normal pairs
#'
#' Germline structural variants (and reference artifacts) can't be removed by
#' Manta without a matched normal, so they appear as "somatic" calls in
#' unmatched (tumour-only) genomes. When the same breakpoint pair turns up in
#' several patients' unmatched genomes but never in a matched genome, where
#' germline events are subtracted, it is very likely germline or an artifact.
#' Real recurrent translocations with tightly clustered breakpoints (e.g.
#' BCL2-IGH at the MBR, CCND1-IGH) are seen in matched genomes too, so they
#' aren't flagged. Variant allele fraction doesn't separate these events: they
#' have ordinary VAFs.
#'
#' A breakpoint pair is the two ends of an SV, ordered by chromosome and
#' position so either orientation matches; SVs are clustered when both ends
#' are within `slop` bp of the cluster's first SV.
#'
#' @param sv_data SV calls in the GAMBLR bedpe format (`CHROM_A`, `START_A`,
#'   `END_A`, `CHROM_B`, `START_B`, `END_B`, `tumour_sample_id`) with a
#'   `pair_status` column ("matched" / "unmatched"), e.g. from `get_manta_sv()`.
#' @param these_samples_metadata Optional metadata with `sample_id` and
#'   `patient_id`, to count patients rather than tumours; without it each
#'   tumour counts as its own patient.
#' @param slop Largest distance (bp) between corresponding ends of two SVs in
#'   the same cluster. Default 1000.
#' @param min_patients Smallest number of patients with the event in an
#'   unmatched genome. Default 2.
#'
#' @return A data frame, one row per flagged breakpoint pair: `chrom_a`,
#'   `start_a`, `end_a`, `chrom_b`, `start_b`, `end_b` (the extent of the
#'   clustered breakpoints; chromosomes without "chr"), `n_patients`,
#'   `n_matched` (always 0), `n_calls`, `median_vaf` (when `sv_data` has
#'   `VAF_tumour`). Ready to add to [get_sv_blacklist()]'s table after review.
#' @export
#' @examples
#' \dontrun{
#' meta <- GAMBLR.open::get_gambl_metadata(seq_type_filter = "genome")
#' sv <- GAMBLR.open::get_manta_sv(these_samples_metadata = meta, blacklist = FALSE)
#' find_recurrent_unmatched_svs(sv, meta)
#' }
find_recurrent_unmatched_svs <- function(sv_data, these_samples_metadata = NULL, slop = 1000, min_patients = 2) {
  sv <- as.data.frame(sv_data)
  if (!"pair_status" %in% colnames(sv)) stop("sv_data needs a pair_status column (matched / unmatched)")
  sv$patient <- if (!is.null(these_samples_metadata) && all(c("sample_id", "patient_id") %in% colnames(these_samples_metadata)))
    these_samples_metadata$patient_id[match(sv$tumour_sample_id, these_samples_metadata$sample_id)] else sv$tumour_sample_id
  sv$patient[is.na(sv$patient)] <- sv$tumour_sample_id[is.na(sv$patient)]
  sv <- .sv_ordered_ends(sv)
  sv$cluster <- .sv_cluster(sv, slop)
  out <- do.call(rbind, lapply(split(sv, sv$cluster), function(d) {
    data.frame(chrom_a = d$.chrom_a[1], start_a = min(d$.pos_a), end_a = max(d$.pos_a),
               chrom_b = d$.chrom_b[1], start_b = min(d$.pos_b), end_b = max(d$.pos_b),
               n_patients = length(unique(d$patient[d$pair_status %in% "unmatched"])),
               n_matched = length(unique(d$patient[d$pair_status %in% "matched"])), n_calls = nrow(d),
               median_vaf = if ("VAF_tumour" %in% colnames(d)) stats::median(d$VAF_tumour) else NA_real_)
  }))
  if (is.null(out)) return(data.frame())
  out <- out[out$n_matched == 0 & out$n_patients >= min_patients, , drop = FALSE]
  out <- out[order(-out$n_patients), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' The curated SV blacklist
#'
#' Breakpoint pairs of likely germline SVs or artifacts that appear as somatic
#' calls in tumour-only genomes. Found with [find_recurrent_unmatched_svs()] in
#' the GAMBL Manta calls and reviewed before being added; see
#' `inst/extdata/sv_blacklist.tsv` (columns `genome_build`, the breakpoint
#' extents, `n_patients`, `source`, `note`).
#'
#' @param genome_build "grch37" or "hg38". Default: both.
#' @return A data frame of blacklisted breakpoint pairs (chromosomes without
#'   "chr").
#' @export
#' @examples
#' get_sv_blacklist("grch37")
get_sv_blacklist <- function(genome_build = NULL) {
  f <- system.file("extdata", "sv_blacklist.tsv", package = "GAMBLR.utils")
  bl <- utils::read.delim(f, comment.char = "#", colClasses = c(chrom_a = "character", chrom_b = "character"))
  if (!is.null(genome_build)) bl <- bl[bl$genome_build %in% genome_build, , drop = FALSE]
  bl
}

#' Remove blacklisted SVs (likely germline or artifacts)
#'
#' Drops SV calls whose two ends both fall within `slop` bp of a blacklisted
#' breakpoint pair ([get_sv_blacklist()]), in either orientation. Works on any
#' GAMBLR bedpe-format SV table, e.g. from GAMBLR.open or GAMBLR.results
#' `get_manta_sv()`, and keeps its class and attributes.
#'
#' @param sv_data SV calls with `CHROM_A`, `START_A`, `END_A`, `CHROM_B`,
#'   `START_B`, `END_B`.
#' @param genome_build "grch37" or "hg38". Default: `sv_data`'s
#'   `genome_build` attribute.
#' @param blacklist Optional blacklist in [get_sv_blacklist()]'s format, to use
#'   instead of the curated one.
#' @param slop Distance (bp) around the blacklisted breakpoints. Default 1000.
#' @param unmatched_only Only drop calls from unmatched genomes (needs
#'   `pair_status`). Default FALSE: a blacklisted event in a matched genome is
#'   as suspect, and matched calls almost never hit the list.
#' @param verbose Report how many calls were dropped. Default TRUE.
#'
#' @return `sv_data` without the blacklisted calls.
#' @export
#' @examples
#' \dontrun{
#' sv <- GAMBLR.results::get_manta_sv(projection = "grch37")
#' sv <- filter_sv_blacklist(sv, "grch37")
#' }
filter_sv_blacklist <- function(sv_data, genome_build = NULL, blacklist = NULL, slop = 1000, unmatched_only = FALSE,
                                verbose = TRUE) {
  if (!nrow(sv_data)) return(sv_data)
  if (is.null(genome_build)) genome_build <- get_genome_build(sv_data)
  if (is.null(blacklist)) {
    if (is.null(genome_build)) stop("genome_build is needed (sv_data has no genome_build attribute)")
    blacklist <- get_sv_blacklist(genome_build)
  }
  if (!nrow(blacklist)) return(sv_data)
  ends <- .sv_ordered_ends(as.data.frame(sv_data)[, c("CHROM_A", "START_A", "END_A", "CHROM_B", "START_B", "END_B")])
  hit <- rep(FALSE, nrow(ends))
  for (i in seq_len(nrow(blacklist))) {
    b <- blacklist[i, ]
    hit <- hit | (ends$.chrom_a == sub("^chr", "", b$chrom_a) & ends$.chrom_b == sub("^chr", "", b$chrom_b) &
                    ends$.pos_a >= b$start_a - slop & ends$.pos_a <= b$end_a + slop &
                    ends$.pos_b >= b$start_b - slop & ends$.pos_b <= b$end_b + slop)
  }
  if (unmatched_only) {
    if (!"pair_status" %in% colnames(sv_data)) stop("unmatched_only needs a pair_status column")
    hit <- hit & sv_data$pair_status %in% "unmatched"
  }
  if (verbose && any(hit)) message("filter_sv_blacklist: dropped ", sum(hit), " blacklisted SV call(s) from ",
                                   length(unique(sv_data$tumour_sample_id[hit])), " tumour(s)")
  if (!any(hit)) return(sv_data)
  out <- sv_data[!hit, , drop = FALSE]
  if (!inherits(out, "genomic_data") && inherits(sv_data, "genomic_data")) out <- preserve_genomic_attributes(out, sv_data)
  out
}

# Each SV's two ends ordered by chromosome then position (chromosomes without "chr"; X, Y after the autosomes), so
# A-B and B-A calls of the same event match. Adds .chrom_a, .pos_a, .chrom_b, .pos_b (start of each end).
.sv_ordered_ends <- function(sv) {
  ca <- sub("^chr", "", as.character(sv$CHROM_A))
  cb <- sub("^chr", "", as.character(sv$CHROM_B))
  rank <- function(x) suppressWarnings(ifelse(is.na(as.numeric(x)), 100 + match(x, c("X", "Y", "M", "MT"), nomatch = 50), as.numeric(x)))
  swap <- rank(ca) > rank(cb) | (ca == cb & sv$START_A > sv$START_B)
  sv$.chrom_a <- ifelse(swap, cb, ca)
  sv$.chrom_b <- ifelse(swap, ca, cb)
  sv$.pos_a <- ifelse(swap, sv$START_B, sv$START_A)
  sv$.pos_b <- ifelse(swap, sv$START_A, sv$START_B)
  sv
}

# Cluster id per SV: within a chromosome pair, SVs sorted by the first end; each unassigned SV seeds a cluster of the
# unassigned SVs whose two ends are both within slop of its own.
.sv_cluster <- function(sv, slop) {
  cl <- rep(NA_integer_, nrow(sv))
  next_id <- 0L
  for (idx in split(seq_len(nrow(sv)), paste(sv$.chrom_a, sv$.chrom_b))) {
    idx <- idx[order(sv$.pos_a[idx])]
    pa <- sv$.pos_a[idx]
    pb <- sv$.pos_b[idx]
    for (k in seq_along(idx)) {
      if (!is.na(cl[idx[k]])) next
      next_id <- next_id + 1L
      j <- k
      while (j <= length(idx) && pa[j] - pa[k] <= slop) {
        if (is.na(cl[idx[j]]) && abs(pb[j] - pb[k]) <= slop) cl[idx[j]] <- next_id
        j <- j + 1L
      }
    }
  }
  cl
}
