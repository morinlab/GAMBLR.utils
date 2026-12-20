#' @title Reference sequence for genomic intervals
#'
#' @description Reads reference bases for one or more intervals, resolving the
#' reference the same way [annotate_ssm_context()] does: an explicit `fastaPath`,
#' then `options(GAMBLR.genome_fasta)`, then the GAMBLR config (`project_base` +
#' `resources$genome_fasta`), then the BSgenome package for the build. With an
#' indexed FASTA no Bioconductor package is needed, since the bases are read with
#' base R from the `.fai` byte offsets.
#'
#' @details Coordinates are 1-based and inclusive, as in a MAF. Intervals are
#' clamped to the contig, a leading `chr` is added or dropped to match the
#' reference, and bases come back uppercase even where the reference is
#' soft-masked. An unknown contig gives NA rather than an error.
#'
#' `strand` makes this a replacement for `Rsamtools::getSeq(..., strand = )`:
#' rows marked `"-"` are returned reverse-complemented. Complementing covers the
#' IUPAC codes, though an indexed reference holds only A, C, G, T and N.
#'
#' @param chromosome Contig name(s), with or without a `chr` prefix.
#' @param start First base of each interval, 1-based and inclusive.
#' @param end Last base of each interval, 1-based and inclusive.
#' @param genome_build Genome build, needed unless `fastaPath` is given.
#' @param fastaPath Optional path to an uncompressed, `.fai`-indexed FASTA.
#' @param strand Optional `"+"`/`"-"` per interval. `"-"` is reverse
#'   complemented. NA or any other value is treated as `"+"`.
#'
#' @return An uppercase character vector, one element per interval, NA where the
#' contig is not in the reference.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' get_reference_sequence("8", 128750000, 128750006, genome_build = "hg38")
#' # the same interval on the other strand
#' get_reference_sequence("8", 128750000, 128750006, genome_build = "hg38",
#'                        strand = "-")
#' }
get_reference_sequence = function(chromosome,
                                  start,
                                  end,
                                  genome_build = NULL,
                                  fastaPath = NULL,
                                  strand = NULL){

    n = length(chromosome)
    if(length(start) != n || length(end) != n){
        stop("chromosome, start and end must be the same length")
    }
    if(n == 0) return(character(0))

    fetch = .reference_fetcher(genome_build, fastaPath)
    out = fetch(as.character(chromosome), as.numeric(start), as.numeric(end))

    if(!is.null(strand)){
        strand = rep_len(as.character(strand), n)
        flip = !is.na(strand) & strand == "-" & !is.na(out)
        if(any(flip)) out[flip] = .revcomp_seq(out[flip])
    }
    out
}

# reverse complement of whole sequences, vectorised
.revcomp_seq <- function(x){
    vapply(x, function(s){
        if(is.na(s) || !nchar(s)) return(s)
        b = strsplit(toupper(s), "")[[1]]
        if(!all(b %in% names(.iupac_comp))) return(NA_character_)
        paste(rev(.iupac_comp[b]), collapse = "")
    }, character(1), USE.NAMES = FALSE)
}
