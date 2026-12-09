#' @title Copy number features for genes or regions
#'
#' @description Build gene-level (or region-level) copy number features for
#' [segmented_data_to_cnv_status], with one of two named definitions of which
#' changes count. Every GAMBLR function that calls copy number over arbitrary
#' genes builds its features here, so a gene's gain or loss means the same
#' thing wherever the same extent is used.
#'
#' @details The two extents:
#' \itemize{
#'   \item "focal": a change overlapping the gene at all (`min_fraction`
#'     0.01) that is no longer than 30 Mb (`max_event_length`), its length
#'     measured along the run of neighbouring segments at its level, so an
#'     arm-level change split into shorter segments doesn't count (arms
#'     shorter than 30 Mb, such as 17p, still can). The definition of the
#'     LymphGen_model gene features, used by [apply_hit_rules] (pathway
#'     figures), where only focal-like events count as driver hits.
#'   \item "any": a change covering at least 10% of the gene (`min_fraction`
#'     0.1), of any length, so arm-level and whole-chromosome changes count.
#'     The definition of the curated gene features in [get_cnv_features]
#'     (e.g. TP53_loss, SPIB_gain).
#' }
#' Both are measured against the sample's genome-wide baseline
#' (`background_arm = "none"`) and need segments over at least half of the
#' gene (`min_coverage` 0.5). The two can give very different frequencies
#' for genes on commonly gained or lost arms (e.g. PRDM1 and TNFAIP3 on 6q,
#' BCL2 on 18q), so report which one was used, or both.
#'
#' @param genes Gene symbols (HGNC).
#' @param direction "gain", "loss" or both (one feature per gene and
#' direction, gains first).
#' @param extent "focal" or "any" (see Details). Required, so that every
#' caller states which definition it uses.
#' @param genome_build "grch37" (default) or "hg38".
#'
#' @return A data frame of features in the format of [get_cnv_features]
#' (one row per gene and direction, named `<gene>_<direction>`), with an
#' added `extent` column. Genes without coordinates are left out, with a
#' message.
#'
#' @export
#'
#' @examples
#' gene_cnv_features(c("PRDM1", "TNFAIP3"), "loss", extent = "focal")
#' gene_cnv_features("REL", c("gain", "loss"), extent = "any")
gene_cnv_features = function(genes, direction = c("gain", "loss"), extent, genome_build = "grch37"){
  if(missing(extent)) stop("extent is required: \"focal\" or \"any\" (see ?gene_cnv_features)")
  genes = unique(as.character(genes))
  if(!length(genes)) return(cnv_features_from_regions(data.frame(label = character(0), chrom = character(0),
                                                                 start = numeric(0), end = numeric(0)),
                                                      direction, extent))
  reg = as.data.frame(suppressMessages(gene_to_region(gene_symbol = genes, projection = genome_build,
                                                      return_as = "df")))
  gcol = intersect(c("hugo_symbol", "gene_name", "Hugo_Symbol", "gene"), colnames(reg))[1]
  ccol = intersect(c("chromosome", "chrom", "Chromosome"), colnames(reg))[1]
  scol = intersect(c("start", "Start", "start_position"), colnames(reg))[1]
  ecol = intersect(c("end", "End", "end_position"), colnames(reg))[1]
  reg = reg[!duplicated(reg[[gcol]]), , drop = FALSE]
  missing_genes = setdiff(genes, reg[[gcol]])
  if(length(missing_genes)){
    message("No ", genome_build, " coordinates for copy number of: ", paste(missing_genes, collapse = ", "))
  }
  reg = reg[match(intersect(genes, reg[[gcol]]), reg[[gcol]]), , drop = FALSE]
  cnv_features_from_regions(data.frame(label = reg[[gcol]], chrom = reg[[ccol]], start = reg[[scol]],
                                       end = reg[[ecol]], stringsAsFactors = FALSE),
                            direction, extent, type = "gene")
}

#' @rdname gene_cnv_features
#'
#' @param regions For `cnv_features_from_regions`: a data frame with label,
#' chrom (or chromosome), start and end, one feature per row and direction,
#' named `<label>_<direction>`.
#' @param type Feature type, "gene" (default) or e.g. "focal" for regions
#' that aren't genes.
#'
#' @export
cnv_features_from_regions = function(regions, direction = c("gain", "loss"), extent, type = "gene"){
  if(missing(extent)) stop("extent is required: \"focal\" or \"any\" (see ?gene_cnv_features)")
  settings = .gene_cnv_extents[[extent]]
  if(is.null(settings)) stop("extent must be \"focal\" or \"any\"")
  direction = match.arg(direction, c("gain", "loss"), several.ok = TRUE)
  regions = as.data.frame(regions)
  if(!"chrom" %in% colnames(regions) && "chromosome" %in% colnames(regions)) regions$chrom = regions$chromosome
  template = as.data.frame(GAMBLR.utils::cnv_features_grch37)[0, , drop = FALSE]
  one = function(d){
    n = nrow(regions)
    if(n == 0){
      template$extent = character(0)
      return(template)
    }
    f = template[rep(NA_integer_, n), , drop = FALSE]
    f$name = paste0(regions$label, "_", rep(d, n))
    f$type = rep(type, n)
    f$region_name = as.character(regions$label)
    f$chrom = sub("^chr", "", as.character(regions$chrom))
    f$start = as.numeric(regions$start)
    f$end = as.numeric(regions$end)
    f$direction = rep(d, n)
    f$min_fraction = rep(settings[["min_fraction"]], n)
    f$min_coverage = rep(0.5, n)
    f$background_arm = rep("none", n)
    f$representative_gene = if(type == "gene") as.character(regions$label) else rep(NA_character_, n)
    f$include = rep(TRUE, n)
    f$core = rep(FALSE, n)
    f$max_event_length = rep(settings[["max_event_length"]], n)
    f$extent = rep(extent, n)
    f
  }
  out = do.call(rbind, lapply(direction, one))
  rownames(out) = NULL
  out
}

# The two gene-level definitions (see gene_cnv_features)
.gene_cnv_extents = list(
  focal = c(min_fraction = 0.01, max_event_length = 30e6),
  any = c(min_fraction = 0.1, max_event_length = NA_real_)
)
