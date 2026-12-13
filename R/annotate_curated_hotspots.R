 #' Assemble genetic features
#'
#' Build a sample-by-feature matrix from a MAF by annotating curated drivers,
#' summarizing coding/non-coding status, and collapsing per-gene columns.
#'
#' @param unannotated_maf MAF data frame to annotate and summarize. Its
#' coding mutations give the coding indicators and, unless
#' \code{noncoding_maf} is given, its non-coding mutations the non-coding
#' ones. A MAF from \code{get_ssm_by_genes} (GAMBLR.open or GAMBLR.results)
#' has both, so it's all that's needed; a coding MAF (e.g.
#' \code{get_all_coding_ssm(include_silent = TRUE)}) only has silent and
#' splice region mutations to offer as non-coding ones.
#' @param genes_coding Character vector of genes to include for coding mutations.
#' @param genes_noncoding Character vector of genes whose non-coding mutations
#' also count (see \code{noncoding_window}). Each gene's column takes the
#' highest of its indicators, so with the default \code{encoding_policy} it's 2
#' for a coding mutation and otherwise 1 for a non-coding one (the separate
#' \code{GENE_coding} and \code{GENE_noncoding} indicators are in
#' \code{full_status} with \code{return_everything = TRUE}).
#' @param noncoding_window Optional window around each gene's transcription
#' start site, \code{c(start, end)} in bp as for \code{\link{subset_ssm_by_tss}}
#' (0 is the TSS, positive values are into the gene, negative values
#' upstream), e.g. \code{c(0, 4000)} for the first 4 kb of the gene (the
#' LymphGen Synon window). With a window, the non-coding mutations
#' (\code{Variant_Classification} not in \code{GAMBLR.helpers::vc_nonSynonymous})
#' are passed through \code{\link{subset_ssm_by_tss}} for \code{genes_noncoding}:
#' only those in a gene's window count as its non-coding mutations, and
#' they're assigned to genes by position rather than by
#' \code{Hugo_Symbol} (so an upstream mutation annotated to a neighbouring
#' gene still counts). Coding mutations, and so every other column, are
#' unaffected. Default NULL counts non-coding mutations anywhere in the gene,
#' by \code{Hugo_Symbol}. To count intronic and flanking mutations, the MAF
#' must include them (e.g. from \code{get_ssm_by_genes}); a coding MAF with
#' silent mutations only offers silent and UTR mutations.
#' @param noncoding_maf Optional MAF to take the non-coding mutations from
#' instead of \code{unannotated_maf}, e.g. \code{get_ssm_by_genes} for
#' \code{genes_noncoding} alongside a coding MAF for many more genes. Its
#' coding mutations are ignored, as are \code{unannotated_maf}'s non-coding
#' ones. Default NULL uses \code{unannotated_maf} for both.
#' @param noncoding_classes Optional character vector of
#' \code{Variant_Classification} values that count as non-coding mutations,
#' e.g. \code{c("Silent", "5'UTR")} for LymphGen's Synon features. Default
#' NULL counts every non-coding class (anything not in
#' \code{GAMBLR.helpers::vc_nonSynonymous}). Applied before
#' \code{noncoding_window}. Non-coding mutations of other classes are kept
#' only when they fall in a curated region of a gene in \code{genes_hotspot},
#' \code{genes_driver} or \code{gene_reporting_policy} (e.g.
#' \code{NFKBIZ_UTR}, a 3' UTR region), so those regions can still be
#' annotated; the genes' other non-coding mutations (e.g. introns) follow
#' \code{noncoding_classes} like any gene's.
#' @param genes_hotspot Character vector of genes with hotspot annotations (default: MYD88).
#' @param genes_driver Character vector of curated driver genes (default: CD79B, EZH2, NOTCH1, NOTCH2).
#' @param gene_reporting_policy Optional named list of per-gene column output,
#' passed to \code{\link{summarise_mutation_status}}. For example
#' \code{list(detailed = "CREBBP")} gives one column per mutation alias
#' (\code{CREBBP_KAT}, \code{CREBBP_trunc}) plus \code{CREBBP_other} for
#' mutations matching no alias. \code{list(truncating = "TET2")} gives
#' \code{TET2_trunc} and \code{TET2_nontrunc} (see
#' \code{\link{summarise_mutation_status}}). Genes under \code{detailed},
#' \code{maximal} or \code{truncating} keep these columns (they are not collapsed into one gene column; a
#' \code{GENE_noncoding} column, if any, stays separate). A gene can't be both
#' under a policy and in \code{genes_hotspot} or \code{genes_driver}.
#' @param encoding_policy Named list of values used for coding/driver/noncoding/SV indicators.
#' @param these_samples_metadata Optional metadata for samples. Its sample_id
#' column defines the rows: samples without mutations get all zeros, and MAF
#' samples not in the metadata are dropped. With \code{sv_from_metadata},
#' SV status columns are added (see \code{sv_data}).
#' @param sv_from_metadata Named vector or list mapping SV genes to metadata
#' fields (e.g. break-apart FISH), default
#' \code{c(BCL2 = "bcl2_ba", BCL6 = "bcl6_ba", MYC = "myc_ba")}. Its names
#' are the genes that get an SV status column, named \code{GENE_SV} (the
#' \code{_SV} suffix is added if missing). NULL for no SV columns.
#' @param sv_positive_values Values in metadata fields that indicate positive SV
#' status (default: \code{"POS"}).
#' @param sv_data Optional SV calls in bedpe format (e.g. from
#' \code{GAMBLR.results::get_combined_sv} or \code{get_manta_sv}), either
#' already annotated by \code{\link{annotate_sv}} (with \code{gene} and
#' \code{partner} columns) or raw, in which case \code{annotate_sv} is run on
#' them. A sample is SV positive for a gene when an SV rearranges it (the
#' gene is in the \code{gene} column and a partner was annotated), or its
#' metadata field (\code{sv_from_metadata}) is positive. A gene named as the
#' \code{partner} (the locus driving the rearranged gene, e.g. BCL6 in a
#' BCL6-MYC) doesn't count, and neither do SVs without an annotated partner. This fills in samples whose
#' metadata status is missing (e.g. no FISH). Samples positive in neither
#' source are encoded as 0.
#' @param seg_data Optional segmented copy number data (as for
#' \code{\link{segmented_data_to_cnv_status}}, e.g. from
#' \code{get_cn_segments}). Its copy number features are called with
#' \code{\link{segmented_data_to_cnv_status}} and added as columns (one per
#' feature, valued 0, 1 or 2 by default: no change, single-copy change,
#' larger change).
#' @param cnv_features Optional copy number features to call (see
#' \code{\link{get_cnv_features}}). Default NULL: the core set, as returned
#' by \code{get_cnv_features()} without a \code{feature_set}.
#' @param ashm_regions Optional aSHM regions (e.g.
#' \code{GAMBLR.data::somatic_hypermutation_locations_GRCh37_v0.2}), counted
#' with \code{\link{count_ashm_mutations}} and added as one column per region.
#' These count mutations by position, so a gene with more than one aSHM region
#' gets a feature for each, unlike the gene-level \code{genes_noncoding}
#' features. Counting uses \code{unannotated_maf} as given, before any
#' non-coding filtering, so its non-coding rows are needed (see
#' \code{\link{count_ashm_mutations}}).
#' @param ashm_counts Optional precomputed aSHM counts (samples in rows,
#' regions in columns), e.g. from \code{get_ashm_count_matrix()}, used in place
#' of counting from the MAF. Takes precedence over \code{ashm_regions}.
#' @param ashm_encoding How to encode aSHM region features: "count" (default)
#' for the raw number of mutations in the region, or "presence" for
#' \code{encoding_policy$noncoding} where there is any. The published cFL/dFL
#' rule is neither: call \code{\link{binarise_ashm_counts}} on the "count"
#' features, which needs a reference group this function doesn't know about.
#' @param cnv_args Optional named list of further arguments for
#' \code{\link{segmented_data_to_cnv_status}}. By default each sample is
#' called on its own scale (\code{value_scale = "auto"}: absolute copy number
#' on CN, relative copy number on the log ratio; a single classifier feature
#' set keeps its own conventions). E.g. \code{list(unadjusted = TRUE)} adds
#' genome-relative companions (\code{<feature>_unadjusted}) of the features
#' measured relative to an arm; \code{list(value_scale = "log_ratio")} calls
#' every sample on the log ratio, as before.
#' @param lof_features Optional named list defining union
#' ("deletion or truncating mutation") features for two-hit tumour
#' suppressors, one output column \code{<name>_LOF} per entry. Each entry is
#' either the name of a copy number feature
#' (\code{list(PTEN = "PTEN_loss")}, with the gene taken from the entry
#' name), or a list with \code{cnv} (one or more copy number feature names)
#' and optionally \code{genes} (the gene symbols whose truncating mutations
#' count; by default the entry name, run through
#' \code{\link{expand_gene_aliases}}). The union **replaces** its
#' constituents: the copy number columns and the gene's mutation columns are
#' dropped, so the locus is represented once.
#'
#' Only truncating mutations count (\code{vc_truncating}: nonsense, splice
#' site and frameshift), on the reasoning that a missense variant is not
#' comparable evidence of loss of function to a deletion. The column takes
#' \code{encoding_policy$coding} where there is a truncating mutation and
#' otherwise the copy number feature's own value, so a deeper deletion still
#' outranks a single-copy loss.
#'
#' This mainly buys portability across sequencing platforms: exome copy
#' number calling misses focal deep deletions, so a deletion-only feature is
#' systematically under-called in capture data while the mutation arm is
#' not. For example, in GAMBL FL the LCOR locus is deleted in 16.0\% of
#' genomes but only 9.6\% of exomes; as a union feature the two come out at
#' 18.4\% and 15.8\%. Note that LCOR's mutations are annotated under both
#' \code{LCOR} and the withdrawn symbol \code{C10orf12} (hence the alias
#' expansion), and that the \code{C10orf12_loss} copy number feature covers
#' only the 4.5 kb C10orf12 interval, not the whole 148 kb LCOR gene.
#' @param unassessed_value Value for samples whose data of a type wasn't
#' assessed. Default 0, the same as assessed with no event; NA marks them
#' instead. Copy number columns: samples with \code{cn_available} FALSE in
#' \code{these_samples_metadata} (see GAMBLR.results
#' \code{annotate_data_availability}) or, without that column, with no
#' segments in \code{seg_data}. SV columns: samples with no result in the
#' metadata field (e.g. no FISH), no rows in \code{sv_data} and no
#' \code{sv_available} TRUE. Mutation columns: only samples with
#' \code{ssm_available} FALSE, since a sample without mutations can't
#' otherwise be told from one without data.
#' @param genome_build Genome build of the MAF and \code{sv_data}, for
#' \code{\link{annotate_curated_drivers}}, \code{noncoding_window} and
#' \code{\link{annotate_sv}}. Default: the MAF's \code{genome_build}
#' attribute (set by GAMBLR's MAF getters) if it has one, otherwise
#' \code{"grch37"}.
#' @param verbose Logical. If TRUE, prints progress messages.
#' @param return_everything Logical. If TRUE, return a list with
#' \code{annotated_maf}, \code{full_status}, \code{collapsed_status} and
#' \code{cnv_status} (the copy number features alone, or NULL).
#'
#' @return A wide matrix-like data frame of per-sample mutation features.
#' If \code{return_everything = TRUE}, returns a list with intermediate outputs.
#'
#' @export

#'
#' @examples
#' library(dplyr)
#' # public data from GAMBLR.open: a few DLBCL genomes, which have break-apart
#' # FISH results (bcl2_ba, bcl6_ba, myc_ba) as well as SV calls
#' meta = GAMBLR.open::get_gambl_metadata() %>%
#'   filter(pathology == "DLBCL", seq_type == "genome") %>%
#'   head(40)
#' genes = c("EZH2", "CREBBP", "KMT2D", "MYD88", "CD79B", "BCL2", "PIM1")
#'
#' # every mutation in these genes, coding and non-coding
#' maf = GAMBLR.open::get_ssm_by_genes(genes, these_samples_metadata = meta)
#' sv = GAMBLR.open::get_manta_sv(these_samples_metadata = meta)
#' segs = GAMBLR.open::get_cn_segments(these_samples_metadata = meta)
#'
#' # - coding mutations for every gene (2), and for BCL2 and PIM1 also
#' #   non-coding ones (1), counting only those in the first 4 kb of the gene
#' #   (LymphGen's Synon window); the MAF is split and windowed internally
#' # - BCL2_SV, BCL6_SV and MYC_SV are positive when FISH or the SV calls
#' #   show the rearrangement, so each fills in for the other. Only the
#' #   rearranged gene counts, with an annotated partner, so e.g. BCL6 as the
#' #   partner of a MYC rearrangement isn't a BCL6 SV.
#' # - copy number features from the segments (the core set, 0/1/2), one
#' #   column each
#' # - unassessed_value = NA marks samples without data of a type (e.g. no
#' #   segments, or neither FISH nor SV calls) instead of counting them as 0
#' features = assemble_genetic_features(
#'   maf,
#'   genes_coding = genes,
#'   genes_noncoding = c("BCL2", "PIM1"),
#'   noncoding_window = c(0, 4000),
#'   these_samples_metadata = meta,
#'   sv_data = sv,
#'   seg_data = segs,
#'   unassessed_value = NA,
#'   verbose = TRUE   # e.g. SV positives from metadata, SV calls and both
#' )
#' features[1:5, c("EZH2", "BCL2", "PIM1", "BCL2_SV", "MYC_SV", "6q_loss")]
#'
#' # For many genes, a coding MAF (e.g. GAMBLR.open::get_all_coding_ssm) can
#' # supply the coding mutations and get_ssm_by_genes only the genes in
#' # genes_noncoding, passed as noncoding_maf. For a simpler option, see further below.
#'
#' \dontrun{
#' # Combined exome and genome analysis (full GAMBL data via GAMBLR.results)
#' dlbcl_meta = GAMBLR.results::get_gambl_metadata() %>%
#'   filter(seq_type != "mrna", pathology == "DLBCL")
#'
#' # Coding mutations plus silent (and splice region) ones, but no UTR,
#' # intronic or flanking mutations: those aren't covered consistently by
#' # exome data, so leaving them out keeps exomes and genomes comparable.
#' dlbcl_maf_with_silent = GAMBLR.results::get_all_coding_ssm(
#'   these_samples_metadata = dlbcl_meta,
#'   include_silent = TRUE
#' )
#'
#' # SV calls exist only for genomes; capture samples rely on FISH in the
#' # metadata, and samples with neither are 0 in the *_SV columns (or NA
#' # with unassessed_value = NA, below).
#' dlbcl_sv = GAMBLR.results::get_combined_sv(these_samples_metadata = dlbcl_meta)
#'
#' # use the Tier 1 DLBCL list (includes almost all LymphGen features and more)
#' dlbcl_genes = GAMBLR.data::lymphoma_genes %>%
#'   filter(DLBCL_Tier == 1) %>%
#'   pull(Gene)
#'
#' # genes affected by aSHM, from the curated aSHM regions (not all are in the
#' # Tier 1 DLBCL list)
#' ashm_genes = unique(GAMBLR.data::grch37_ashm_regions$gene)
#' ashm_genes = ashm_genes[ashm_genes %in% dlbcl_genes]
#'
#' # With this MAF, a gene's non-coding indicator (1) means a silent or splice
#' # region mutation in the first 4 kb of the gene. That's narrower than
#' # LymphGen's Synon feature, which also counts 5' UTR mutations, and genes
#' # whose coding sequence starts more than 4 kb from the TSS can't score at
#' # all. Leave out noncoding_window to count silent mutations anywhere in
#' # the gene instead.
#' assembled = assemble_genetic_features(
#'   unannotated_maf = dlbcl_maf_with_silent,
#'   genes_coding = dlbcl_genes,
#'   genes_noncoding = ashm_genes,
#'   noncoding_window = c(0, 4000),
#'   these_samples_metadata = dlbcl_meta,
#'   sv_data = dlbcl_sv
#' )
#'
#' # The same matrix with copy number features added. The default
#' # get_cn_segments() reads the central merge, with the best available
#' # segments for each sample (genome or exome).
#' dlbcl_segs = GAMBLR.results::get_cn_segments(these_samples_metadata = dlbcl_meta)
#'
#' # Record which samples have each data type (ssm_available, sv_available,
#' # cn_available), so that samples without copy number data can be marked
#' # NA rather than counted as having no copy number change.
#' dlbcl_meta = GAMBLR.results::annotate_data_availability(dlbcl_meta)
#'
#' # - cnv_features: the core copy number features (arm-level and focal
#' #   gains and losses, e.g. 6q_loss, REL_gain, CDKN2A_loss), one column
#' #   each: 0 no change, 1 single-copy change, 2 larger change
#' # - cnv_args: call them on the copy number scale, relative to each
#' #   sample's modal copy number, so that whole-genome doubling doesn't read
#' #   as gains everywhere
#' # - unassessed_value = NA: samples without copy number data (or without
#' #   SV calls or FISH) are NA in those columns
#' assembled_cn = assemble_genetic_features(
#'   unannotated_maf = dlbcl_maf_with_silent,
#'   genes_coding = dlbcl_genes,
#'   genes_noncoding = ashm_genes,
#'   noncoding_window = c(0, 4000),
#'   these_samples_metadata = dlbcl_meta,
#'   sv_data = dlbcl_sv,
#'   seg_data = dlbcl_segs,
#'   cnv_features = get_cnv_features(),
#'   cnv_args = list(value_scale = "CN", centering = "mode"),
#'   unassessed_value = NA
#' )
#'
#' # copy number columns, and how many samples of each seq_type have them
#' cn_cols = intersect(get_cnv_features()$name, colnames(assembled_cn))
#' seq_type = dlbcl_meta$seq_type[match(rownames(assembled_cn), dlbcl_meta$sample_id)]
#' table(seq_type, cn_assessed = !is.na(assembled_cn[[cn_cols[1]]]))
#' # e.g. the frequency of each copy number loss or gain among assessed samples
#' sort(colMeans(assembled_cn[, cn_cols] > 0, na.rm = TRUE), decreasing = TRUE)[1:10]
#' }
assemble_genetic_features <- function(unannotated_maf,
                                     genes_coding,
                                     genes_noncoding,
                                     noncoding_window = NULL,
                                     noncoding_maf = NULL,
                                     noncoding_classes = NULL,
                                     genes_hotspot = c("MYD88"),
                                     genes_driver = c("CD79B","EZH2","NOTCH1","NOTCH2"),
                                     gene_reporting_policy = NULL,
                                     encoding_policy = list(coding=2,driver=2,noncoding=1,sv=2),
                                     these_samples_metadata = NULL,
                                     sv_from_metadata = c(BCL2="bcl2_ba", BCL6="bcl6_ba", MYC="myc_ba"),
                                     sv_positive_values = "POS",
                                     sv_data = NULL,
                                     seg_data = NULL,
                                     cnv_features = NULL,
                                     cnv_args = list(),
                                     lof_features = NULL,
                                     ashm_regions = NULL,
                                     ashm_counts = NULL,
                                     ashm_encoding = "count",
                                     unassessed_value = 0,
                                     genome_build = "grch37",
                                     verbose = FALSE,
                                     return_everything = FALSE
                                     ){
  these_samples_metadata = drop_mrna_samples(these_samples_metadata,
                                             "assemble_genetic_features")
  # aSHM regions are counted from the MAF as given: the non-coding filtering
  # below can replace unannotated_maf with a subset of its rows
  ashm_maf = unannotated_maf
  if(!ashm_encoding %in% c("count", "presence")){
    stop("ashm_encoding must be \"count\" or \"presence\"")
  }
  # to remove redundancy, we will drop all GENE_other for
  # the genes in genes_driver
  # to remove redundancy, we will drop all GENE_driver for
  # the genes in genes_hotspot
  #
  # Defaults are for LymphGen based on the description in this document
  # https://llmpp.ccr.cancer.gov/lymphgen/LymphGenInstructions.pdf?v=1771002307
  # EZH2: SET domain
  # 
  # 
  .validate_gene_reporting_policy(gene_reporting_policy)
  policy_genes = unique(unlist(gene_reporting_policy))
  overlap = intersect(policy_genes, c(genes_hotspot, genes_driver))
  if(length(overlap) > 0){
    stop(paste0("genes can't be both in gene_reporting_policy and in ",
                "genes_hotspot or genes_driver: ",
                paste(overlap, collapse = ", ")))
  }
  # genes reported per alias keep their alias columns rather than being
  # collapsed into one gene column
  alias_genes = unique(unlist(gene_reporting_policy[c("detailed", "maximal", "truncating")]))
  # the MAF's own genome_build attribute, unless genome_build is given; it's
  # passed on explicitly because combining MAFs (e.g. with rbind or
  # bind_rows, as below) drops the attribute
  if(missing(genome_build) && !is.null(get_genome_build(unannotated_maf))){
    genome_build = get_genome_build(unannotated_maf)
  }
  use_window = !is.null(noncoding_window) && length(genes_noncoding) > 0
  if(use_window && (!is.numeric(noncoding_window) || length(noncoding_window) != 2)){
    stop("noncoding_window must be c(start, end), in bp relative to the TSS")
  }
  if(!is.null(noncoding_classes)){
    if(!is.character(noncoding_classes) || length(noncoding_classes) == 0){
      stop("noncoding_classes must be a character vector of Variant_Classification values")
    }
    coding_given = intersect(noncoding_classes, GAMBLR.helpers::vc_nonSynonymous)
    if(length(coding_given) > 0){
      stop("noncoding_classes can't include coding classes: ", paste(coding_given, collapse = ", "))
    }
  }
  if(!is.null(noncoding_maf) || use_window || !is.null(noncoding_classes)){
    # coding mutations come from unannotated_maf; non-coding ones from
    # noncoding_maf if given, otherwise also from unannotated_maf
    maf = as.data.frame(unannotated_maf)
    was_maf_data = inherits(unannotated_maf, "maf_data")
    coding_rows = maf[maf$Variant_Classification %in% GAMBLR.helpers::vc_nonSynonymous, , drop = FALSE]
    noncoding_source = if(is.null(noncoding_maf)) maf else as.data.frame(noncoding_maf)
    noncoding_rows = noncoding_source[!noncoding_source$Variant_Classification %in%
                                        GAMBLR.helpers::vc_nonSynonymous, , drop = FALSE]
    if(!is.null(noncoding_classes)){
      # only these classes count as non-coding mutations, except mutations
      # in a curated region of a curated gene (e.g. NFKBIZ_UTR, a 3' UTR
      # region), which must stay available for annotation. Other non-coding
      # mutations in those genes (e.g. SGK1 introns) follow noncoding_classes.
      keep = noncoding_rows$Variant_Classification %in% noncoding_classes
      curated_genes = unique(c(genes_hotspot, genes_driver, policy_genes))
      in_curated = which(!keep & noncoding_rows$Hugo_Symbol %in% curated_genes)
      if(length(in_curated) > 0){
        candidates = noncoding_rows[in_curated, , drop = FALSE]
        candidates$.row = in_curated
        annotated = as.data.frame(annotate_curated_drivers(maf_data = candidates,
                                                           genes_of_interest = curated_genes,
                                                           genome_build = genome_build))
        keep[annotated$.row[grepl("_driver$", annotated$driver_alias)]] = TRUE
      }
      if(verbose){
        message("noncoding_classes: kept ", sum(keep), " of ", nrow(noncoding_rows),
                " non-coding mutations (", paste(noncoding_classes, collapse = ", "),
                ", plus any in curated non-coding regions)")
      }
      noncoding_rows = noncoding_rows[keep, , drop = FALSE]
    }
    if(use_window){
      # only non-coding mutations in each gene's TSS window count for it,
      # assigned to genes by position
      windowed = subset_ssm_by_tss(noncoding_rows, genes = genes_noncoding,
                                   start = noncoding_window[1], end = noncoding_window[2],
                                   genome_build = genome_build)
      if(verbose){
        message("noncoding_window: kept ", nrow(windowed), " of ", nrow(noncoding_rows),
                " non-coding mutations, in the windows of ",
                length(unique(windowed$tss_gene)), " genes")
      }
      windowed$Hugo_Symbol = windowed$tss_gene
      noncoding_rows = as.data.frame(windowed)[, setdiff(colnames(windowed),
                                                         c("tss_gene", "tss_distance")), drop = FALSE]
    }
    unannotated_maf = as.data.frame(dplyr::bind_rows(coding_rows, noncoding_rows))
    # rebuild a maf_data input (combining drops its class and genome_build)
    if(was_maf_data){
      unannotated_maf = create_maf_data(unannotated_maf, .maf_data_build(genome_build))
    }
  }
  if(verbose){
    message("Annotating hotspots and drivers using annotate_curated_drivers...")
  }
  annotated_maf= annotate_curated_drivers(maf_data = unannotated_maf,
                                           genes_of_interest = unique(c(genes_hotspot,
                                                                        genes_driver,
                                                                        policy_genes)),
                                           genome_build = genome_build)
  genes_full = unique(c(genes_coding, genes_hotspot, genes_driver, policy_genes))
  if(verbose){
    message("Summarizing mutation status into a wide matrix with summarise_mutation_status...")
    message("encoding policy: coding=", encoding_policy$coding, ", driver=", encoding_policy$driver, ", noncoding=", encoding_policy$noncoding)
  }
  mut_status = summarise_mutation_status(
    annotated_maf,
    genes_coding = genes_coding,
    genes_noncoding = genes_noncoding,
    gene_reporting_policy = gene_reporting_policy,
    encoding_policy = encoding_policy,
    these_samples_metadata = these_samples_metadata
  )
  collapse_genes = setdiff(genes_full, genes_hotspot)
  collapse_genes = setdiff(collapse_genes, genes_driver)
  collapse_genes = setdiff(collapse_genes, alias_genes)
  
  
  status_collapse  = collapse_columns_by_regex(
    mut_status,
    genes = collapse_genes,
    suffix = ""
  )
  drop_other = paste0(genes_driver,"_other")
  status_collapse = status_collapse %>% dplyr::select(-any_of(drop_other))
  # a gene of genes_hotspot keeps GENE_hotspot and GENE_other, so GENE_driver
  # would double count it. The hotspot alias is only given where the gene's
  # curated entries are hotspots: where a region covers the hotspot (e.g.
  # EZH2's Y646 inside EZH2_SET) the alias is GENE_driver instead, and dropping
  # it would silently lose every one of that gene's driver mutations
  if(length(genes_hotspot) > 0){
    no_hotspot_column = genes_hotspot[
      paste0(genes_hotspot, "_driver") %in% colnames(status_collapse) &
      !paste0(genes_hotspot, "_hotspot") %in% colnames(status_collapse)]
    if(length(no_hotspot_column) > 0){
      stop("genes_hotspot gene(s) with curated driver mutations but no hotspot ",
           "column: ", paste(no_hotspot_column, collapse = ", "),
           ". Their curated entries aren't hotspots (a region covering the ",
           "hotspot annotates as the region), so there is nothing to split ",
           "them against. Put them in genes_driver to keep only their driver ",
           "mutations, leave them out of both to count any coding mutation, ",
           "or use return_everything = TRUE for the separate _driver and ",
           "_other columns.")
    }
  }
  drop_driver = paste0(genes_hotspot,"_driver")
  status_collapse = status_collapse %>% dplyr::select(-any_of(drop_driver))

  driver_cols <- grep("_driver$", colnames(status_collapse), value = TRUE)
  if (length(driver_cols) > 0) {
    new_names <- sub("_driver$", "", driver_cols)
    status_collapse <- status_collapse %>%
      dplyr::rename(!!!setNames(driver_cols, new_names))
  }

  if (!is.null(sv_from_metadata) &&
      (!is.null(these_samples_metadata) || !is.null(sv_data))) {
    if (any(grepl("_SV$", names(sv_from_metadata)))) {
      mapping <- as.list(sv_from_metadata)
    } else {
      mapping <- setNames(as.list(sv_from_metadata), paste0(names(sv_from_metadata), "_SV"))
    }
    if (is.null(sv_data)) {
      sv_mat <- encode_sv_status(
        mat = status_collapse,
        metadata = these_samples_metadata,
        mapping = mapping,
        positive_values = sv_positive_values,
        encoding_policy = list(positive = encoding_policy$sv, negative = 0),
        verbose = verbose
      )
    } else {
      # union of SV calls and metadata (e.g. FISH), so either fills in the other
      sample_ids <- rownames(status_collapse)
      genes <- sub("_SV$", "", names(mapping))
      from_calls <- .sv_genes_from_calls(sv_data, sample_ids, genes, genome_build, verbose)
      sv_mat <- as.data.frame(status_collapse)
      for (col_name in names(mapping)) {
        gene <- sub("_SV$", "", col_name)
        field <- mapping[[col_name]]
        from_meta <- character(0)
        if (!is.null(these_samples_metadata)) {
          if (field %in% colnames(these_samples_metadata)) {
            from_meta <- as.character(these_samples_metadata$sample_id[
              these_samples_metadata[[field]] %in% sv_positive_values])
          } else {
            warning(paste0("metadata has no ", field, " column; ", col_name,
                           " is from sv_data only"))
          }
        }
        if (verbose) {
          message(col_name, ": ", sum(sample_ids %in% from_meta), " positive from metadata, ",
                  sum(sample_ids %in% from_calls[[gene]]), " from sv_data, ",
                  sum(sample_ids %in% intersect(from_meta, from_calls[[gene]])), " in both")
        }
        sv_mat[[col_name]] <- ifelse(sample_ids %in% union(from_meta, from_calls[[gene]]),
                                     encoding_policy$sv, 0)
      }
    }
    for (col_name in names(mapping)) {
      if (col_name %in% colnames(sv_mat) && all(sv_mat[[col_name]] == 0, na.rm = TRUE)) {
        warning(paste("SV encoding: no POS values found for", col_name))
      }
    }
    status_collapse <- sv_mat
  }

  # aSHM region features, joined by sample. They come from the same SSM data as
  # the mutation columns, so they're added before mutation_cols is taken
  if(!is.null(ashm_counts) || !is.null(ashm_regions)){
    sample_ids <- rownames(status_collapse)
    if(is.null(ashm_counts)){
      if(verbose){
        message("Counting mutations in aSHM regions with count_ashm_mutations...")
      }
      ashm_counts <- count_ashm_mutations(
        maf_data = ashm_maf,
        regions = ashm_regions,
        these_samples_metadata = data.frame(sample_id = sample_ids),
        verbose = verbose
      )
    }
    ashm_counts <- as.data.frame(ashm_counts)
    clash <- intersect(colnames(ashm_counts), colnames(status_collapse))
    if(length(clash) > 0){
      stop("aSHM region feature names clash with mutation or SV columns: ",
           paste(clash, collapse = ", "))
    }
    ashm_counts <- ashm_counts[match(sample_ids, rownames(ashm_counts)), ,
                               drop = FALSE]
    ashm_counts[is.na(ashm_counts)] <- 0
    if(ashm_encoding == "presence"){
      ashm_counts[] <- lapply(ashm_counts, function(x)
        ifelse(x > 0, encoding_policy$noncoding, 0))
    }
    rownames(ashm_counts) <- sample_ids
    status_collapse <- cbind(as.data.frame(status_collapse), ashm_counts)
  }

  sv_cols = intersect(names(.sv_column_mapping(sv_from_metadata)), colnames(status_collapse))
  mutation_cols = setdiff(colnames(status_collapse), sv_cols)

  # copy number features, joined by sample
  cnv_status = NULL
  if (!is.null(seg_data)) {
    sample_ids <- rownames(status_collapse)
    cnv_meta <- if (is.null(these_samples_metadata)) data.frame(sample_id = sample_ids) else
      these_samples_metadata
    cnv_call <- utils::modifyList(list(
      seg_data = seg_data,
      cnv_features = cnv_features,
      these_samples_metadata = cnv_meta,
      genome_build = if (!is.null(get_genome_build(seg_data))) get_genome_build(seg_data) else genome_build,
      # each sample on its own scale (absolute copy number on CN, relative on the log ratio), as GAMBLR calls copy
      # number elsewhere; a single classifier feature set keeps its own conventions (see segmented_data_to_cnv_status)
      value_scale = "auto"
    ), cnv_args)
    cnv_call$output_format <- "matrix"
    if (verbose) {
      message("Calling copy number features with segmented_data_to_cnv_status...")
    }
    cnv_status <- as.data.frame(do.call(segmented_data_to_cnv_status, cnv_call))
    clash <- intersect(colnames(cnv_status), colnames(status_collapse))
    if (length(clash) > 0) {
      stop("copy number feature names clash with mutation or SV columns: ",
           paste(clash, collapse = ", "))
    }
    cnv_cols <- colnames(cnv_status)
    cnv_status <- cnv_status[match(sample_ids, rownames(cnv_status)), , drop = FALSE]
    cnv_status[is.na(cnv_status)] <- 0
    rownames(cnv_status) <- sample_ids
    status_collapse <- cbind(as.data.frame(status_collapse), cnv_status)
  }

  # union ("deletion or truncating mutation") features for two-hit tumour
  # suppressors. Exome copy number calling misses focal deep deletions, so a
  # deletion-only feature is under-called in capture data while truncating
  # mutations are not; combining the two makes the locus comparable across
  # platforms. The union replaces both constituents so the locus is counted
  # once.
  lof_cols <- character(0)
  if (!is.null(lof_features)) {
    spec <- .validate_lof_features(lof_features)
    sample_ids <- rownames(status_collapse)
    amaf <- as.data.frame(annotated_maf)
    status_collapse <- as.data.frame(status_collapse)
    drop_cols <- character(0)
    for (nm in names(spec)) {
      genes <- spec[[nm]]$genes
      cnv_names <- intersect(spec[[nm]]$cnv, colnames(status_collapse))
      missing_cnv <- setdiff(spec[[nm]]$cnv, colnames(status_collapse))
      if (length(missing_cnv) > 0) {
        warning("lof_features: no copy number column(s) ",
                paste(missing_cnv, collapse = ", "), " for ", nm,
                " -- its union feature uses truncating mutations only. Is ",
                "the feature in cnv_features, and was seg_data given?")
      }
      # the gene's own mutation columns: the collapsed gene column and any
      # GENE_<suffix> column (e.g. GENE_trunc, GENE_driver, GENE_other)
      gene_cols <- intersect(
        c(genes, grep(paste0("^(", paste(genes, collapse = "|"), ")_"),
                      mutation_cols, value = TRUE)),
        colnames(status_collapse)
      )
      if (length(cnv_names) == 0 && length(gene_cols) == 0) {
        warning("lof_features: neither a copy number nor a mutation column ",
                "found for ", nm, "; no ", nm, "_LOF column produced")
        next
      }
      trunc_samples <- unique(amaf$Tumor_Sample_Barcode[
        amaf$Hugo_Symbol %in% genes &
          amaf$Variant_Classification %in% vc_truncating])
      mut_hit <- as.integer(sample_ids %in% trunc_samples) *
        encoding_policy$coding
      cn_hit <- rep(0, length(sample_ids))
      for (cc in cnv_names) {
        cn_hit <- pmax(cn_hit, as.numeric(status_collapse[[cc]]), na.rm = TRUE)
      }
      out <- paste0(nm, "_LOF")
      if (out %in% colnames(status_collapse)) {
        stop("lof_features: column ", out, " already exists")
      }
      status_collapse[[out]] <- pmax(mut_hit, cn_hit, na.rm = TRUE)
      lof_cols <- c(lof_cols, out)
      drop_cols <- c(drop_cols, cnv_names, gene_cols)
      if (verbose) {
        message(out, ": ", sum(status_collapse[[out]] > 0), " positive -- ",
                sum(mut_hit > 0), " with a truncating mutation in ",
                paste(genes, collapse = "/"), ", ", sum(cn_hit > 0),
                " by copy number (",
                if (length(cnv_names)) paste(cnv_names, collapse = ", ")
                else "no copy number feature", "), ",
                sum(mut_hit > 0 & cn_hit > 0), " by both; replacing ",
                length(c(cnv_names, gene_cols)), " column(s): ",
                paste(c(cnv_names, gene_cols), collapse = ", "))
      }
    }
    drop_cols <- unique(drop_cols)
    status_collapse <- status_collapse[, !colnames(status_collapse) %in%
                                         drop_cols, drop = FALSE]
    # the dropped constituents must not be referred to by the unassessed
    # bookkeeping below, and the union columns get their own entry
    mutation_cols <- setdiff(mutation_cols, drop_cols)
    if (!is.null(cnv_status)) cnv_cols <- setdiff(cnv_cols, drop_cols)
  }

  # samples whose data of a type wasn't assessed get unassessed_value
  # (default 0, as if assessed with no event; NA marks them)
  if (!identical(unassessed_value, 0)) {
    sample_ids <- rownames(status_collapse)
    meta <- these_samples_metadata
    available <- function(column) {
      if (is.null(meta) || !column %in% colnames(meta)) return(NULL)
      stats::setNames(meta[[column]] %in% TRUE, as.character(meta$sample_id))[sample_ids]
    }
    unassessed <- list()
    # mutations: only known from an ssm_available column
    ssm <- available("ssm_available")
    if (!is.null(ssm)) unassessed$mutation <- list(cols = mutation_cols, rows = !ssm)
    # copy number: cn_available, otherwise samples without segments
    cn <- NULL
    if (!is.null(seg_data)) {
      cn <- available("cn_available")
      if (is.null(cn)) cn <- sample_ids %in% as.character(as.data.frame(seg_data)$ID)
      unassessed$cnv <- list(cols = cnv_cols, rows = !cn)
    }
    # union features: assessed when EITHER constituent was assessed, since
    # either arm on its own can make the locus positive
    if (length(lof_cols) > 0) {
      lof_assessed <- rep(FALSE, length(sample_ids))
      if (!is.null(ssm)) lof_assessed <- lof_assessed | ssm
      if (!is.null(cn)) lof_assessed <- lof_assessed | cn
      if (is.null(ssm) && is.null(cn)) lof_assessed <- rep(TRUE, length(sample_ids))
      unassessed$lof <- list(cols = lof_cols, rows = !lof_assessed)
    }
    # SVs: a FISH result, any SV call for the sample, or sv_available
    if (length(sv_cols) > 0) {
      sv_assessed <- rep(FALSE, length(sample_ids))
      sv_av <- available("sv_available")
      if (!is.null(sv_av)) sv_assessed <- sv_assessed | sv_av
      if (!is.null(sv_data)) {
        sv_assessed <- sv_assessed | sample_ids %in% as.character(as.data.frame(sv_data)$tumour_sample_id)
      }
      for (col_name in sv_cols) {
        field <- .sv_column_mapping(sv_from_metadata)[[col_name]]
        if (!is.null(meta) && field %in% colnames(meta)) {
          status <- as.character(meta[[field]][match(sample_ids, meta$sample_id)])
          fish <- !is.na(status) & status != "" & status != "NA"
          unassessed[[col_name]] <- list(cols = col_name, rows = !(sv_assessed | fish))
        } else {
          unassessed[[col_name]] <- list(cols = col_name, rows = !sv_assessed)
        }
      }
    }
    for (u in unassessed) {
      if (length(u$cols) > 0 && any(u$rows)) {
        status_collapse[u$rows, u$cols] <- unassessed_value
      }
      if (verbose && length(u$cols) > 0) {
        message(sum(u$rows), " sample(s) not assessed for ", length(u$cols),
                " column(s), e.g. ", u$cols[1])
      }
    }
  }

  if(return_everything){
    return(list(
      annotated_maf = annotated_maf,
      full_status = mut_status,
      collapsed_status = status_collapse,
      cnv_status = cnv_status
    ))
  }
  return(status_collapse)

}

# Normalise lof_features into list(name = list(genes = <chr>, cnv = <chr>)).
# Accepts the shorthand list(PTEN = "PTEN_loss") as well as the full
# list(LCOR = list(cnv = "C10orf12_loss", genes = c("LCOR", "C10orf12"))).
# Gene symbols default to the entry name expanded through its HGNC aliases,
# because a locus can be annotated under an old and a new symbol within one
# MAF (e.g. LCOR / C10orf12) and both must count.
.validate_lof_features <- function(lof_features) {
  if (!is.list(lof_features) || is.null(names(lof_features)) ||
      any(names(lof_features) == "")) {
    stop("lof_features must be a named list, e.g. list(PTEN = \"PTEN_loss\")")
  }
  lapply(stats::setNames(names(lof_features), names(lof_features)),
         function(nm) {
    entry <- lof_features[[nm]]
    if (is.character(entry)) entry <- list(cnv = entry)
    if (!is.list(entry) || is.null(entry$cnv) || !is.character(entry$cnv)) {
      stop("lof_features$", nm, " must be a character vector of copy number ",
           "feature names, or a list with a character `cnv` element")
    }
    genes <- if (is.null(entry$genes)) expand_gene_aliases(nm) else entry$genes
    if (!is.character(genes) || length(genes) == 0) {
      stop("lof_features$", nm, "$genes must be a character vector")
    }
    bad <- setdiff(names(entry), c("cnv", "genes"))
    if (length(bad) > 0) {
      stop("lof_features$", nm, " has unknown element(s): ",
           paste(bad, collapse = ", "))
    }
    list(genes = unique(genes), cnv = unique(entry$cnv))
  })
}

# sv_from_metadata as the named list of GENE_SV column -> metadata field, or
# an empty list for NULL
.sv_column_mapping <- function(sv_from_metadata) {
  if (is.null(sv_from_metadata)) return(list())
  if (any(grepl("_SV$", names(sv_from_metadata)))) return(as.list(sv_from_metadata))
  stats::setNames(as.list(sv_from_metadata), paste0(names(sv_from_metadata), "_SV"))
}

# For each gene, the samples with an SV rearranging it in sv_data, annotating
# sv_data with annotate_sv() first if it has no gene and partner columns. Only
# the gene column counts, with an annotated partner: the partner is the locus
# (e.g. IGH or the BCL6 super-enhancer) driving the gene, not a rearranged
# target itself, and SVs without a known partner are not counted.
.sv_genes_from_calls <- function(sv_data, sample_ids, genes, genome_build, verbose = FALSE) {
  sv_data <- as.data.frame(sv_data)
  if (!all(c("gene", "partner") %in% colnames(sv_data))) {
    if (verbose) {
      message("Annotating sv_data with annotate_sv...")
    }
    sv_data <- annotate_sv(sv_data, genome_build = genome_build)
  }
  sv_data <- sv_data[sv_data$tumour_sample_id %in% sample_ids, , drop = FALSE]
  lapply(setNames(genes, genes), function(gene) {
    unique(as.character(sv_data$tumour_sample_id[
      sv_data$gene %in% gene & !is.na(sv_data$partner)]))
  })
}



#' @title Summarize mutation status
#'
#' @description Build a wide sample-by-feature binary (or weighted) matrix from
#' an annotated MAF. Each column represents one feature — either a gene-level
#' summary or a specific mutation alias — and each cell contains a numeric
#' indicator defined by \code{encoding_policy} (0 = absent, non-zero = present).
#'
#' @details
#' ## Input requirements
#' The input must be the output of \code{\link{annotate_curated_drivers}}, which
#' adds the \code{driver_alias}, \code{mutation_alias}, \code{mutation_alias_all},
#' and \code{hotspot_alias} columns used here.
#'
#' ## Column naming conventions
#' The function produces columns named \code{GENE_suffix}, where the suffix
#' depends on the gene's reporting policy:
#'
#' \describe{
#'   \item{\code{GENE_coding}}{Any non-synonymous mutation in the gene
#'     (\code{Variant_Classification} in \code{vc_nonSynonymous}; the base
#'     indicator). Silent, UTR and Flank mutations are only counted in
#'     \code{GENE_noncoding}. Produced for genes with no driver annotations, genes under
#'     the \code{coding} policy, genes under the \code{detailed} policy that
#'     lack alias annotations (fallback), and genes under the \code{maximal}
#'     policy.}
#'   \item{\code{GENE_driver} / \code{GENE_other}}{Produced for genes that have
#'     driver alias annotations (e.g. \code{MYD88_L265P}, \code{MYD88_other}).
#'     \code{_driver} columns reflect the specific annotated driver alias;
#'     \code{_other} is the catch-all for unannotated mutations.}
#'   \item{Per-alias columns (e.g. \code{EZH2_Y641}, \code{EZH2_other})}{
#'     Produced for genes under the \code{detailed} or \code{maximal} policy
#'     when \code{mutation_alias_all} or \code{hotspot_alias} entries exist.}
#'   \item{\code{GENE_noncoding}}{Produced when the gene appears in
#'     \code{genes_noncoding}. Counts mutations with
#'     \code{Variant_Classification} NOT in \code{vc_nonSynonymous} (i.e.
#'     Silent, UTR, Flank). The input MAF must include these classes.}
#'   \item{\code{GENE_any}}{Produced only for genes under the \code{maximal}
#'     policy. The element-wise maximum across all \code{GENE_*} columns for
#'     that gene, including \code{GENE_noncoding} when the gene is also in
#'     \code{genes_noncoding}.}
#' }
#'
#' ## Default reporting behaviour
#' Genes with driver alias annotations (i.e. \code{driver_alias} contains a
#' \code{_driver} suffix entry) produce \code{GENE_driver}/\code{GENE_other}
#' columns and do \strong{not} get a \code{GENE_coding} column. Genes without
#' driver annotations produce only \code{GENE_coding}. Use
#' \code{gene_reporting_policy} to override this per gene.
#'
#' ## Policy interactions with \code{genes_coding}
#' Genes listed under any \code{gene_reporting_policy} key are automatically
#' added to the internal coding gene universe regardless of whether they appear
#' in \code{genes_coding}. This means you do not need to manually add policy
#' genes to \code{genes_coding}.
#'
#' @param annotated_maf A data frame in MAF format produced by
#'   \code{\link{annotate_curated_drivers}}. Must include \code{Hugo_Symbol},
#'   \code{Tumor_Sample_Barcode}, \code{Variant_Classification},
#'   \code{driver_alias}, \code{mutation_alias}, \code{mutation_alias_all},
#'   and \code{hotspot_alias}.
#' @param genes_coding Optional character vector of genes for which to produce
#'   \code{GENE_coding} or driver-alias columns. Defaults to all Tier 1
#'   lymphoma genes. Genes from \code{gene_reporting_policy} are unioned into
#'   this set automatically.
#' @param genes_noncoding Optional character vector of genes for which to also
#'   count non-coding mutations. Produces a \code{GENE_noncoding} column.
#'   When \code{noncoding_maf} is \code{NULL}, non-coding mutations are taken
#'   from \code{annotated_maf} by excluding rows whose
#'   \code{Variant_Classification} is in \code{vc_nonSynonymous} (Silent, UTR,
#'   Flank), so the input MAF must include those classes. When
#'   \code{noncoding_maf} is provided, all rows in that MAF for genes in
#'   \code{genes_noncoding} are counted regardless of
#'   \code{Variant_Classification}. Default \code{NULL} (no non-coding
#'   columns).
#' @param noncoding_maf Optional MAF data frame supplying non-coding mutations
#'   separately from \code{annotated_maf}. Must contain at least
#'   \code{Hugo_Symbol} and \code{Tumor_Sample_Barcode}. Intended for
#'   region-restricted non-coding mutation sets (e.g. aSHM hotspot windows)
#'   where extracting non-coding variants for all genes from a single MAF
#'   would be inefficient. When provided, every row whose \code{Hugo_Symbol}
#'   is in \code{genes_noncoding} contributes to the \code{GENE_noncoding}
#'   count; no \code{Variant_Classification} filter is applied. Ignored if
#'   \code{genes_noncoding} is \code{NULL}. Default \code{NULL}.
#' @param gene_reporting_policy Optional named list controlling per-gene column
#'   output. Valid keys:
#'   \describe{
#'     \item{\code{detailed}}{Produce per-alias columns (from
#'       \code{mutation_alias_all} and \code{hotspot_alias}) plus a
#'       \code{GENE_other} catch-all for mutations that match no alias.
#'       Genes with no alias data at all fall back to \code{_coding} with a
#'       warning.}
#'     \item{\code{coding}}{Produce only \code{GENE_coding}, suppressing
#'       driver-alias columns. Useful to coarsen a gene that has driver
#'       annotations but where you do not want alias-level resolution.}
#'     \item{\code{maximal}}{Produce the full column set: \code{GENE_coding},
#'       per-alias columns, \code{GENE_driver}/\code{GENE_other}, and
#'       \code{GENE_any}. If the gene is also in \code{genes_noncoding},
#'       \code{GENE_noncoding} is included in \code{GENE_any}.}
#'     \item{\code{truncating}}{Produce \code{GENE_trunc} (truncating
#'       mutations: those matching the gene's curated \code{GENE_trunc} alias,
#'       which can include splice-region or start-loss changes, plus any
#'       \code{vc_truncating} class) and \code{GENE_nontrunc} (every other
#'       coding mutation: missense, in-frame and the rest), each encoded with
#'       \code{encoding_policy$coding}. No \code{GENE_coding}, driver or
#'       hotspot columns are made for these genes. Works for any gene, with or
#'       without curated aliases.}
#'   }
#'   A gene may appear under only one key. Default \code{NULL} (all genes use
#'   the default driver/coding behaviour).
#' @param genes_drop_unannotated Optional character vector of genes for which
#'   the catch-all \code{GENE_other} column should be removed from the output.
#'   Shorthand for \code{gene_drop_policy = list(unannotated = ...)}.
#'   Mutually exclusive with \code{gene_drop_policy}.
#' @param gene_drop_policy Optional named list with keys \code{all} and/or
#'   \code{unannotated}. \code{all}: remove every \code{GENE_*} column for the
#'   listed genes. \code{unannotated}: remove only the \code{GENE_other}
#'   catch-all column. Mutually exclusive with \code{genes_drop_unannotated}.
#' @param genes_use_counts Optional character vector of gene symbols for which
#'   every \code{GENE_*} column reports the raw number of distinct mutation
#'   occurrences observed in that sample, instead of the fixed
#'   \code{encoding_policy} value. For example, if a sample has 3 separate
#'   \code{KMT2D_trunc} mutations, \code{KMT2D_trunc} is \code{3} for that
#'   sample rather than \code{encoding_policy$driver}. Genes not listed here
#'   are unaffected and continue to use \code{encoding_policy} as usual. Under
#'   the \code{maximal} policy, \code{GENE_any} is still the element-wise
#'   maximum across that gene's columns, so it becomes the largest single
#'   per-feature count rather than a binary indicator. Default \code{NULL}
#'   (all genes use \code{encoding_policy}).
#' @param encoding_policy Named list of numeric values for each indicator type.
#'   Default \code{list(coding = 2, noncoding = 1, driver = 2)}. Setting all
#'   values to 1 produces a standard binary 0/1 matrix.
#' @param use_all_aliases Logical. If \code{TRUE} (default), per-alias columns
#'   are built from \code{mutation_alias_all} (semicolon-separated specific
#'   aliases, no catch-alls). If \code{FALSE}, uses \code{mutation_alias}
#'   (which may contain \code{GENE_other} catch-all values and produce fewer
#'   specific alias columns).
#' @param include_hotspot_alias Logical. If \code{TRUE} (default), also builds
#'   alias columns from \code{hotspot_alias} for genes under the \code{detailed}
#'   or \code{maximal} policy, and for all other annotated genes via a separate
#'   \code{hotspot_count} table. Default \code{TRUE}.
#' @param verbose Logical. If \code{TRUE}, prints messages about which policy
#'   and drop decisions are being applied. Default \code{FALSE}.
#' @param these_samples_metadata Optional data frame with a \code{sample_id}
#'   column defining the complete sample universe. When supplied: (1) any
#'   \code{Tumor_Sample_Barcode} in the MAF that is absent from
#'   \code{sample_id} is dropped with a warning; (2) every \code{sample_id}
#'   present in the metadata receives a row in the output, filled with 0 for
#'   all features if no mutations were observed. Default \code{NULL} (sample
#'   universe derived from the MAF).
#'
#' @return A data frame with one row per sample (row names = sample IDs) and
#'   one column per feature. Cell values are 0 (absent) or a positive integer
#'   set by \code{encoding_policy}. Column types that may appear:
#'   \code{GENE_coding}, \code{GENE_noncoding}, \code{GENE_driver},
#'   \code{GENE_other}, per-alias columns (e.g. \code{EZH2_Y641}),
#'   \code{GENE_any} (maximal policy only).
#'
#' @import dplyr tidyr
#' @export
#'
#' @examples
#' \dontrun{
#' # Basic usage: default Tier 1 genes, driver-alias columns where available
#' maf = GAMBLR.open::get_coding_ssm(
#'   these_samples_metadata = GAMBLR.open::get_gambl_metadata(),
#'   this_seq_type = "capture"
#' )
#' maf_anno = annotate_curated_drivers(maf)
#' mat = summarise_mutation_status(maf_anno)
#' # Each row is a sample; columns like MYD88_L265P, MYD88_other, TP53_coding
#' mat[1:5, 1:8]
#' }
#'
#' \dontrun{
#' # Per-gene reporting policies:
#' #   EZH2 -> maximal: gets _coding, per-alias, _driver, _other, _any columns
#' #   MYD88 -> detailed: gets only per-alias columns (MYD88_L265P, etc.)
#' #   NOTCH1 -> coding: collapses everything to a single NOTCH1_coding column
#' # Genes not listed (TP53, KMT2D, ...) use default driver/coding behaviour.
#' # Drop the unannotated catch-all for KMT2D to keep only annotated drivers.
#' maf_anno = annotate_curated_drivers(GAMBLR.open::get_coding_ssm())
#' mat = summarise_mutation_status(
#'   maf_anno,
#'   gene_reporting_policy = list(
#'     maximal  = c("EZH2"),
#'     detailed = c("MYD88"),
#'     coding   = c("NOTCH1")
#'   ),
#'   gene_drop_policy = list(unannotated = c("KMT2D"))
#' )
#' grep("EZH2", colnames(mat), value = TRUE)
#' # [1] "EZH2_coding" "EZH2_Y641"  "EZH2_A677"  "EZH2_driver" "EZH2_other" "EZH2_any"
#' }
#'
#' \dontrun{
#' # Non-coding mutations for aSHM target genes.
#' # The input MAF must include non-coding variant classes (Silent, UTR, Flank).
#' maf_full = GAMBLR.open::get_ssm_by_samples(
#'   these_samples_metadata = GAMBLR.open::get_gambl_metadata(),
#'   coding_only = FALSE
#' )
#' maf_anno = annotate_curated_drivers(maf_full)
#' mat = summarise_mutation_status(
#'   maf_anno,
#'   genes_noncoding = c("PIM1", "SOCS1", "BCL6"),
#'   # use binary encoding for all indicator types
#'   encoding_policy = list(coding = 1, noncoding = 1, driver = 1)
#' )
#' # PIM1_coding: any coding mutation in PIM1
#' # PIM1_noncoding: Silent/UTR/Flank mutations in PIM1
#' grep("PIM1", colnames(mat), value = TRUE)
#' }
#'
#' \dontrun{
#' # Report raw occurrence counts for KMT2D instead of the encoding_policy
#' # value. A sample with 3 separate KMT2D_trunc mutations gets 3, not 2.
#' # All other genes are unaffected and still use encoding_policy.
#' mat = summarise_mutation_status(
#'   maf_anno,
#'   genes_use_counts = c("KMT2D")
#' )
#' }
#'
summarise_mutation_status = function(annotated_maf,
                                     genes_coding = NULL,
                                     genes_noncoding = NULL,
                                     noncoding_maf = NULL,
                                     gene_reporting_policy = NULL,
                                     genes_drop_unannotated = NULL,
                                     gene_drop_policy = NULL,
                                     encoding_policy = list(coding = 2, noncoding = 1, driver = 2),
                                     genes_use_counts = NULL,
                                     use_all_aliases = TRUE,
                                     include_hotspot_alias = TRUE,
                                     verbose = FALSE,
                                     these_samples_metadata = NULL){
  these_samples_metadata = drop_mrna_samples(these_samples_metadata,
                                             "summarise_mutation_status")

  # per-row "mutated" value: the raw occurrence count for genes listed in
  # genes_use_counts, otherwise the fixed encoding_policy value. Gene is
  # recovered from the variant name's prefix (e.g. "KMT2D_trunc" -> "KMT2D"),
  # which holds for both GENE_<suffix> columns and alias strings alike.
  resolve_mutated_value = function(variant, n, policy_value, genes_use_counts){
    if(is.null(genes_use_counts) || length(genes_use_counts) == 0){
      return(rep(policy_value, length(variant)))
    }
    gene = sub("_.*$", "", variant)
    ifelse(gene %in% genes_use_counts, n, policy_value)
  }

  if(is.null(genes_coding)){
    genes_coding = lymphoma_genes %>%
    dplyr::filter(FL_Tier==1 | MCL_Tier== 1 | BL_Tier==1 | DLBCL_Tier==1) %>%
    pull(Gene) %>%
    expand_gene_aliases()
  }

  # TODO similarly fill in counts for aSHM genes (should restrict to aSHM coordinates)

  .validate_gene_reporting_policy(gene_reporting_policy)
  if(is.null(gene_reporting_policy)){
    gene_reporting_policy = list()
  }
  detailed_genes = gene_reporting_policy$detailed
  if(is.null(detailed_genes)){
    detailed_genes = character(0)
  }
  coding_policy_genes = gene_reporting_policy$coding
  if(is.null(coding_policy_genes)){
    coding_policy_genes = character(0)
  }
  maximal_genes = gene_reporting_policy$maximal
  if(is.null(maximal_genes)){
    maximal_genes = character(0)
  }
  truncating_genes = gene_reporting_policy$truncating
  if(is.null(truncating_genes)){
    truncating_genes = character(0)
  }
  overlap = intersect(truncating_genes, c(detailed_genes, coding_policy_genes, maximal_genes))
  if(length(overlap) > 0){
    stop(paste0("Genes cannot be in gene_reporting_policy$truncating and another policy: ", paste(overlap, collapse=", ")))
  }
  overlap = intersect(detailed_genes, coding_policy_genes)
  if(length(overlap) > 0){
    stop(paste0("Genes cannot be in both gene_reporting_policy$detailed and $coding: ", paste(overlap, collapse=", ")))
  }
  overlap = intersect(maximal_genes, union(detailed_genes, coding_policy_genes))
  if(length(overlap) > 0){
    stop(paste0("Genes cannot be in gene_reporting_policy$maximal and another policy: ", paste(overlap, collapse=", ")))
  }

  if(verbose){
    if(length(detailed_genes) > 0){
      message("Will keep detailed (alias-level) columns for genes: ", paste(detailed_genes, collapse = ", "))
      message("Will drop _driver/_other columns for genes: ", paste(detailed_genes, collapse = ", "))
    }
    if(length(coding_policy_genes) > 0){
      message("Will keep _coding columns (and drop driver/other and detailed) for genes: ", paste(coding_policy_genes, collapse = ", "))
    }
    if(length(maximal_genes) > 0){
      message("Will produce maximal columns (_coding, _driver, _other, aliases, _any) for genes: ", paste(maximal_genes, collapse = ", "))
    }
    if(length(truncating_genes) > 0){
      message("Will produce _trunc and _nontrunc columns for genes: ", paste(truncating_genes, collapse = ", "))
    }
  }


  if(!is.null(genes_drop_unannotated) && !is.null(gene_drop_policy)){
    stop("Provide only one of genes_drop_unannotated or gene_drop_policy")
  }
  if(is.null(gene_drop_policy) && !is.null(genes_drop_unannotated)){
    gene_drop_policy = list(unannotated = genes_drop_unannotated)
  }
  if(is.null(gene_drop_policy)){
    gene_drop_policy = list()
  }
  if(!is.null(gene_drop_policy$all) && !is.null(gene_drop_policy$unannotated)){
    overlap = intersect(gene_drop_policy$all, gene_drop_policy$unannotated)
    if(length(overlap) > 0){
      stop(paste0("Genes cannot be in both gene_drop_policy$all and $unannotated: ", paste(overlap, collapse=", ")))
    }
  }


  # ── sample universe from metadata ─────────────────────────────────────────
  meta_sample_ids = NULL
  if (!is.null(these_samples_metadata)) {
    if (!"sample_id" %in% colnames(these_samples_metadata)) {
      stop("these_samples_metadata must contain a 'sample_id' column.")
    }
    meta_sample_ids = these_samples_metadata$sample_id
    extra = setdiff(unique(annotated_maf$Tumor_Sample_Barcode), meta_sample_ids)
    if (length(extra) > 0) {
      warning(
        length(extra), " Tumor_Sample_Barcode(s) in MAF absent from metadata; dropped."
      )
      annotated_maf = dplyr::filter(annotated_maf, Tumor_Sample_Barcode %in% meta_sample_ids)
    }
  }

  #expects the output of Annotate curated drivers
  if(!is.null(genes_noncoding) && length(genes_noncoding) > 0){

    noncoding_source = if (!is.null(noncoding_maf)) {
      dplyr::filter(noncoding_maf, Hugo_Symbol %in% genes_noncoding)
    } else {
      dplyr::filter(annotated_maf,
                    !Variant_Classification %in% vc_nonSynonymous,
                    Hugo_Symbol %in% genes_noncoding)
    }

    noncoding_count = noncoding_source %>%
      dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode) %>%
      dplyr::count(Hugo_Symbol, Tumor_Sample_Barcode, name = "n") %>%
      mutate(Variant=paste0(Hugo_Symbol,"_noncoding")) %>%
      dplyr::select(-Hugo_Symbol) %>%
      mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$noncoding, genes_use_counts)) %>%
      dplyr::select(-n) # will fill missing with 0 at the join stage

  }

  # coding (and driver/hotspot) counts use non-synonymous mutations only; other
  # classes (Silent, UTR, Flank) are counted separately as non-coding
  coding_maf = dplyr::filter(annotated_maf, Variant_Classification %in% vc_nonSynonymous)

  #separately count:
  # - coding variants
  # - drivers
  # - non-drivers
  # - each distinct hotspot

  # genes under any reporting policy must be in coding_maf so that detailed-policy
  # genes with no aliases can fall back to _coding and coding-policy genes are
  # always represented
  genes_coding = union(genes_coding,
                       union(detailed_genes, union(coding_policy_genes, union(maximal_genes, truncating_genes))))

  coding_maf = coding_maf %>%
    dplyr::filter(Hugo_Symbol %in% genes_coding) %>%
    strip_genomic_classes()

  

  # detailed_maf: detailed_genes only (used for skip_genes_coding fallback check)
  detailed_maf = coding_maf %>%
    dplyr::filter(Hugo_Symbol %in% detailed_genes)

  # alias_maf: detailed + maximal genes both get per-alias columns
  alias_genes = union(detailed_genes, maximal_genes)
  alias_maf = coding_maf %>%
    dplyr::filter(Hugo_Symbol %in% alias_genes)

  if(use_all_aliases && "mutation_alias_all" %in% colnames(alias_maf)){
    detailed_alias_long = alias_maf %>%
      dplyr::select(mutation_alias_all, Tumor_Sample_Barcode) %>%
      tidyr::separate_rows(mutation_alias_all, sep = ";") %>%
      dplyr::mutate(mutation_alias_all = trimws(mutation_alias_all)) %>%
      dplyr::filter(!is.na(mutation_alias_all), mutation_alias_all != "") %>%
      dplyr::rename(mutation_alias = mutation_alias_all)
  }else{
    detailed_alias_long = alias_maf %>%
      dplyr::select(mutation_alias, Tumor_Sample_Barcode) %>%
      dplyr::filter(!is.na(mutation_alias), mutation_alias != "")
  }

  if(include_hotspot_alias && "hotspot_alias" %in% colnames(alias_maf)){
    hotspot_alias_long = alias_maf %>%
      dplyr::select(hotspot_alias, Tumor_Sample_Barcode) %>%
      dplyr::filter(!is.na(hotspot_alias), hotspot_alias != "") %>%
      dplyr::rename(mutation_alias = hotspot_alias)
    detailed_alias_long = dplyr::bind_rows(detailed_alias_long, hotspot_alias_long)
  }

  detailed_driver_count = detailed_alias_long %>%
    dplyr::count(mutation_alias, Tumor_Sample_Barcode, name = "n") %>%
    rename(Variant=mutation_alias) %>%
    mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$driver, genes_use_counts)) %>%
    dplyr::select(-n) # will fill missing with 0 at the join stage

  driver_report_genes = dplyr::filter(coding_maf, grepl("_driver", driver_alias)) %>%
    pull(Hugo_Symbol) %>%
    unique()
  if(length(detailed_genes) > 0){
    driver_report_genes = setdiff(driver_report_genes, detailed_genes)
  }
  if(length(coding_policy_genes) > 0){
    driver_report_genes = setdiff(driver_report_genes, coding_policy_genes)
  }
  if(length(maximal_genes) > 0){
    driver_report_genes = setdiff(driver_report_genes, maximal_genes)
  }
  driver_report_genes = setdiff(driver_report_genes, truncating_genes)

  # truncating policy: GENE_trunc (curated GENE_trunc alias or a vc_truncating class) and GENE_nontrunc (the rest)
  truncating_count = NULL
  if(length(truncating_genes) > 0){
    tmaf = coding_maf %>% dplyr::filter(Hugo_Symbol %in% truncating_genes)
    if(nrow(tmaf) > 0){
      alias_all = if("mutation_alias_all" %in% colnames(tmaf)) as.character(tmaf$mutation_alias_all) else rep(NA_character_, nrow(tmaf))
      curated_trunc = mapply(function(a, g){
        !is.na(a) && paste0(g, "_trunc") %in% trimws(strsplit(a, ";")[[1]])
      }, alias_all, as.character(tmaf$Hugo_Symbol), USE.NAMES = FALSE)
      is_trunc = curated_trunc | tmaf$Variant_Classification %in% vc_truncating
      truncating_count = tmaf %>%
        dplyr::mutate(Variant = paste0(Hugo_Symbol, ifelse(is_trunc, "_trunc", "_nontrunc"))) %>%
        dplyr::count(Variant, Tumor_Sample_Barcode, name = "n") %>%
        dplyr::mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$coding, genes_use_counts)) %>%
        dplyr::select(-n)
    }
  }
  driver_count = coding_maf %>%
    dplyr::filter(Hugo_Symbol %in% driver_report_genes) %>%
    dplyr::select(driver_alias, Tumor_Sample_Barcode) %>%
    dplyr::count(driver_alias, Tumor_Sample_Barcode, name = "n") %>%
    rename(Variant=driver_alias) %>%
    mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$driver, genes_use_counts)) %>%
    dplyr::select(-n) # will fill missing with 0 at the join stage

  # maximal genes: count all driver_alias values (_driver and _other)
  maximal_driver_count = NULL
  if(length(maximal_genes) > 0){
    maximal_driver_count = coding_maf %>%
      dplyr::filter(Hugo_Symbol %in% maximal_genes,
                    !is.na(driver_alias), driver_alias != "") %>%
      dplyr::select(driver_alias, Tumor_Sample_Barcode) %>%
      dplyr::count(driver_alias, Tumor_Sample_Barcode, name = "n") %>%
      rename(Variant = driver_alias) %>%
      mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$driver, genes_use_counts)) %>%
      dplyr::select(-n)
  }

  hotspot_count = NULL
  if(include_hotspot_alias && "hotspot_alias" %in% colnames(annotated_maf)){
    hotspot_count = annotated_maf %>%
      dplyr::filter(!is.na(hotspot_alias), hotspot_alias != "",
                    !Hugo_Symbol %in% detailed_genes,
                    !Hugo_Symbol %in% maximal_genes,
                    !Hugo_Symbol %in% truncating_genes) %>%
      dplyr::select(hotspot_alias, Tumor_Sample_Barcode) %>%
      dplyr::count(hotspot_alias, Tumor_Sample_Barcode, name = "n") %>%
      rename(Variant=hotspot_alias) %>%
      mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$driver, genes_use_counts)) %>% # use driver encoding for hotspot
      dplyr::select(-n)
  }

  # only exclude detailed_genes that actually have alias coverage; genes with no
  # mutation_alias or hotspot_alias in the data fall back to _coding reporting.
  # use the same column that detailed_alias_long was built from: mutation_alias_all
  # when use_all_aliases is TRUE (mutation_alias may contain catch-all "_other"
  # values that produce no rows in detailed_alias_long)
  if (use_all_aliases && "mutation_alias_all" %in% colnames(detailed_maf)) {
    has_mutation_alias <- !is.na(detailed_maf$mutation_alias_all) &
      detailed_maf$mutation_alias_all != ""
  } else {
    has_mutation_alias <- !is.na(detailed_maf$mutation_alias) &
      detailed_maf$mutation_alias != ""
  }
  if (include_hotspot_alias && "hotspot_alias" %in% colnames(detailed_maf)) {
    has_hotspot_alias <- !is.na(detailed_maf$hotspot_alias) &
      detailed_maf$hotspot_alias != ""
  } else {
    has_hotspot_alias <- logical(nrow(detailed_maf))
  }
  detailed_genes_with_aliases <- unique(
    detailed_maf$Hugo_Symbol[has_mutation_alias | has_hotspot_alias]
  )
  detailed_genes_fallback <- setdiff(detailed_genes, detailed_genes_with_aliases)
  if (length(detailed_genes_fallback) > 0) {
    warning(
      "No aliases found for detailed genes; falling back to _coding for: ",
      paste(detailed_genes_fallback, collapse = ", ")
    )
  }
  skip_genes_coding <- union(union(driver_report_genes, detailed_genes_with_aliases), truncating_genes)

  # catch-all for detailed genes: mutations with no alias coverage become GENE_other.
  # Without this, samples with unannotated mutations in a detailed gene are silently
  # dropped (they appear 0 in all alias columns and don't get a _coding fallback).
  detailed_other_count = NULL
  if (length(detailed_genes_with_aliases) > 0) {
    detailed_sub = alias_maf %>%
      dplyr::filter(Hugo_Symbol %in% detailed_genes_with_aliases)

    if (use_all_aliases && "mutation_alias_all" %in% colnames(detailed_sub)) {
      no_alias = is.na(detailed_sub$mutation_alias_all) | detailed_sub$mutation_alias_all == ""
    } else {
      no_alias = is.na(detailed_sub$mutation_alias) |
                 detailed_sub$mutation_alias == "" |
                 grepl("_other$", detailed_sub$mutation_alias)
    }
    if (include_hotspot_alias && "hotspot_alias" %in% colnames(detailed_sub)) {
      has_hotspot = !is.na(detailed_sub$hotspot_alias) & detailed_sub$hotspot_alias != ""
      no_alias = no_alias & !has_hotspot
    }

    unaliased = detailed_sub[no_alias, ]
    if (nrow(unaliased) > 0) {
      detailed_other_count = unaliased %>%
        dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode) %>%
        dplyr::count(Hugo_Symbol, Tumor_Sample_Barcode, name = "n") %>%
        dplyr::mutate(Variant = paste0(Hugo_Symbol, "_other")) %>%
        dplyr::select(-Hugo_Symbol) %>%
        dplyr::mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$coding, genes_use_counts)) %>%
        dplyr::select(-n)
    }
  }

  coding_count = coding_maf %>%
    dplyr::filter(!Hugo_Symbol %in% skip_genes_coding) %>%
    dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode) %>%
    dplyr::count(Hugo_Symbol, Tumor_Sample_Barcode, name = "n") %>%
    mutate(Variant=paste0(Hugo_Symbol,"_coding")) %>%
    dplyr::select(-Hugo_Symbol) %>%
    mutate(mutated = resolve_mutated_value(Variant, n, encoding_policy$coding, genes_use_counts)) %>%
    dplyr::select(-n) # will fill missing with 0 at the join stage
  
  if(!is.null(genes_noncoding) && length(genes_noncoding) > 0){
    long = bind_rows(
      noncoding_count,
      coding_count,
      truncating_count,
      detailed_driver_count,
      detailed_other_count,
      maximal_driver_count,
      driver_count,
      hotspot_count
    )
  }else{
    long = bind_rows(
      coding_count,
      truncating_count,
      detailed_driver_count,
      detailed_other_count,
      maximal_driver_count,
      driver_count,
      hotspot_count
    )
  }


  all_samples = if (!is.null(meta_sample_ids)) {
    tibble::tibble(Tumor_Sample_Barcode = meta_sample_ids)
  } else {
    dplyr::distinct(coding_maf, Tumor_Sample_Barcode)
  }
  all_variants = distinct(long, Variant)

  wide = long %>%
    tidyr::complete(all_samples, all_variants, fill = list(mutated = 0)) %>%
    tidyr::pivot_wider(names_from = Variant, values_from = mutated, values_fill = 0) %>%
    column_to_rownames("Tumor_Sample_Barcode")

  # maximal policy: collapse all GENE_* columns into GENE_any; _noncoding is
  # included automatically if the gene is also in genes_noncoding (it then has
  # a GENE_noncoding column that matches the regex), otherwise it is excluded
  if(length(maximal_genes) > 0){
    maximal_present = intersect(
      maximal_genes,
      unique(sub("_[^_]+$", "", colnames(wide)))
    )
    if(length(maximal_present) > 0){
      wide = collapse_columns_by_regex(
        wide,
        genes        = maximal_present,
        suffix       = "_any",
        drop_sources = FALSE,
        agg_fn       = max
      )
    }
  }

  if(length(gene_drop_policy) > 0){
    drop_cols = character(0)
    if(!is.null(gene_drop_policy$unannotated)){
      drop_cols = c(drop_cols, unlist(lapply(gene_drop_policy$unannotated, function(g){
        c(paste0(g, "_other"))
      })))
      if(verbose && length(gene_drop_policy$unannotated) > 0){
        message("Will drop _other columns for genes: ", paste(gene_drop_policy$unannotated, collapse = ", "))
      }
    }
    if(!is.null(gene_drop_policy$all)){
      drop_cols = c(drop_cols, unlist(lapply(gene_drop_policy$all, function(g){
        grep(paste0("^", g, "_"), colnames(wide), value = TRUE)
      })))
      if(verbose && length(gene_drop_policy$all) > 0){
        message("Will drop all columns for genes: ", paste(gene_drop_policy$all, collapse = ", "))
      }
    }
    if(length(drop_cols) > 0){
      wide = wide[, setdiff(colnames(wide), unique(drop_cols)), drop = FALSE]
    }
  }

  return(wide)

}



#' @title Add binary status columns from metadata
#'
#' @description Add one or more indicator columns to a matrix/data frame based on
#' metadata fields (e.g., BCL2/BCL6/MYC rearrangement status).
#'
#' @param mat A matrix or data frame with sample IDs as row names.
#' @param metadata A data frame containing sample-level metadata.
#' @param mapping Named character vector or list mapping new column names to
#' metadata field names. For example, \code{c(BCL6_SV = "bcl6_ba")}.
#' @param positive_values Vector of values in the metadata field that indicate
#' a positive status (default \code{"POS"}). Any non-matching or missing values
#' are encoded as \code{encoding_policy$negative}.
#' @param encoding_policy Named list controlling the numeric values used for
#' positive and negative samples. Default is
#' \code{list(positive = 2, negative = 0)}.
#' @param sample_id_col Column name in \code{metadata} containing sample IDs
#' (default \code{"sample_id"}).
#' @param verbose Logical. If TRUE, prints matching diagnostics.
#'
#' @return A data.frame with the input \code{mat} columns and new SV columns
#' appended. All non-positive samples are encoded as
#' \code{encoding_policy$negative}.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' dlbcl_mat = encode_sv_status(
#'   dlbcl_mat,
#'   dlbcl_meta,
#'   mapping = c(BCL6_SV = "bcl6_ba", BCL2_SV = "bcl2_ba", MYC_SV = "myc_ba"),
#'   positive_values = "POS",
#'   encoding_policy = list(positive = 2, negative = 0)
#' )
#' }
#'
encode_sv_status = function(mat,
                                            metadata,
                                            mapping = c(BCL6_SV = "bcl6_ba", BCL2_SV = "bcl2_ba", MYC_SV = "myc_ba"),
                                            positive_values = "POS",
                                            encoding_policy = list(positive = 2, negative = 0),
                                            sample_id_col = "sample_id",
                                            verbose = FALSE){
  if(is.null(rownames(mat))){
    stop("mat must have row names corresponding to sample IDs")
  }
  if(is.null(mapping) || length(mapping) == 0){
    stop("mapping must be a named vector or list")
  }
  if(is.list(mapping) && is.null(names(mapping))){
    stop("mapping must be a named vector or named list")
  }
  if(!sample_id_col %in% colnames(metadata)){
    stop(paste0("metadata must contain column: ", sample_id_col))
  }

  mat_df = as.data.frame(mat)
  sample_ids = rownames(mat_df)

  if(verbose){
    message("encode_sv_status: rows in mat = ", length(sample_ids))
    message("encode_sv_status: rows in metadata = ", nrow(metadata))
    message("encode_sv_status: unique sample ids in metadata = ", length(unique(metadata[[sample_id_col]])))
    message("encode_sv_status: overlap with mat rownames = ", length(base::intersect(sample_ids, metadata[[sample_id_col]])))
  }

  for(new_col in names(mapping)){
    field = mapping[[new_col]]
    if(!field %in% colnames(metadata)){
      stop(paste0("metadata missing field: ", field))
    }
    pos_ids = metadata[[sample_id_col]][metadata[[field]] %in% positive_values]
    pos_ids = as.character(pos_ids)
    pos_ids = base::intersect(pos_ids, as.character(sample_ids))
    if(verbose){
      message("encode_sv_status: ", new_col, " field=", field,
              " positives in metadata=", sum(metadata[[field]] %in% positive_values, na.rm = TRUE),
              ", matched=", length(pos_ids))
    }
    mat_df[[new_col]] = encoding_policy$negative
    mat_df[pos_ids, new_col] = encoding_policy$positive
  }

  return(mat_df)
}


#' @title Collapse columns by regex
#'
#' @description Collapse multiple columns into a single column using regex matches.
#'
#' @details This helper creates new columns based on regex patterns and computes
#' an aggregate value (default: row-wise max) across matched source columns.
#'
#' @param x A data frame or matrix with columns to collapse.
#' @param collapse_policy A named list where each name is the new column name and
#' each value is a character vector of regex patterns used to select source columns.
#' @param genes Optional character vector of gene symbols to collapse using a
#' default pattern of \code{^GENE_}. If provided, \code{collapse_policy} is
#' generated automatically unless explicitly supplied.
#' @param suffix Suffix for auto-generated columns when \code{genes} is used
#' (default \code{"_any"}, producing columns like \code{GENE_any}).
#' @param drop_sources Logical. If TRUE (default), matched source columns are dropped
#' after the new column is created.
#' @param agg_fn Function to aggregate matched columns per row. Defaults to max.
#'
#' @return A data frame with collapsed columns added (and optionally source columns removed).
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # status_df created with a call to summarise_mutation_status
#' grep("MYC",colnames(status_df),value=T)
#' grep("BCL2",colnames(status_df),value=T)
#' 
#' # each of these genes has multiple columns such as MYC_SV, MYC_noncoding
#' # that we want combined into one unified column per gene
#' status_df = collapse_columns_by_regex(
#'   status_df,
#'   collapse_policy = list(MYC_any = c("^MYC_"), BCL2_any = c("^BCL2_"))
#' )
#' }
#' # status_df will have a MYC_any and BCL2_any column and the original
#' # columns matching the regular exprssions will be gone
#' 
#' \dontrun{
#' # Simpler interface by gene list
#' status_df = collapse_columns_by_regex(
#'   status_df,
#'   genes = c("MYC","BCL2","TP53"),
#'   suffix = "_any"
#' )
#' }
collapse_columns_by_regex = function(x,
                                     collapse_policy = NULL,
                                     genes = NULL,
                                     suffix = "_any",
                                     drop_sources = TRUE,
                                     agg_fn = max){
  if(is.null(collapse_policy) || length(collapse_policy) == 0){
    if(!is.null(genes) && length(genes) > 0){
      collapse_policy = setNames(lapply(genes, function(g){
        paste0("^", g, "_")
      }), paste0(genes, suffix))
    }else{
      return(x)
    }
  }
  if(is.null(names(collapse_policy)) || any(names(collapse_policy) == "")){
    stop("collapse_policy must be a named list with new column names")
  }

  x_df = as.data.frame(x)
  original_cols = colnames(x_df)
  drop_cols = character(0)

  for(new_col in names(collapse_policy)){
    patterns = collapse_policy[[new_col]]
    if(length(patterns) == 0){
      next
    }
    matched = unique(unlist(lapply(patterns, function(p){
      grep(p, original_cols, value = TRUE)
    })))
    if(length(matched) == 0){
      next
    }
    drop_cols = c(drop_cols, matched)
    vals = x_df[, matched, drop = FALSE]
    x_df[[new_col]] = apply(vals, 1, agg_fn, na.rm = TRUE)
  }

  if(drop_sources && length(drop_cols) > 0){
    drop_cols = setdiff(unique(drop_cols), names(collapse_policy))
    x_df = x_df[, setdiff(colnames(x_df), drop_cols), drop = FALSE]
  }

  return(x_df)
}

#' @title Order a set of genetic features that contain gene names based on a 
#' user-provided gene ordering, with optional suffix-based tie-breaking and 
#' metadata annotation.
#'
#' @description Order feature names of the form \code{GENE_something} to match a
#' desired gene ordering, with optional suffix priority for tie-breaking.
#'
#' @param gene_order Character vector of genes defining the desired order. If a
#' feature name (e.g. \code{MYD88_L265P}) is included, it will be placed at the
#' exact index position defined by \code{gene_order}.
#' @param features Character vector of feature names (e.g. \code{MYD88_L265P},
#' \code{EZH2_hotspot}, \code{TP53_any}, \code{CREBBP_driver}).
#' @param suffix_priority Character vector defining preferred suffix order.
#' Default is \code{c("hotspot","driver","any")}. Any non-matching suffixes are
#' ordered after these, preserving input order.
#' @param gene_metadata Optional data frame with gene- or feature-level metadata
#' to join onto the output. If a column named
#' \code{feature} or \code{name} is present, exact feature matches are joined
#' first, then remaining rows are filled using \code{gene_key}.
#' @param gene_key Column name in \code{gene_metadata} used to join on gene names
#' (fallback after feature-level matching).
#'
#' @return A data frame with one row per feature in the desired order, including
#' columns \code{feature}, \code{gene}, \code{suffix}, and \code{rank}, plus any
#' joined metadata fields.
#'
#' @export
#'
order_features_by_gene = function(gene_order,
                                  features,
                                  suffix_priority = c("hotspot","driver","any"),
                                  gene_metadata = NULL,
                                  gene_key = "gene"){
  if(is.null(features) || length(features) == 0){
    return(data.frame(feature = character(0), gene = character(0), suffix = character(0), rank = integer(0)))
  }
  if(is.null(gene_order) || length(gene_order) == 0){
    gene = sub("_.*$", "", features)
    suffix = sub("^[^_]*_?", "", features)
    suffix = ifelse(suffix == features, "", suffix)
    return(data.frame(
      feature = features,
      gene = gene,
      suffix = suffix,
      rank = seq_along(features),
      stringsAsFactors = FALSE
    ))
  }

  gene = sub("_.*$", "", features)
  suffix = sub("^[^_]*_?", "", features)
  suffix = ifelse(suffix == features, "", suffix)

  gene_order_genes = gene_order[!grepl("_", gene_order)]
  gene_positions = match(gene_order_genes, gene_order)
  gene_rank = match(gene, gene_order_genes)
  rank = gene_positions[gene_rank]
  rank[is.na(rank)] = length(gene_order) + 1

  explicit_rank = match(features, gene_order)
  rank[!is.na(explicit_rank)] = explicit_rank[!is.na(explicit_rank)]

  suffix_rank = match(suffix, suffix_priority)
  suffix_rank[is.na(suffix_rank)] = length(suffix_priority) + 1

  ord = order(rank, suffix_rank, seq_along(features))
  ordered = features[ord]

  out = data.frame(
    feature = ordered,
    gene = gene[ord],
    suffix = suffix[ord],
    rank = rank[ord],
    stringsAsFactors = FALSE
  )

  if(!is.null(gene_metadata)){
    feature_key = NULL
    if("feature" %in% colnames(gene_metadata)){
      feature_key = "feature"
    }else if("name" %in% colnames(gene_metadata)){
      feature_key = "name"
    }

    metadata_cols = setdiff(colnames(gene_metadata), c(feature_key, gene_key))

    if(!is.null(feature_key) && any(gene_metadata[[feature_key]] %in% out$feature)){
      feature_meta = dplyr::distinct(gene_metadata, .data[[feature_key]], .keep_all = TRUE)
      out = dplyr::left_join(out, feature_meta, by = setNames(feature_key, "feature"))
    }

    if(gene_key %in% colnames(gene_metadata) && length(metadata_cols) > 0){
      gene_meta = dplyr::distinct(gene_metadata, .data[[gene_key]], .keep_all = TRUE)
      out = dplyr::left_join(out, gene_meta, by = setNames(gene_key, "gene"), suffix = c("", ".gene"))
      for(col in metadata_cols){
        gene_col = paste0(col, ".gene")
        if(gene_col %in% colnames(out)){
          out[[col]] = dplyr::coalesce(out[[col]], out[[gene_col]])
          out[[gene_col]] = NULL
        }
      }
    }else if(is.null(feature_key)){
      stop(paste0("gene_metadata must contain column: ", gene_key, " (or a feature/name column)"))
    }
  }

  out
}

#' @title Annotate curated drivers
#'
#' @description Annotate MAF-like data frame with curated driver/hotspot annotations.
#'
#' @details This function annotates a MAF-like data frame and will create or overwrite the
#' "hot_spot" column based on curated driver/hotspot rules. Genes for review are supplied
#' with the `genes_of_interest` parameter. Overlap is determined using a fuzzy interval
#' match so any overlap between a mutation and a hotspot region is considered a match.
#' Currently only a few sets of genes are supported, see parameter description for more information and limitations.
#' The desired genome build can be specified with `genome_build` parameter (useful if you loaded the MAF from disk).
#' Obviously, you need to specify the same genome_build as the coordinate system used in the incoming MAF.
#'
#' @param maf_data A maf_data object or data frame in MAF format.
#' @param genes_of_interest An optional vector of genes for hotspot annotation. By default, the genes present in the curated hotspot tables are supported.
#' @param genome_build Reference genome build for the coordinates in the MAF file. The default is grch37 genome build.
#' @param custom_coordinates A data frame defining custom driver/hotspot regions.
#' Follow the same structure as \code{get_driver_coordinates()}. At minimum, it must
#' include \code{Hugo_Symbol}, \code{chrom}, \code{start}, and \code{end}. Optional
#' columns include \code{alias} (identifier), \code{type} (token string), and/or
#' \code{classes} (regex for Variant_Classification). If \code{classes} is missing,
#' it will be set to all non-synonymous classes. See \code{get_driver_coordinates()}
#' for the expected column structure.
#' @param existing_values_action Character. How to handle existing columns.
#' Use "clobber" (default) to always reset "hot_spot" and "mutation_alias"
#' before re-annotating. Use "update" to only fill missing values.
#' @return The same data frame (as given to the `annotated_maf` parameter) with the reviewed columns
#' "hot_spot", "mutation_alias", and "driver_alias".
#'
#' @import dplyr
#' @export
#'
#' @examples
#'
#' # Get metadata for all DLBCLs available
#' dlbcl_meta = GAMBLR.open::get_gambl_metadata() %>% 
#'    dplyr::filter(pathology == "DLBCL")
#' # get mutations (as maf_data) for all these samples including non-coding (silent) for DLBCLone
#' dlbcl_coding = GAMBLR.open::get_all_coding_ssm(
#'                                    dlbcl_meta,
#'                                    include_silent=TRUE)
#'
#' # annotate known driver mutations using bundled annotations
#' dlbcl_coding = annotate_curated_drivers(maf_data=dlbcl_coding)
#'
#' #look at the new columns we have
#' dplyr::filter(dlbcl_coding,
#'              Hugo_Symbol %in% c("CD58","BTG2","ITPKB","NFKBIZ","CCND3","FOXO1","CD79B"),
#'              !grepl("other",mutation_alias)) %>%
#'  dplyr::select(Chromosome,Start_Position,Variant_Classification,HGVSp_Short,hot_spot,mutation_alias,driver_alias)
#'
#' # Annotate TP53 driver categories across all available samples
#' all_meta = suppressMessages(GAMBLR.open::get_gambl_metadata()) 
#' all_maf = GAMBLR.open::get_all_coding_ssm(all_meta)
#'
#' all_maf_tp53 = annotate_curated_drivers(
#'   maf_data = all_maf,
#'   genes_of_interest = "TP53"
#' )
#'
#' # TP53 mutations are classified into truncations, named hotspot codons
#' # (R175, R248, R273, R282, G245) and structural loop regions (LSH1/2, LoopL2/3)
#' dplyr::filter(all_maf_tp53, Hugo_Symbol == "TP53") %>%
#'   dplyr::select(Tumor_Sample_Barcode, Variant_Classification,
#'                 HGVSp_Short, hot_spot, mutation_alias, driver_alias) %>%
#'   head(20)
#'
#' # Count how many mutations fall into each TP53 driver category
#' dplyr::filter(all_maf_tp53, Hugo_Symbol == "TP53") %>%
#'   dplyr::count(mutation_alias, sort = TRUE)
#'
#'
annotate_curated_drivers = function(maf_data,
                           genes_of_interest = c("MYD88", "NOTCH1", "NOTCH2","NFKBIZ"),
                           genome_build,
                           custom_coordinates,
                           existing_values_action = "clobber",
                           class_priority = c("hotspot", "truncation", "region")){
  original_has_maf_class = "maf_data" %in% class(maf_data)
  annotated_maf = strip_genomic_classes(maf_data)
  if(missing(genome_build)){
    if("maf_data" %in% class(maf_data)){
      genome_build = get_genome_build(maf_data)
      # drop our S3 classes because these additional attributes seem to
      # cause some problems when the data is subsequently munged.
      annotated_maf = strip_genomic_classes(maf_data)
    }else{
      if("genome_build" %in% colnames(maf_data)){
        gb = unique(maf_data$genome_build[!is.na(maf_data$genome_build)])
        if(length(gb) == 1){
          genome_build = gb
        }else{
          stop("genome_build is required (multiple or missing genome_build values in data)")
        }
      }else if("NCBI_Build" %in% colnames(maf_data)){
        gb = unique(maf_data$NCBI_Build[!is.na(maf_data$NCBI_Build)])
        if(length(gb) == 1){
          genome_build = gb
        }else{
          stop("genome_build is required (multiple or missing NCBI_Build values in data)")
        }
      }else{
        stop("genome_build is required")
      }
      annotated_maf = maf_data
    }
  }

  if(!missing(custom_coordinates)){
    #check for the required columns
    if(any(!"Hugo_Symbol" %in% colnames(custom_coordinates))){
      stop("coordinates data frame must have Hugo_Symbol column")
    }
    if(!"chrom" %in% colnames(custom_coordinates)){
      stop("custom_coordinates requires a column named chrom specifying the chromosome of each hot spot region")
    }
    if(!"start" %in% colnames(custom_coordinates) || !"end" %in% colnames(custom_coordinates) ){
      stop("custom_coordinates requires a start and end column specifying the boundaries of each hot spot region")
    }
    coordinates = custom_coordinates
    if(!"classes" %in% colnames(coordinates)){
      coordinates = coordinates %>%
        dplyr::mutate(classes = paste0(vc_nonSynonymous, collapse="|"))
    }
  }else{
    coordinates = get_driver_coordinates(genome_build)
  }

  if(!existing_values_action %in% c("clobber", "update")){
    stop("existing_values_action must be one of: clobber, update")
  }
  if(is.null(class_priority) || length(class_priority) == 0){
    stop("class_priority must be a non-empty character vector")
  }

  if(existing_values_action == "clobber"){
    annotated_maf = annotated_maf %>%
      dplyr::mutate(
        hot_spot = "FALSE",
        mutation_alias = paste0(Hugo_Symbol, "_other")
      )
  }else{
    if(!"hot_spot" %in% colnames(annotated_maf)){
      annotated_maf = annotated_maf %>%
        dplyr::mutate(hot_spot = "FALSE")
    }
    if(!"mutation_alias" %in% colnames(annotated_maf)){
      annotated_maf = annotated_maf %>%
        dplyr::mutate(mutation_alias = paste0(Hugo_Symbol, "_other"))
    }

    annotated_maf = annotated_maf %>%
      dplyr::mutate(
        hot_spot = ifelse(hot_spot %in% c(TRUE, "TRUE"), "TRUE", "FALSE"),
        mutation_alias = ifelse(
          hot_spot %in% c(TRUE, "TRUE"),
          mutation_alias,
          paste0(Hugo_Symbol, "_other")
        )
      )
  }

  if(!".row_id" %in% colnames(annotated_maf)){
    annotated_maf = annotated_maf %>%
      dplyr::mutate(.row_id = dplyr::row_number())
  }

  protected_cols = grep("\\.x$", colnames(annotated_maf), value = TRUE)
  protected_col_map = character(0)
  if(length(protected_cols) > 0){
    protected_names = paste0("..gamblr_protected_col_", seq_along(protected_cols), "..")
    while(any(protected_names %in% c(colnames(annotated_maf), colnames(coordinates)))){
      protected_names = paste0(".", protected_names)
    }
    protected_col_map = stats::setNames(protected_cols, protected_names)
    colnames(annotated_maf)[match(protected_cols, colnames(annotated_maf))] = protected_names
  }

  if(!missing(genes_of_interest) && !is.null(genes_of_interest)){
    # Expanded to include known aliases (e.g. old/new HGNC histone names) on
    # both sides of the comparison, since `coordinates` (bundled curated
    # data) and a caller-supplied `genes_of_interest` aren't guaranteed to
    # use the same nomenclature for a given gene.
    supported_genes = sort(unique(expand_gene_aliases(coordinates$Hugo_Symbol)))
    genes_of_interest_expanded = expand_gene_aliases(genes_of_interest)
    if (length(intersect(supported_genes, genes_of_interest_expanded))==0){
        stop(paste0("Currently only ",  paste(supported_genes, collapse=", "),
                    " are supported. Please specify one of these genes."))
    }
    if (length(setdiff(genes_of_interest_expanded, supported_genes))>0){
        message(strwrap(paste0("Currently only ", paste(supported_genes, collapse=", "),
                               " are supported. By default only these genes from the",
                               " supplied list will be reviewed. Reviewing hotspots for genes ",
                               paste(intersect(supported_genes, genes_of_interest_expanded),
                                     collapse = ", "), ", it will take a second ...")))
    }
    coordinates = coordinates %>%
      dplyr::filter(Hugo_Symbol %in% genes_of_interest_expanded)
  }

  coordinates = coordinates %>%
    dplyr::mutate(
      max = ifelse(start > end, start, end),
      min = ifelse(end < start, end, start)
    ) %>%
    dplyr::mutate(start = min, end = max) %>%
    dplyr::select(-min, -max)

  if("Chromosome" %in% colnames(annotated_maf)){
    annotated_maf = annotated_maf %>%
      dplyr::mutate(Chromosome = as.character(Chromosome))
  }
  if("chrom" %in% colnames(coordinates)){
    coordinates = coordinates %>%
      dplyr::mutate(chrom = as.character(chrom))
  }

  # Expanded to include known aliases so a maf row annotated under a gene's
  # other name (e.g. old/new HGNC histone names) isn't misclassified as
  # having no driver/hotspot coordinates.
  coordinates_genes = expand_gene_aliases(coordinates$Hugo_Symbol)
  maf_keep = annotated_maf %>%
    dplyr::filter(Hugo_Symbol %in% coordinates_genes)
  maf_skip = annotated_maf %>%
    dplyr::filter(!Hugo_Symbol %in% coordinates_genes)

  if (nrow(maf_keep) == 0){
    warning("No mutations found in genes of interest; i.e no hotspot or driver genes. Skipping hotspot and driver annotations.")

    # Just return annotated_maf with default columns already set
    annotated_maf = annotated_maf %>%
      dplyr::mutate(
        hot_spot = "FALSE",
        driver = "FALSE",
        mutation_alias = paste0(Hugo_Symbol, "_other"),
        mutation_alias_all = NA_character_,
        hotspot_alias = NA_character_,
        driver_alias = paste0(Hugo_Symbol, "_other")
      )

    if(original_has_maf_class && exists("create_maf_data", mode = "function")){
      annotated_maf = create_maf_data(annotated_maf, genome_build)
    }

    return(annotated_maf)
  }

  reviewed_maf = suppressMessages(cool_overlaps(
    maf_keep,
    coordinates,
    columns1 = c("Hugo_Symbol", "Chromosome", "Start_Position", "End_Position"),
    columns2 = c("Hugo_Symbol", "chrom", "start", "end"),
    type = "fuzzy",
    nomatch = TRUE
  ))

  original_cols = setdiff(colnames(annotated_maf), ".row_id")

  reviewed_maf = reviewed_maf %>%
    dplyr::mutate(
      .is_hot = !is.na(start) & !is.na(classes) &
        mapply(grepl, pattern = classes, x = Variant_Classification),
      .class_rank = match(class, class_priority)
    ) %>%
    dplyr::group_by(.row_id) %>%
    dplyr::summarise(
      dplyr::across(all_of(original_cols), ~ dplyr::first(.x)),
      hot_spot = ifelse(any(.is_hot), "TRUE", dplyr::first(hot_spot)),
      mutation_alias = {
        matched_idx = which(.is_hot & !is.na(alias))
        if(length(matched_idx) > 0){
          order_idx = order(.class_rank[matched_idx], alias[matched_idx], na.last = TRUE)
          alias[matched_idx][order_idx][1]
        }else{
          dplyr::first(mutation_alias)
        }
      },
      mutation_alias_all = {
        matched_idx = which(.is_hot & !is.na(alias))
        if(length(matched_idx) > 0){
          order_idx = order(.class_rank[matched_idx], alias[matched_idx], na.last = TRUE)
          paste(unique(alias[matched_idx][order_idx]), collapse = ";")
        }else{
          NA_character_
        }
      },
      hotspot_alias = {
        if(any(.is_hot & class == "hotspot", na.rm = TRUE)){
          paste0(dplyr::first(Hugo_Symbol), "_hotspot")
        }else{
          NA_character_
        }
      },
      .groups = "drop"
    )

  reviewed_maf = reviewed_maf %>%
    dplyr::mutate(
      hot_spot = ifelse(!is.na(hotspot_alias), "TRUE", "FALSE"),
      driver = ifelse(!is.na(mutation_alias_all), "TRUE", "FALSE")
    )

  reviewed_maf = reviewed_maf %>%
    dplyr::arrange(.row_id) %>%
    dplyr::select(-.row_id)

  if(nrow(maf_skip) > 0){
    reviewed_maf = dplyr::bind_rows(reviewed_maf, maf_skip) %>%
      dplyr::arrange(.row_id) %>%
      dplyr::select(-.row_id)
  }

  reviewed_maf = reviewed_maf %>%
    dplyr::mutate(
      driver_alias = ifelse(
        mutation_alias == paste0(Hugo_Symbol, "_other"),
        paste0(Hugo_Symbol, "_other"),
        paste0(Hugo_Symbol, "_driver")
      )
    )

  if(length(protected_col_map) > 0){
    colnames(reviewed_maf) = dplyr::recode(colnames(reviewed_maf), !!!protected_col_map)
  }

  if(original_has_maf_class && exists("create_maf_data", mode = "function")){
    reviewed_maf = create_maf_data(reviewed_maf, genome_build)
  }

  return(reviewed_maf)
}



vc_truncating = c("Nonsense_Mutation","Splice_Site","Frame_Shift_Ins","Frame_Shift_Del")
vc_non_truncating = vc_nonSynonymous[!vc_nonSynonymous %in% vc_truncating]

#' @title Driver coordinate definitions
#'
#' @description Return curated driver coordinate regions for a given genome build,
#' including per-region variant class patterns and aliases.
#' The \code{type} field may include tokens such as missense, inframe, trunc,
#' startloss, stoploss, splicesite, spliceregion, silent, intron and utr_3
#' (comma-separated).
#' This table can be used as a template for \code{custom_coordinates} in
#' \code{annotate_curated_drivers()}.
#'
#' @param genome_build Reference genome build for the coordinates in the MAF file.
#' Supported values include hg19/grch37/hs37d5/GRCh37 and hg38/grch38/GRCh38.
#' @return A data frame with columns including "Hugo_Symbol", "chrom", "start",
#' "end", and "classes", plus any columns present in the underlying curated
#' coordinate table (e.g. "strand", "type", "alias"). The \code{size} and
#' \code{classes} columns are added by this function.
#'
#' @import dplyr tidyr
#' @export
#'
get_driver_coordinates = function(genome_build){
  if (genome_build %in% c("hg19", "grch37", "hs37d5", "GRCh37")){
    coordinates = GAMBLR.utils::hotspot_regions_grch37
  }else if(genome_build %in% c("hg38", "grch38", "GRCh38")){
    coordinates = GAMBLR.utils::hotspot_regions_hg38
  }else{
    stop("The genome build specified is not currently supported. Please provide MAF file in one of the following coordinates: hg19, grch37, hs37d5, GRCh37, hg38, grch38, or GRCh38")
  }
  coordinates = coordinates %>%
    dplyr::rename(Hugo_Symbol = gene)

  #for some reason sometimes this data frame has the higher number as the start.
  coordinates = dplyr::mutate(coordinates,
    max = ifelse(start > end, start, end),
    min = ifelse(end < start, end, start)
  ) %>%
    dplyr::mutate(start = min, end = max) %>%
    dplyr::select(-min, -max)

  coordinates = dplyr::mutate(coordinates, size = end - start + 1)

  type_to_classes = function(type_value){
    if(is.na(type_value) || type_value == "" || type_value == "all"){
      return(paste0(vc_nonSynonymous, collapse = "|"))
    }
    tokens = unlist(strsplit(type_value, ","))
    tokens = trimws(tokens)
    classes = character(0)
    if("trunc" %in% tokens){
      classes = c(classes, vc_truncating)
    }
    if("utr_3" %in% tokens){
      classes = c(classes, "3'UTR")
    }
    if("missense" %in% tokens){
      classes = c(classes, "Missense_Mutation")
    }
    if("inframe" %in% tokens){
      classes = c(classes, "In_Frame_Del", "In_Frame_Ins")
    }
    if("stoploss" %in% tokens){
      classes = c(classes, "Nonstop_Mutation")
    }
    if("startloss" %in% tokens){
      classes = c(classes, "Translation_Start_Site")
    }
    if("splicesite" %in% tokens){
      classes = c(classes, "Splice_Site")
    }
    if("spliceregion" %in% tokens){
      classes = c(classes, "Splice_Region")
    }
    if("silent" %in% tokens){
      classes = c(classes, "Silent")
    }
    if("intron" %in% tokens){
      classes = c(classes, "Intron")
    }
    if(length(classes) == 0){
      classes = vc_nonSynonymous
    }
    paste0(unique(classes), collapse = "|")
  }

  coordinates = coordinates %>%
    dplyr::mutate(classes = vapply(type, type_to_classes, character(1)))

  return(coordinates)

}



# gene_reporting_policy must be a list named by policy (detailed, coding,
# maximal), each holding gene symbols, e.g. list(detailed = "CREBBP")
.validate_gene_reporting_policy = function(gene_reporting_policy){
  if(is.null(gene_reporting_policy) || length(gene_reporting_policy) == 0){
    return(invisible(TRUE))
  }
  valid = c("detailed", "coding", "maximal", "truncating")
  keys = names(gene_reporting_policy)
  if(!is.list(gene_reporting_policy) || is.null(keys) || any(keys == "")){
    stop("gene_reporting_policy must be a named list, e.g. list(detailed = c(\"CREBBP\", \"EZH2\"))")
  }
  unknown = setdiff(keys, valid)
  if(length(unknown) > 0){
    values = unlist(gene_reporting_policy[unknown])
    hint = if(all(values %in% valid)){
      paste0(" It looks inverted: use list(", values[1], " = \"", unknown[1],
             "\") rather than list(", unknown[1], " = \"", values[1], "\").")
    }else ""
    stop(paste0("gene_reporting_policy names must be among ",
                paste(valid, collapse = ", "), "; got: ",
                paste(unknown, collapse = ", "), ".", hint))
  }
  invisible(TRUE)
}
