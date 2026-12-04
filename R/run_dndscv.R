#' @title Gene-level selection (dN/dS) with dNdScv
#'
#' @description Run [dndscv::dndscv()] on coding mutations of a cohort and
#' return one row per gene: mutation counts by class, dN/dS (ω) estimates and
#' q values for positive selection.
#'
#' The function does the bookkeeping that has to be the same every time:
#' * keeps genome and exome samples only (dNdScv assumes every sample covers
#'   the whole exome, so targeted panels and mRNA-seq samples are dropped, with
#'   a message);
#' * keeps one tumour per patient (earliest time point, then genome over
#'   capture, then matched over unmatched), so trios and time series don't count
#'   a patient's mutations twice;
#' * keeps only mutations of samples in `these_samples_metadata`;
#' * converts `maf_data` to dNdScv's input (no "chr" prefix, one row per
#'   mutation).
#'
#' Tests are one-sided (positive selection) by default. dNdScv's two-sided tests
#' also call a gene "significant" when it has fewer mutations than expected
#' (for example no nonsense mutations in a hypermutated gene).
#'
#' Targets of aberrant somatic hypermutation (aSHM) are flagged, not adjusted.
#' dNdScv's per-gene background uses the gene's own synonymous mutations, which
#' absorbs most of the AID-driven excess of missense mutations, but its indel
#' and essential-splice tests have no such adjustment. For flagged genes, look at
#' `qmis_cv`, `qtrunc_cv` and `qind_cv` separately: significance that rests only
#' on indels or splice sites may reflect hypermutation rather than selection.
#'
#' @param maf_data Coding mutations (a data frame or `maf_data` object with
#'   Tumor_Sample_Barcode, Chromosome, Start_Position, Reference_Allele and
#'   Tumor_Seq_Allele2), including synonymous mutations. They must cover the
#'   whole exome: a table restricted to selected genes gives meaningless results.
#' @param these_samples_metadata Metadata of the samples to analyse (sample_id;
#'   seq_type; optionally patient_id, time_point, pairing_status, protocol).
#' @param genome_build "grch37" (uses dNdScv's bundled hg19 reference and
#'   covariates) or "hg38" (needs `refdb`).
#' @param refdb Path to a dNdScv RefCDS .rda file. Required for hg38; built
#'   once with [dndscv::buildref()].
#' @param ashm_genes Genes to flag as aSHM targets (for example the genes of the
#'   curated aSHM regions in the reference database).
#' @param one_per_patient Keep one tumour per patient (default TRUE).
#' @param onesided One-sided tests for positive selection (default TRUE).
#' @param max_muts_per_gene_per_sample,max_coding_muts_per_sample Passed to
#'   dNdScv (its defaults: 3 and 3000).
#' @param ... Other arguments for [dndscv::dndscv()].
#'
#' @return A data frame with one row per gene of the reference: `gene`
#'   (CDKN2A.p16INK4a and CDKN2A.p14arf map to CDKN2A), `gene_name` (dNdScv's
#'   name), counts (`n_syn`, `n_mis`, `n_non`, `n_spl`, `n_ind`), ω estimates
#'   (`wmis_cv`, `wnon_cv`, `wspl_cv`, `wind_cv`), q values (`qmis_cv`,
#'   `qtrunc_cv`, `qallsubs_cv`, `qind_cv` and `qglobal_cv`; with one-sided tests
#'   these are the positive-selection tests) and `ashm`. Attributes: `samples`
#'   (the samples analysed), `globaldnds`, `excluded_samples` (dNdScv's
#'   hypermutators) and `settings`.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # exome-wide coding mutations are needed, e.g. from GAMBLR.results
#' meta = GAMBLR.results::get_gambl_metadata() %>%
#'   dplyr::filter(pathology == "DLBCL", seq_type %in% c("genome", "capture"))
#' maf = dplyr::bind_rows(lapply(c("genome", "capture"), function(st)
#'   GAMBLR.results::get_coding_ssm(dplyr::filter(meta, seq_type == st),
#'                                  this_seq_type = st)))
#' sel = run_dndscv(maf, meta, ashm_genes = c("PIM1", "BCL2", "BTG1"))
#' head(sel[order(sel$qglobal_cv), ])
#' }
run_dndscv = function(maf_data,
                      these_samples_metadata,
                      genome_build = "grch37",
                      refdb = NULL,
                      ashm_genes = NULL,
                      one_per_patient = TRUE,
                      onesided = TRUE,
                      max_muts_per_gene_per_sample = 3,
                      max_coding_muts_per_sample = 3000,
                      ...){
  if(!requireNamespace("dndscv", quietly = TRUE)){
    stop("run_dndscv needs the dndscv package: remotes::install_github(\"im3sanger/dndscv\")")
  }
  genome_build = tolower(genome_build)
  if(genome_build %in% c("grch37", "hg19")){
    refdb = if(is.null(refdb)) "hg19" else refdb
    cv = if(identical(refdb, "hg19")) "hg19" else NULL
  }else if(genome_build %in% c("hg38", "grch38")){
    if(is.null(refdb)) stop("genome_build hg38 needs refdb: a RefCDS .rda built with dndscv::buildref()")
    cv = NULL
  }else{
    stop("genome_build must be grch37 or hg38")
  }
  meta = .dndscv_samples(these_samples_metadata, one_per_patient)
  muts = .dndscv_input(maf_data, meta$sample_id)
  if(!nrow(muts)) stop("no mutations left for the samples in these_samples_metadata")
  missing = setdiff(meta$sample_id, muts$sampleID)
  if(length(missing)){
    message(length(missing), " sample(s) in these_samples_metadata have no coding mutations ",
            "(kept as samples with none: dNdScv only sees mutations, so this doesn't change its estimates)")
  }
  d = dndscv::dndscv(muts, refdb = refdb, cv = cv, onesided = onesided, outmats = FALSE,
                     max_muts_per_gene_per_sample = max_muts_per_gene_per_sample,
                     max_coding_muts_per_sample = max_coding_muts_per_sample, ...)
  sel = as.data.frame(d$sel_cv)
  if(isTRUE(onesided)){
    # dNdScv names its positive-selection tests differently when onesided = TRUE
    sel$qallsubs_cv = sel$qsubpos_cv
    sel$qind_cv = sel$qindpos_cv
    sel$qglobal_cv = sel$qglobalpos_cv
  }
  keep = c("gene_name", "n_syn", "n_mis", "n_non", "n_spl", "n_ind",
           "wmis_cv", "wnon_cv", "wspl_cv", "wind_cv",
           "qmis_cv", "qtrunc_cv", "qallsubs_cv", "qind_cv", "qglobal_cv")
  sel = sel[, intersect(keep, colnames(sel))]
  sel$gene = sub("\\.(p16INK4a|p14arf)$", "", sel$gene_name)
  sel$ashm = sel$gene %in% ashm_genes
  sel = sel[, c("gene", setdiff(colnames(sel), "gene"))]
  rownames(sel) = NULL
  attr(sel, "samples") = meta
  attr(sel, "globaldnds") = d$globaldnds
  attr(sel, "excluded_samples") = d$exclsamples
  attr(sel, "settings") = list(genome_build = genome_build, refdb = refdb, onesided = onesided,
                               one_per_patient = one_per_patient,
                               max_muts_per_gene_per_sample = max_muts_per_gene_per_sample,
                               max_coding_muts_per_sample = max_coding_muts_per_sample,
                               n_samples = nrow(meta), n_mutations = nrow(muts),
                               dndscv_version = as.character(utils::packageVersion("dndscv")))
  sel
}

# genome and exome samples only, one tumour per patient
.dndscv_samples = function(these_samples_metadata, one_per_patient = TRUE){
  meta = as.data.frame(these_samples_metadata)
  if(!"sample_id" %in% colnames(meta)) stop("these_samples_metadata needs a sample_id column")
  meta = drop_mrna_samples(meta, caller = "run_dndscv")
  if("seq_type" %in% colnames(meta)){
    other = !meta$seq_type %in% c("genome", "capture")
    if(any(other)){
      message("dropping ", sum(other), " sample(s) that are neither genomes nor exomes (seq_type ",
              paste(unique(meta$seq_type[other]), collapse = ", "), ")")
      meta = meta[!other, , drop = FALSE]
    }
    if("protocol" %in% colnames(meta)){
      panel = meta$seq_type == "capture" & !is.na(meta$protocol) & !grepl("exome", meta$protocol, ignore.case = TRUE)
      if(any(panel)){
        message("dropping ", sum(panel), " targeted-panel sample(s): dNdScv needs exome-wide coverage")
        meta = meta[!panel, , drop = FALSE]
      }
    }
  }
  if(one_per_patient && "patient_id" %in% colnames(meta) && anyDuplicated(meta$patient_id)){
    tp = if("time_point" %in% colnames(meta)) ifelse(is.na(meta$time_point), "A", as.character(meta$time_point)) else ""
    genome_first = if("seq_type" %in% colnames(meta)) meta$seq_type != "genome" else FALSE
    matched_first = if("pairing_status" %in% colnames(meta)) !meta$pairing_status %in% "matched" else FALSE
    o = order(meta$patient_id, tp, genome_first, matched_first)
    meta = meta[o, , drop = FALSE]
    dup = duplicated(meta$patient_id)
    message("keeping one tumour per patient: dropping ", sum(dup), " sample(s)")
    meta = meta[!dup, , drop = FALSE]
  }
  if(!nrow(meta)) stop("no genome or exome samples left in these_samples_metadata")
  meta
}

# maf_data -> dNdScv's sampleID, chr, pos, ref, mut
.dndscv_input = function(maf_data, sample_ids){
  maf = as.data.frame(maf_data)
  need = c("Tumor_Sample_Barcode", "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2")
  if(!all(need %in% colnames(maf))) stop("maf_data needs columns ", paste(need, collapse = ", "))
  outside = !maf$Tumor_Sample_Barcode %in% sample_ids
  if(any(outside)){
    message("dropping mutations of ", length(unique(maf$Tumor_Sample_Barcode[outside])),
            " sample(s) not in these_samples_metadata")
    maf = maf[!outside, , drop = FALSE]
  }
  muts = data.frame(sampleID = maf$Tumor_Sample_Barcode,
                    chr = sub("^chr", "", as.character(maf$Chromosome)),
                    pos = as.integer(maf$Start_Position),
                    ref = as.character(maf$Reference_Allele),
                    mut = as.character(maf$Tumor_Seq_Allele2))
  unique(muts)
}
