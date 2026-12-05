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
#'   a patient's mutations twice. This chooses between biopsies: within a
#'   biopsy, `get_gambl_metadata()` has already picked the genome or the exome;
#'   pass its rows as they are;
#' * keeps only mutations of samples in `these_samples_metadata`;
#' * converts `maf_data` to dNdScv's input (chromosome names as in the reference, one row per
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
#'   covariates) or "hg38" (needs `refdb`). `maf_data` must be in the same build.
#' @param refdb Path to a dNdScv RefCDS .rda file. Required for hg38, e.g.
#'   `RefCDS_human_GRCh38.p12_dNdScv.0.1.0.rda` from
#'   https://github.com/im3sanger/dndscv_data, or one built with
#'   [dndscv::buildref()]. Chromosome names follow the reference ("chr1" or "1").
#' @param cv Gene covariates for dNdScv's background model: "hg19" (the default
#'   with dNdScv's bundled reference), a matrix with genes as row names, or the
#'   path of an .rda holding one (e.g. `covariates_hg19_hg38_epigenome_pcawg.rda`
#'   from the same repository), or NULL for none. Genes of the reference missing
#'   from the matrix get the mean of each covariate, with a message.
#' @param ashm_genes Genes to flag as aSHM targets (for example the genes of the
#'   curated aSHM regions in the reference database).
#' @param blacklist Exclude the genes of [get_dndscv_blacklist()] (default
#'   TRUE): their rows are kept but marked `blacklisted`, with no q values, and
#'   they are left out when the other genes' q values are computed.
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
#'   these are the positive-selection tests), `ashm`, `blacklisted`, `flag`
#'   (a caution from the blacklist file for genes kept in the ranking, such as
#'   retrocopies),
#'   `readthrough` (read-through transcripts, which repeat their parent genes'
#'   signal; no q values, like blacklisted genes: hyphenated names joining two
#'   genes of the reference, such as MEF2BNB-MEF2B, and clone-named models such
#'   as AL662899.2 whose coding exons span two genes that don't overlap each
#'   other), and, when
#'   the metadata has `pairing_status`, `n_matched` (the gene's non-silent
#'   mutations in tumours with a matched normal), `frac_unmatched` (share of its
#'   non-silent mutations from tumours without one) and
#'   `top_site_frac` (share of them at its most recurrent site), which
#'   [find_dndscv_blacklist_candidates()] uses. Attributes: `samples`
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
                      cv = NULL,
                      ashm_genes = NULL,
                      blacklist = TRUE,
                      one_per_patient = TRUE,
                      onesided = TRUE,
                      max_muts_per_gene_per_sample = 3,
                      max_coding_muts_per_sample = 3000,
                      ...){
  if(!requireNamespace("dndscv", quietly = TRUE)){
    stop("run_dndscv needs the dndscv package: remotes::install_github(\"im3sanger/dndscv\")")
  }
  genome_build = tolower(genome_build)
  chr_prefix = FALSE
  rt_genes = character()
  n_cv_imputed = 0
  if(genome_build %in% c("grch37", "hg19")){
    refdb = if(is.null(refdb)) "hg19" else refdb
    if(is.null(cv) && identical(refdb, "hg19")) cv = "hg19"
    if(identical(refdb, "hg19")){
      env = new.env()
      utils::data("refcds_hg19", package = "dndscv", envir = env)
      rt_genes = .dndscv_spanning_models(env$RefCDS)
      rm(env)
    }
  }else if(genome_build %in% c("hg38", "grch38")){
    if(is.null(refdb)) stop("genome_build hg38 needs refdb: a RefCDS .rda (dndscv_data, or built with dndscv::buildref())")
  }else{
    stop("genome_build must be grch37 or hg38")
  }
  refdb_label = refdb
  if(!identical(refdb, "hg19")){
    if(!is.character(refdb) || !file.exists(refdb)) stop("refdb must be \"hg19\" or the path of a RefCDS .rda")
    # read the reference only for its chromosome names and genes; dNdScv loads the file itself (it also needs the
    # file's gr_genes object)
    env = new.env()
    load(refdb, envir = env)
    if(!all(c("RefCDS", "gr_genes") %in% ls(env))) stop(refdb, " needs RefCDS and gr_genes objects")
    chr_prefix = grepl("^chr", env$RefCDS[[1]]$chr)
    ref_genes = vapply(env$RefCDS, function(x) x$gene_name, "")
    rt_genes = .dndscv_spanning_models(env$RefCDS)
    rm(env)
    if(is.character(cv) && !identical(cv, "hg19")){
      env = new.env()
      load(cv, envir = env)
      cv = get(ls(env)[1], envir = env)
    }
    if(is.matrix(cv) || is.data.frame(cv)){
      cv = as.matrix(cv)
      # isoform entries (CDKN2A.p16INK4a) use their gene's covariates
      iso = setdiff(ref_genes[grepl("\\.", ref_genes)], rownames(cv))
      base = sub("\\..*$", "", iso)
      iso = iso[base %in% rownames(cv)]
      if(length(iso)) cv = rbind(cv, `rownames<-`(cv[sub("\\..*$", "", iso), , drop = FALSE], iso))
      miss = setdiff(ref_genes, rownames(cv))
      n_cv_imputed = length(miss)
      if(n_cv_imputed){
        message(n_cv_imputed, " of ", length(ref_genes), " reference genes have no covariates; ",
                "they get the mean of each covariate")
        fill = matrix(colMeans(cv, na.rm = TRUE), nrow = n_cv_imputed, ncol = ncol(cv), byrow = TRUE,
                      dimnames = list(miss, colnames(cv)))
        cv = rbind(cv, fill)
      }
      cv = cv[ref_genes, , drop = FALSE]
    }
  }
  meta = .dndscv_samples(these_samples_metadata, one_per_patient)
  muts = .dndscv_input(maf_data, meta$sample_id, chr_prefix)
  if(!nrow(muts)) stop("no mutations left for the samples in these_samples_metadata")
  missing = setdiff(meta$sample_id, muts$sampleID)
  if(length(missing)){
    message(length(missing), " sample(s) in these_samples_metadata have no coding mutations ",
            "(kept as samples with none: dNdScv only sees mutations, so this doesn't change its estimates)")
  }
  d = dndscv::dndscv(muts, refdb = refdb, cv = cv, onesided = onesided, outmats = FALSE,
                     max_muts_per_gene_per_sample = max_muts_per_gene_per_sample,
                     max_coding_muts_per_sample = max_coding_muts_per_sample, ...)
  sel = .dndscv_tidy(d, meta, ashm_genes, blacklist, onesided, rt_genes)
  sel = sel[, c("gene", setdiff(colnames(sel), "gene"))]
  rownames(sel) = NULL
  attr(sel, "samples") = meta
  attr(sel, "globaldnds") = d$globaldnds
  attr(sel, "excluded_samples") = d$exclsamples
  attr(sel, "settings") = list(genome_build = genome_build, refdb = refdb_label,
                               covariates = if(is.character(cv)) cv else if(is.null(cv)) "none" else "matrix",
                               covariates_imputed = n_cv_imputed, onesided = onesided,
                               blacklist = blacklist, one_per_patient = one_per_patient,
                               max_muts_per_gene_per_sample = max_muts_per_gene_per_sample,
                               max_coding_muts_per_sample = max_coding_muts_per_sample,
                               n_samples = nrow(meta), n_mutations = nrow(muts),
                               dndscv_version = as.character(utils::packageVersion("dndscv")))
  sel
}

# dNdScv's sel_cv -> output columns (renamed one-sided tests, blacklist, q values, site summary)
.dndscv_tidy = function(d, meta, ashm_genes = NULL, blacklist = TRUE, onesided = TRUE, readthrough_genes = character()){
  sel = as.data.frame(d$sel_cv)
  if(isTRUE(onesided)){
    # dNdScv names its positive-selection tests differently when onesided = TRUE
    sel$pallsubs_cv = sel$psubpos_cv
    sel$pind_cv = sel$pindpos_cv
    sel$pglobal_cv = sel$pglobalpos_cv
  }
  pcols = c("pmis_cv", "ptrunc_cv", "pallsubs_cv", "pind_cv", "pglobal_cv")
  keep = c("gene_name", "n_syn", "n_mis", "n_non", "n_spl", "n_ind",
           "wmis_cv", "wnon_cv", "wspl_cv", "wind_cv", pcols)
  sel = sel[, intersect(keep, colnames(sel))]
  sel$gene = sub("\\.(p16INK4a|p14arf)$", "", sel$gene_name)
  sel$ashm = sel$gene %in% ashm_genes
  bl = get_dndscv_blacklist()
  sel$blacklisted = isTRUE(blacklist) & sel$gene %in% bl$gene[bl$action == "exclude"]
  fl = bl[bl$action == "flag", , drop = FALSE]
  sel$flag = fl$reason[match(sel$gene, fl$gene)]
  sel$readthrough = .dndscv_readthrough(sel$gene_name) | sel$gene_name %in% readthrough_genes
  # Benjamini-Hochberg q values among the genes that aren't blacklisted or read-throughs
  ok = !sel$blacklisted & !sel$readthrough
  for(p in intersect(pcols, colnames(sel))){
    q = rep(NA_real_, nrow(sel))
    q[ok] = stats::p.adjust(sel[[p]][ok], method = "BH")
    sel[[sub("^p", "q", p)]] = q
  }
  sel = sel[, setdiff(colnames(sel), pcols)]
  if("pairing_status" %in% colnames(meta)){
    sel = .dndscv_site_summary(sel, d$annotmuts, meta)
  }
  sel
}

# read-through transcripts: names joining two or more genes of the reference (MEF2BNB-MEF2B), not HLA-A etc.
.dndscv_readthrough = function(gene_names){
  parts = strsplit(gene_names, "-", fixed = TRUE)
  vapply(parts, function(p) length(p) > 1 && sum(p %in% gene_names) >= 2, logical(1))
}

# clone-named gene models (AL662899.2) whose coding exons overlap two or more genes that don't overlap each other:
# unnamed read-throughs, which dNdScv credits with their parent genes' mutations. Named genes are left alone (gene
# clusters with shared exons, such as PCDHA or UGT1A, and named loci such as COG8 overlap several genes too).
.dndscv_spanning_models = function(RefCDS){
  g = vapply(RefCDS, function(x) x$gene_name, "")
  clone = grepl("^[A-Z]{1,2}[0-9]{5,6}\\.[0-9]+$", g)
  if(!any(clone)) return(character())
  ex = do.call(rbind, lapply(seq_along(RefCDS), function(i){
    iv = RefCDS[[i]]$intervals_cds
    data.frame(gene = g[i], chr = RefCDS[[i]]$chr, start = iv[, 1], end = iv[, 2])
  }))
  gr = GenomicRanges::GRanges(ex$chr, IRanges::IRanges(ex$start, ex$end), gene = ex$gene)
  q = gr[gr$gene %in% g[clone]]
  ol = GenomicRanges::findOverlaps(q, gr)
  pairs = unique(data.frame(g = q$gene[S4Vectors::queryHits(ol)], other = gr$gene[S4Vectors::subjectHits(ol)]))
  pairs = pairs[pairs$g != pairs$other, ]
  cand = names(which(table(pairs$g) >= 2))
  overlaps = function(a, b) any(IRanges::overlapsAny(gr[gr$gene == a], gr[gr$gene == b]))
  cand[vapply(cand, function(x){
    o = pairs$other[pairs$g == x]
    any(utils::combn(o, 2, FUN = function(p) !overlaps(p[1], p[2])))
  }, logical(1))]
}

# per gene: share of non-silent mutations from unmatched tumours, and share at the most recurrent site
.dndscv_site_summary = function(sel, annotmuts, meta){
  am = annotmuts[annotmuts$impact != "Synonymous", , drop = FALSE]
  unmatched = meta$sample_id[!meta$pairing_status %in% "matched"]
  am$unm = am$sampleID %in% unmatched
  am$site = paste(am$chr, am$pos, am$mut)
  by_gene = split(am, am$gene)
  s = data.frame(gene_name = names(by_gene),
                 n_matched = vapply(by_gene, function(x) sum(!x$unm), numeric(1)),
                 frac_unmatched = vapply(by_gene, function(x) mean(x$unm), numeric(1)),
                 top_site_frac = vapply(by_gene, function(x) max(table(x$site)) / nrow(x), numeric(1)))
  i = match(sel$gene_name, s$gene_name)
  sel$n_matched = s$n_matched[i]
  sel$frac_unmatched = s$frac_unmatched[i]
  sel$top_site_frac = s$top_site_frac[i]
  sel
}

#' @title The curated dNdScv gene blacklist
#'
#' @description Genes whose dNdScv results reflect read mis-mapping or germline
#' variants rather than somatic selection: members of multi-copy families
#' (PRAMEF, KIR, SPATA31, FRG2, SPANX, PPIAL4, NBPF, FAM72, GOLGA6L, VCX, CNTNAP3,
#' LILR, KRTAP10, AGAP), a few
#' single genes (RPTN, CRLF2, TBC1D29, RPL10, MAGEC1, TPRXL, NOP16, AC243756.1, and
#' AC097634.4, a clone-named model over FOXP1's exons) and two read-throughs that were significant
#' only as copies of their parent genes (all read-throughs are also excluded by
#' rule; see [run_dndscv()]). Found with
#' [find_dndscv_blacklist_candidates()], reviewed, and extended to whole
#' families, so a smaller cohort can't let another member through. See
#' `inst/extdata/dndscv_blacklist.tsv` (columns `gene`, `family`, `reason`,
#' `evidence`, `action`). [run_dndscv()] applies it by default.
#'
#' Rows with `action` "flag" (retrocopies such as EIF5AL1 and FKBP1C) are not
#' excluded: [run_dndscv()] keeps them in the ranking and reports their reason
#' in its `flag` column.
#'
#' @return A data frame of blacklisted (`action` "exclude") and flagged genes.
#' @export
#'
#' @examples
#' head(get_dndscv_blacklist())
get_dndscv_blacklist = function(){
  f = system.file("extdata", "dndscv_blacklist.tsv", package = "GAMBLR.utils")
  utils::read.delim(f, comment.char = "#")
}

#' @title Candidate additions to the dNdScv blacklist
#'
#' @description Genes significant in a [run_dndscv()] result that have no (or
#' almost no) non-silent mutations in tumours with a matched normal, although
#' the cohort's matched tumours should have contributed several: the signature
#' of germline variants or mis-mapped reads, which matched normals remove.
#' Review each candidate (and its gene family) before adding it to
#' `inst/extdata/dndscv_blacklist.tsv`.
#'
#' The rule compares a gene with its own cohort, so it works in cohorts that are
#' mostly unmatched, where a fixed share of unmatched mutations would flag real
#' drivers. It needs enough matched tumours to expect mutations there; in small
#' cohorts the signal is too weak, which is why the blacklist is a curated list
#' and not this rule.
#'
#' @param dndscv_result A [run_dndscv()] result from metadata with
#'   `pairing_status` (or that table read back from a file).
#' @param max_matched Largest number of non-silent mutations in matched tumours.
#'   Default 0.
#' @param min_expected_matched Smallest number of matched-tumour mutations
#'   expected if the gene's mutations were spread like the cohort's tumours
#'   (non-silent mutations x share of matched tumours). Default 3.
#' @param max_q Largest `qglobal_cv`. Default 0.1.
#' @param cohort_frac_unmatched Share of the cohort's tumours without a matched
#'   normal. Taken from the result's `samples` attribute when there is one;
#'   give it for a table read back from a file.
#'
#' @return The candidate rows, most expected matched mutations first, with
#'   `expected_matched` added.
#' @export
#'
#' @examples
#' \dontrun{
#' sel = run_dndscv(maf, meta)
#' find_dndscv_blacklist_candidates(sel)
#' }
find_dndscv_blacklist_candidates = function(dndscv_result,
                                            max_matched = 0,
                                            min_expected_matched = 3,
                                            max_q = 0.1,
                                            cohort_frac_unmatched = NULL){
  if(!"n_matched" %in% colnames(dndscv_result)){
    stop("dndscv_result has no n_matched: run run_dndscv() with metadata that has pairing_status")
  }
  if(is.null(cohort_frac_unmatched)){
    meta = attr(dndscv_result, "samples")
    if(is.null(meta) || !"pairing_status" %in% colnames(meta)){
      stop("give cohort_frac_unmatched: dndscv_result has no samples attribute with pairing_status")
    }
    cohort_frac_unmatched = mean(!meta$pairing_status %in% "matched")
  }
  r = dndscv_result
  n_nonsilent = r$n_matched / (1 - r$frac_unmatched)
  all_unm = which(r$frac_unmatched == 1)
  n_nonsilent[all_unm] = (r$n_mis + r$n_non + r$n_spl + r$n_ind)[all_unm]
  r$expected_matched = n_nonsilent * (1 - cohort_frac_unmatched)
  keep = !is.na(r$qglobal_cv) & r$qglobal_cv <= max_q & !is.na(r$n_matched) &
    r$n_matched <= max_matched & r$expected_matched >= min_expected_matched
  r = r[keep, , drop = FALSE]
  r = r[order(-r$expected_matched), , drop = FALSE]
  rownames(r) = NULL
  r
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
.dndscv_input = function(maf_data, sample_ids, chr_prefix = FALSE){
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
                    chr = paste0(if(chr_prefix) "chr" else "", sub("^chr", "", as.character(maf$Chromosome))),
                    pos = as.integer(maf$Start_Position),
                    ref = as.character(maf$Reference_Allele),
                    mut = as.character(maf$Tumor_Seq_Allele2))
  unique(muts)
}
