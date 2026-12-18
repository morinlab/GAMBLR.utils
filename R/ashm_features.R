#' @title Count mutations in aSHM regions
#'
#' @description Count every mutation of each sample that falls in each of a set
#' of aSHM (aberrant somatic hypermutation) regions, giving one column per
#' region.
#'
#' @details Unlike the gene-level non-coding features of
#' \code{\link{assemble_genetic_features}}, which count a gene's non-coding
#' mutations wherever the MAF places them, this counts mutations by position
#' within each named region, so a gene with more than one aSHM region (e.g.
#' PAX5's TSS and intron 1) gives a feature for each.
#'
#' Every mutation in the region counts, whatever its
#' \code{Variant_Classification}: aSHM regions are promoters, introns and
#' untranslated regions, so a coding-only MAF will give almost nothing. Pass a
#' MAF that still has its non-coding rows (the function warns if none are
#' present).
#'
#' Counts are raw. To call a sample positive for a region, see
#' \code{\link{binarise_ashm_counts}}.
#'
#' @param maf_data A data frame in MAF format, with at least Chromosome,
#'      Start_Position and Tumor_Sample_Barcode. Required.
#' @param regions A data frame of regions, one row each. The chromosome, start
#'      and end columns are taken from chrom/start/end, Chromosome/Start_Position/
#'      End_Position, or the chr_name/hg19_start/hg19_end (hg38_start/hg38_end)
#'      of GAMBLR.data's somatic_hypermutation_locations_* tables. Region names
#'      come from a "name" column if there is one, otherwise from gene and
#'      region joined by "_". Required.
#' @param these_samples_metadata Metadata whose sample_id column gives the rows
#'      of the result, so samples with no mutation in any region still get a row
#'      of zeroes. Defaults to the samples in maf_data.
#' @param verbose Report how many mutations fell in a region. Default FALSE.
#'
#' @return A data frame with one row per sample (sample_id as rownames) and one
#'      column per region, holding mutation counts.
#'
#' @import dplyr tidyr
#' @export
#'
#' @examples
#' \dontrun{
#' regions = GAMBLR.data::somatic_hypermutation_locations_GRCh37_v0.2
#' counts = count_ashm_mutations(my_maf, regions, my_metadata)
#' }
count_ashm_mutations = function(maf_data,
                                regions,
                                these_samples_metadata = NULL,
                                verbose = FALSE){
  if(missing(maf_data) || is.null(maf_data)){
    stop("maf_data is required")
  }
  if(missing(regions) || is.null(regions)){
    stop("regions is required, e.g. ",
         "GAMBLR.data::somatic_hypermutation_locations_GRCh37_v0.2")
  }
  maf = as.data.frame(maf_data)
  needed = c("Chromosome", "Start_Position", "Tumor_Sample_Barcode")
  missing_cols = setdiff(needed, colnames(maf))
  if(length(missing_cols) > 0){
    stop("maf_data is missing required column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  bed = .ashm_regions_to_bed(regions)

  if("Variant_Classification" %in% colnames(maf)){
    noncoding = !maf$Variant_Classification %in% GAMBLR.helpers::vc_nonSynonymous
    if(!any(noncoding)){
      warning("maf_data has no non-coding mutations, so aSHM region counts ",
              "will be near zero. aSHM regions are mostly non-coding; pass a ",
              "MAF that still has those rows.")
    }
  }

  sample_ids = if(is.null(these_samples_metadata)){
    unique(as.character(maf$Tumor_Sample_Barcode))
  }else{
    if(!"sample_id" %in% colnames(these_samples_metadata)){
      stop("these_samples_metadata must have a sample_id column")
    }
    unique(as.character(these_samples_metadata$sample_id))
  }

  maf$Chromosome = gsub("^chr", "", as.character(maf$Chromosome))
  maf$Start_Position = as.numeric(maf$Start_Position)
  if(!"End_Position" %in% colnames(maf)){
    maf$End_Position = maf$Start_Position
  }
  maf$End_Position = as.numeric(maf$End_Position)
  maf = maf[maf$Tumor_Sample_Barcode %in% sample_ids, , drop = FALSE]

  overlap = GAMBLR.helpers::cool_overlaps(
    data1 = maf,
    data2 = bed,
    columns2 = c("chrom", "start", "end")
  )
  if(verbose){
    message(nrow(overlap), " of ", nrow(maf),
            " mutation(s) fell in one of ", nrow(bed), " aSHM region(s)")
  }

  counts = as.data.frame(matrix(0L, nrow = length(sample_ids),
                                ncol = nrow(bed),
                                dimnames = list(sample_ids, bed$name)))
  if(nrow(overlap) > 0){
    tallied = overlap %>%
      dplyr::count(Tumor_Sample_Barcode, name) %>%
      dplyr::filter(!is.na(name))
    rows = match(as.character(tallied$Tumor_Sample_Barcode), sample_ids)
    cols = match(as.character(tallied$name), colnames(counts))
    keep = !is.na(rows) & !is.na(cols)
    counts[cbind(rows[keep], cols[keep])] = as.integer(tallied$n[keep])
  }
  counts
}

# regions as given (GAMBLR.data's somatic_hypermutation_locations_*, a plain
# bed, or anything with a name column) to chrom/start/end/name, chr-prefix free
.ashm_regions_to_bed = function(regions){
  bed = as.data.frame(regions)
  pick = function(candidates, what){
    found = intersect(candidates, colnames(bed))
    if(length(found) == 0){
      stop("regions needs a ", what, " column, one of: ",
           paste(candidates, collapse = ", "))
    }
    found[1]
  }
  chrom_col = pick(c("chrom", "Chromosome", "chr_name", "chr"), "chromosome")
  start_col = pick(c("start", "Start_Position", "hg19_start", "hg38_start",
                     "start_position"), "start")
  end_col = pick(c("end", "End_Position", "hg19_end", "hg38_end",
                   "end_position"), "end")
  if("name" %in% colnames(bed)){
    region_names = as.character(bed[["name"]])
  }else if(all(c("gene", "region") %in% colnames(bed))){
    region_names = paste(bed[["gene"]], bed[["region"]], sep = "_")
  }else{
    stop("regions needs a name column, or both gene and region columns")
  }
  if(any(duplicated(region_names))){
    stop("region names must be unique; these repeat: ",
         paste(unique(region_names[duplicated(region_names)]), collapse = ", "))
  }
  data.frame(
    chrom = gsub("^chr", "", as.character(bed[[chrom_col]])),
    start = as.numeric(bed[[start_col]]),
    end = as.numeric(bed[[end_col]]),
    name = region_names,
    stringsAsFactors = FALSE
  )
}

#' @title Call samples positive for aSHM regions
#'
#' @description Turn the raw region counts of
#' \code{\link{count_ashm_mutations}} into 0/1 features, each region on its own
#' threshold: a sample is positive when its count is at least \code{offset}
#' above the median count of a reference group.
#'
#' @details This is the rule of Dreval et al. 2023 (PMID 37084389), whose cFL
#' and dFL subgroups of follicular lymphoma used aSHM features called this way:
#' "we first calculated the median number of mutations across the region in all
#' DLBCLs. A sample was considered positive for aSHM when the number of
#' mutations in this region was at least 3 above the median." Pass the DLBCLs as
#' \code{reference_samples} to reproduce it.
#'
#' The threshold is a property of the reference group, not of the sample being
#' called, so the same tumour can be positive against one reference and negative
#' against another. Keep the reference fixed when calling new samples against a
#' trained model: the thresholds used are returned as the "thresholds" attribute
#' so they can be passed back in as \code{thresholds}.
#'
#' @param counts A data frame or matrix of counts, samples in rows and regions
#'      in columns, as \code{\link{count_ashm_mutations}} returns. Required.
#' @param reference_samples The rownames of the samples whose median sets each
#'      region's threshold. Defaults to every row of counts.
#' @param offset How far above the reference median a count must reach to be
#'      positive. Default 3, as published.
#' @param thresholds Optional named vector of thresholds to use instead of
#'      computing them, e.g. the attribute of an earlier call.
#'
#' @return A matrix of 0 and 1 with the dimensions of counts, carrying the
#'      thresholds used as its "thresholds" attribute.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' counts = count_ashm_mutations(my_maf, regions, my_metadata)
#' dlbcl = my_metadata$sample_id[my_metadata$pathology == "DLBCL"]
#' features = binarise_ashm_counts(counts, reference_samples = dlbcl)
#' }
binarise_ashm_counts = function(counts,
                                reference_samples = NULL,
                                offset = 3,
                                thresholds = NULL){
  mat = as.matrix(counts)
  if(!is.numeric(mat)){
    stop("counts must be numeric")
  }
  if(is.null(thresholds)){
    reference = if(is.null(reference_samples)){
      rep(TRUE, nrow(mat))
    }else{
      rownames(mat) %in% as.character(reference_samples)
    }
    if(!any(reference)){
      stop("none of reference_samples are rows of counts")
    }
    thresholds = apply(mat[reference, , drop = FALSE], 2,
                       function(x) stats::median(x, na.rm = TRUE)) + offset
  }else{
    missing_cols = setdiff(colnames(mat), names(thresholds))
    if(length(missing_cols) > 0){
      stop("thresholds has no value for region(s): ",
           paste(missing_cols, collapse = ", "))
    }
    thresholds = thresholds[colnames(mat)]
  }
  called = sweep(mat, 2, thresholds, FUN = ">=")
  called = matrix(as.integer(called), nrow = nrow(mat), ncol = ncol(mat),
                  dimnames = dimnames(mat))
  called[is.na(mat)] = NA
  attr(called, "thresholds") = thresholds
  called
}
