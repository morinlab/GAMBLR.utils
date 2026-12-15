#' Prepare GISTIC input files
#'
#' @param these_samples_metadata A data frame with metadata.
#' @param projection The projection to operate on. Default is grch37.
#' @param output_dir The path to the directory to write outputs.
#' @param source_rule How \code{\link[GAMBLR.results]{get_cn_segments}} chooses
#' each sample's segments. Default \code{"preference"}, which reads the
#' per-pipeline merges. Do NOT use the default \code{"cnv_master"} here: that
#' combined merge is a separately built artifact and currently omits whole
#' cohorts (e.g. the MOHCCN genomes), which would silently shrink the cohort.
#' @param pipeline,priority Optional, passed to
#' \code{\link[GAMBLR.results]{get_cn_segments}} to force or rank callers. Use
#' these to keep a run to a single caller. Naming a \code{pipeline} supersedes
#' \code{source_rule}, which is then not passed on: the two are mutually
#' exclusive in \code{get_cn_segments}.
#' @param max_segments Samples with more than this many real segments are
#' dropped before the markers file is built; filler (dummy) segments are not
#' counted, since they roughly double every sample's total. Default 210, which is median + 10 IQR in
#' the GAMBL FL genome cohort. Set to NULL to keep every sample, in which case
#' the over-segmented ones are only warned about. The markers file is derived
#' from segment boundaries and GISTIC takes both its resolution and its
#' per-marker background from that grid, so a few shattered profiles otherwise
#' set the background for the whole cohort: in the FL genomes, 12 of 530 samples
#' held 84.7 percent of the unique marker positions. GISTIC's own
#' \code{-maxseg} does not help, because it excludes a sample from the analysis
#' only after the markers have been built from it.
#' @param min_segment_length Real segments shorter than this many bases are
#' dropped; filler (dummy) segments are exempt, since dropping a short one
#' would reopen the gap it was written to close. Default 1000; NULL keeps them. Sub-kilobase segments are calling or merge
#' artifacts rather than biology, and GISTIC dies on them: a recurrent 21 base
#' interval at chr3:196318471-196318492, carried by 5 of the FL genomes at log
#' ratios up to 3.32, became an amplification peak bracketed by two markers 21
#' bases apart, and scoring it raised a floating point exception. In that cohort
#' the default removed 60 of 32847 segments (0.18 percent), the shortest
#' surviving segment being 1002 bases.
#' @param cap_log_ratio Log ratios are clamped to plus or minus this value.
#' Default 3; NULL leaves them alone. A homozygous deletion has no finite log
#' ratio, so callers emit a sentinel instead (-10 occurs 20 times in the FL
#' genomes) and GISTIC reads it as a measured amplitude, letting a handful of
#' segments dominate the deletion scores. Capping keeps the event at full
#' confidence rather than discarding it; the default touched 47 segments (0.14
#' percent) of the FL genomes.
#' @param flavour Deprecated. Anything other than "combined" is passed as
#' \code{pipeline}.
#' @param overwrite Whether to overwrite the existing outputs. Default is FALSE.
#' @param verbose Report the pipelines, seq_types and segment-count outliers in
#' the assembled cohort. Default TRUE.
#'
#' @details GISTIC estimates its background from the data it is given, and the
#' markers file written here is derived from the segment boundaries, so the
#' caller or platform contributing the most breakpoints sets that background.
#' Mixing sequencing platforms or copy number callers in one run is therefore
#' not advisable: exome calling misses focal deep deletions while over-calling
#' overall, so a pooled run both manufactures peaks where capture is
#' artefactual and suppresses the focal deletions that only genomes detect.
#' Run each platform separately and compare the peak lists. This function warns
#' when it sees more than one seq_type or pipeline.
#'
#' @return Invisibly, a list with the paths of the \code{seg} and
#' \code{markers} files written.
#' @export
#'
#' @examples
#'\dontrun{
#' BL_meta = get_gambl_metadata() %>% 
#'   dplyr::filter(pathology=="BL")
#' prepare_gistic_inputs(BL_meta,
#'                       "hg38",
#'                       "/Users/rmorin/Desktop/GISTIC2/BL/",
#'                       "battenberg")
#'
#'
#' # Genomes only: one platform, and Battenberg for all but a handful of
#' # samples once the QC gates have been applied.
#' FL_meta = get_gambl_metadata() %>%
#'   dplyr::filter(pathology == "FL", seq_type == "genome")
#' prepare_gistic_inputs(FL_meta,
#'                       projection = "grch37",
#'                       output_dir = "/Users/rmorin/Desktop/GISTIC2/FL_genome/")
#'
#' # Capture separately, held to a single caller
#' FL_cap = get_gambl_metadata() %>%
#'   dplyr::filter(pathology == "FL", seq_type == "capture")
#' prepare_gistic_inputs(FL_cap,
#'                       output_dir = "/Users/rmorin/Desktop/GISTIC2/FL_capture/",
#'                       pipeline = "purecn")
#' }
prepare_gistic_inputs <- function(these_samples_metadata,
                                  projection = "grch37",
                                  output_dir = "/Users/rmorin/Desktop/GISTIC2/",
                                  source_rule = "preference",
                                  pipeline = NULL,
                                  priority = NULL,
                                  max_segments = 210,
                                  min_segment_length = 1000,
                                  cap_log_ratio = 3,
                                  flavour = "combined",
                                  overwrite = FALSE,
                                  verbose = TRUE) {
    if(!identical(flavour, "combined")){
      warning("flavour is deprecated; passing it as pipeline = \"", flavour, "\"")
      if(is.null(pipeline)) pipeline <- flavour
    }
    if(!is.null(max_segments)){
      if(!is.numeric(max_segments) || length(max_segments) != 1 ||
         is.na(max_segments) || max_segments < 1){
        stop("max_segments must be a single positive number, or NULL")
      }
    }
    if(!is.null(min_segment_length)){
      if(!is.numeric(min_segment_length) || length(min_segment_length) != 1 ||
         is.na(min_segment_length) || min_segment_length < 0){
        stop("min_segment_length must be a single non-negative number, or NULL")
      }
    }
    if(!is.null(cap_log_ratio)){
      if(!is.numeric(cap_log_ratio) || length(cap_log_ratio) != 1 ||
         is.na(cap_log_ratio) || cap_log_ratio <= 0){
        stop("cap_log_ratio must be a single positive number, or NULL")
      }
    }
    #check that output directory exists
    if(!dir.exists(output_dir)){
      stop("you must provide an existing path")
    }
    markers <- paste0(output_dir, "markers")
    out_seg <- paste0(output_dir, "all.seg")
    if(!overwrite){
      if(file.exists(markers)|file.exists(out_seg)){
        print("output files already exist in this directory")
        stop("If you want to clobber these, re-run with overwrite = TRUE")
      }
    }
    # get the seg_data. fill_missing_with is gone from get_cn_segments; the
    # argument used to be passed here and made every call an error.
    cn_args <- list(
        these_samples_metadata = these_samples_metadata,
        projection = projection,
        keep_dummy_segments = TRUE
    )
    # get_cn_segments takes pipeline or source_rule, never both: naming one
    # caller supersedes any rule for choosing among several. Passing both made
    # every pipeline = call an error ("give pipeline or source_rule, not both"),
    # so holding a run to one caller was impossible.
    if(!is.null(pipeline)){
      cn_args$pipeline <- pipeline
    } else {
      cn_args$source_rule <- source_rule
    }
    if(!is.null(priority)) cn_args$priority <- priority
    seg_for_gistic <- do.call(get_cn_segments, cn_args)
    seg_for_gistic <- as.data.frame(seg_for_gistic)
    #check how many samples we have data from
    u_id = length(unique(seg_for_gistic$ID))
    print(paste("got data from",u_id,"sample IDs"))

    # Drop over-segmented samples before anything downstream, because the
    # markers file is built from segment boundaries: in the FL genome cohort 12
    # of 530 samples (2.3%) held 84.7% of the unique marker positions, so a
    # handful of samples were setting the resolution and the per-marker
    # background for everyone. GISTIC's own -maxseg only removes a sample from
    # the analysis after the markers have already been built from it.
    if(!is.null(max_segments)){
      # count real segments only: filler segments are added to give gap-free
      # coverage and would otherwise roughly double every sample's count,
      # pushing ordinary samples past the threshold
      real_only <- if("dummy_segment" %in% colnames(seg_for_gistic)){
        seg_for_gistic[!seg_for_gistic$dummy_segment %in% 1, , drop = FALSE]
      } else seg_for_gistic
      per_all <- table(real_only$ID)
      drop_ids <- names(per_all)[per_all > max_segments]
      if(length(drop_ids)){
        message("dropping ", length(drop_ids), " over-segmented sample(s) ",
                "(> max_segments = ", max_segments, " segments): ",
                paste0(drop_ids, " (", per_all[drop_ids], ")",
                       collapse = ", "))
        seg_for_gistic <- seg_for_gistic[
          !seg_for_gistic$ID %in% drop_ids, , drop = FALSE]
        print(paste("retained", length(unique(seg_for_gistic$ID)),
                    "sample IDs"))
      }
      if(!nrow(seg_for_gistic)){
        stop("max_segments = ", max_segments, " removed every sample")
      }
    }

    # GISTIC's background comes from the data, and the markers below come from
    # the segment boundaries, so a mixed cohort lets the densest caller set the
    # background. Say so rather than letting it pass silently.
    if(verbose){
      if("pipeline" %in% colnames(seg_for_gistic)){
        pl <- tapply(seg_for_gistic$pipeline, seg_for_gistic$ID,
                     function(x) x[1])
        message("pipelines in this cohort: ",
                paste(names(sort(table(pl), decreasing = TRUE)),
                      sort(table(pl), decreasing = TRUE),
                      sep = " ", collapse = ", "))
        if(length(unique(pl)) > 1){
          warning("more than one copy number caller in this cohort (",
                  paste(sort(unique(pl)), collapse = ", "), "). Callers differ ",
                  "in segment density, so the markers file and GISTIC's ",
                  "background will be dominated by the densest one. Consider ",
                  "pipeline = to hold the run to one caller.")
        }
      }
      st <- these_samples_metadata$seq_type[
        match(unique(seg_for_gistic$ID), these_samples_metadata$sample_id)]
      st <- st[!is.na(st)]
      if(length(unique(st)) > 1){
        warning("more than one seq_type in this cohort (",
                paste(sort(unique(st)), collapse = ", "), "). Exome copy ",
                "number misses focal deep deletions while over-calling ",
                "overall, so a pooled run will both manufacture and suppress ",
                "peaks. Run the platforms separately.")
      }
      per <- table(seg_for_gistic$ID)
      message("segments per sample: median ", stats::median(per), ", IQR ",
              paste(round(stats::quantile(per, c(0.25, 0.75))), collapse = "-"),
              ", max ", max(per))
      # Only relevant when the caller has switched the filter off: with
      # max_segments set, the over-segmented samples are already gone.
      if(is.null(max_segments)){
        cut_hi <- stats::median(per) + 10 * stats::IQR(per)
        if(any(per > cut_hi)){
          warning(sum(per > cut_hi), " sample(s) are heavily over-segmented ",
                  "(> median + 10 IQR = ", round(cut_hi), " segments): ",
                  paste(names(per)[per > cut_hi], collapse = ", "),
                  ". These dominate the marker set and max_segments is NULL, ",
                  "so they are kept; consider excluding them.")
        }
      }
    }
    # GISTIC wants exactly six columns. Name them: get_cn_segments now also
    # returns "module" and "CN", so the old select(ID:log.ratio) range wrote an
    # 8-column file with the pipeline name sitting in the num-markers slot.
    # LOH_flag occupies that slot by GAMBL convention (GISTIC takes its markers
    # from -mk and ignores the column), matching lcr-scripts
    # generate_smr_inputs.R.
    # dummy_segment is carried through the filters below and dropped before
    # writing: the filler is what gives every sample gap-free coverage, so the
    # length filter must not touch it.
    has_dummy <- "dummy_segment" %in% colnames(seg_for_gistic)
    seg_for_gistic <- seg_for_gistic %>%
        dplyr::select(ID, chrom, start, end, LOH_flag, log.ratio,
                      dplyr::any_of("dummy_segment")) %>%
        mutate(LOH_flag = ifelse(is.na(LOH_flag) | LOH_flag == 99,
                                 0, LOH_flag))

    # Sub-kilobase "segments" are calling or merge artifacts, not biology, and
    # they crash GISTIC: a recurrent 21 bp interval at chr3:196318471-196318492
    # carried by 5 FL genomes at log ratios up to 3.32 became an amplification
    # peak whose two flanking markers were 21 bp apart, and scoring it raised a
    # floating point exception. Several other chromosomes hold the same trap.
    if(!is.null(min_segment_length)){
      too_short <- (seg_for_gistic$end - seg_for_gistic$start) <
        min_segment_length
      # filler segments are exempt: dropping a short one reopens the gap it
      # was written to close, and GISTIC discards any marker that is NA in any
      # sample
      if(has_dummy) too_short <- too_short & !seg_for_gistic$dummy_segment %in% 1
      if(any(too_short)){
        message("dropping ", sum(too_short), " segment(s) shorter than ",
                "min_segment_length = ", min_segment_length, " bp, from ",
                length(unique(seg_for_gistic$ID[too_short])), " sample(s)")
        seg_for_gistic <- seg_for_gistic[!too_short, , drop = FALSE]
      }
    }

    # Extreme log ratios carry far more weight than they deserve. A homozygous
    # deletion has no finite log ratio, so the callers emit a sentinel (-10
    # appears 20 times in the FL genomes); GISTIC reads that as a measured
    # amplitude and lets it dominate the deletion scores. Cap rather than drop,
    # so the event is still counted at full confidence.
    if(!is.null(cap_log_ratio)){
      n_cap <- sum(abs(seg_for_gistic$log.ratio) > cap_log_ratio,
                   na.rm = TRUE)
      if(n_cap){
        message("capping ", n_cap, " segment(s) with |log.ratio| > ",
                cap_log_ratio, " (range ",
                round(min(seg_for_gistic$log.ratio), 2), " to ",
                round(max(seg_for_gistic$log.ratio), 2), ")")
        seg_for_gistic$log.ratio <- pmax(pmin(seg_for_gistic$log.ratio,
                                              cap_log_ratio),
                                         -cap_log_ratio)
      }
    }

    if(has_dummy){
      message("coverage: ", sum(seg_for_gistic$dummy_segment %in% 1),
              " filler segment(s) of ", nrow(seg_for_gistic),
              " give every sample gap-free coverage")
      seg_for_gistic <- dplyr::select(seg_for_gistic, -dummy_segment)
    } else {
      warning("these segments have no dummy_segment column, so per-sample ",
              "coverage has gaps. GISTIC discards any marker that is NA in ",
              "any sample: with the FL genomes that threw away 44% of the ",
              "marker grid. Regenerate the merge with merge_segs_per_tool.py ",
              "--fill-gaps.")
    }
    print("checking for overlapping segments")
    seg_for_gistic <- check_overlap(seg_for_gistic)

    if ("overlap" %in% seg_for_gistic$overlap_status) {
        print("resolving overlapping segments")
        seg_for_gistic <- solve_overlap(seg_for_gistic)
    } else {
      seg_for_gistic <- seg_for_gistic %>%
            select(-overlap_status, -region_size)
    }

    # write to disk and make markers file
    write_tsv(seg_for_gistic, file = out_seg)
    print("processing for GISTIC")
    # Markers are the unique segment boundaries. This used to shell out to
    # sed/cut/sort/uniq/nl, which sorted positions descending within a
    # chromosome and left nl's leading whitespace in the first column; doing it
    # in R is deterministic, needs no coreutils, and writes clean columns.
    mk <- unique(data.frame(
        chrom = c(as.character(seg_for_gistic$chrom),
                  as.character(seg_for_gistic$chrom)),
        pos   = c(as.numeric(seg_for_gistic$start),
                  as.numeric(seg_for_gistic$end)),
        stringsAsFactors = FALSE
    ))
    # Sort numerically, then X/Y. Ordering by first appearance in the seg file
    # gave 1..9, X, 10.. because chrom is character, and GISTIC answers that
    # with "Markers in markersfile require sorting!".
    chrom_rank <- suppressWarnings(as.numeric(mk$chrom))
    chrom_rank[mk$chrom == "X"] <- 23
    chrom_rank[mk$chrom == "Y"] <- 24
    chrom_rank[is.na(chrom_rank)] <- 99
    mk <- mk[order(chrom_rank, mk$pos), , drop = FALSE]

    mk <- data.frame(marker = paste0("mk", seq_len(nrow(mk))),
                     chrom = mk$chrom,
                     # format() rather than the numeric column: write.table
                     # wrote round positions in scientific notation (3.8e+07),
                     # which GISTIC cannot read as a coordinate.
                     pos = format(mk$pos, scientific = FALSE, trim = TRUE),
                     stringsAsFactors = FALSE)
    utils::write.table(mk, file = markers, sep = "\t", quote = FALSE,
                       row.names = FALSE, col.names = FALSE)
    print(paste("wrote", nrow(mk), "markers"))
    print("done!")
    # GISTIC2 is only packaged for linux-64 (it needs the MATLAB Compiler
    # Runtime), so this runs at the GSC, not on a Mac. The environment recipe
    # and the option set below match lcr-modules/modules/gistic2.
    refgene_mat <- switch(projection,
        grch37 = "hg19.UCSC.add_miR.140312.refgene.mat",
        hg19   = "hg19.UCSC.add_miR.140312.refgene.mat",
        hg38   = "hg38.UCSC.add_miR.160920.refgene.mat",
        grch38 = "hg38.UCSC.add_miR.160920.refgene.mat",
        paste0("<no bundled MAT known for projection ", projection, ">"))
    message("\nTo run GISTIC on these inputs:\n\n",
            "  # environment (linux-64 only; see ",
            "system.file(\"extdata\", \"gistic2.yaml\", package = \"GAMBLR.utils\"))\n",
            "  conda env create -f gistic2.yaml && conda activate gistic2\n\n",
            "  # reference: ships with the conda package. The morinlab\n",
            "  # gistic2_references download that lcr-modules wgets now\n",
            "  # returns 403, so use the bundled files instead.\n",
            "  REFGENE=$CONDA_PREFIX/share/gistic2-2.0.23-1/refgenefiles/",
            refgene_mat, "\n\n",
            "  gistic2 -b <output_basedir> \\\n",
            "    -seg ", out_seg, " \\\n",
            "    -mk ", markers, " \\\n",
            "    -refgene $REFGENE \\\n",
            "    -genegistic 1 -broad 1 -savegene 1 -conf 0.90 -v 30 ",
            "-saveseg 0 -savedata 0 \\\n",
            "    -gcm extreme -maxseg 5000 -brlen 0.5 -js 1 -qvt 0.5 -td 0.05\n\n",
            "  # -maxseg 5000 drops over-segmented samples; see the warning ",
            "above if any were flagged.\n",
            "  # For a production run prefer the lcr-modules gistic2 module, ",
            "which sweeps several\n  # confidence levels and collects the ",
            "outputs -- but patch its _gistic2_download_ref\n  # rule first, ",
            "since the URL it wgets is dead.")

    invisible(list(seg = out_seg, markers = markers))
}


check_overlap <- function(seg) {
    highest_end <- 0
    overlap <- c()
    region_sizes <- c()
    for (i in 1:nrow(seg)) {
        if (i > 1 && seg$ID[i] == seg$ID[i - 1] && seg$chrom[i] == seg$chrom[i - 1]) {
            if (seg$start[i] >= highest_end) {
                overlap[i] <- "NOToverlap"
                region_sizes[i] <- "FALSE"
            } else {
                overlap[i] <- "overlap"
                region_sizes[i] <- (seg$end[i] - seg$start[i])
            }
            if (seg$end[i] > highest_end) {
                highest_end <- seg$end[i]
            }
        } else {
            highest_end <- seg$end[i]
            overlap[i] <- "NA"
            region_sizes[i] <- (seg$end[i] - seg$start[i])
        }
    }
    seg <- seg %>% mutate(overlap_status = overlap, region_size = region_sizes)
    return(seg)
}

solve_overlap <- function(seg) {
    num_overlap <- which(seg$overlap_status == "overlap")
    num_pre_overlap_sorted <- (unique(sort(c(num_overlap - 1, num_overlap))))
    non_overlap <- seg[-num_pre_overlap_sorted, ]
    seg <- seg[num_pre_overlap_sorted, ]
    for (i in 1:nrow(seg)) {
        if (seg$overlap_status[i] == "overlap") {
            if (seg$end[i] < seg$end[i - 1]) {
                new_row1 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$start[i - 1],
                    end = seg$start[i],
                    LOH_flag = seg$LOH_flag[i - 1],
                    log.ratio = seg$log.ratio[i - 1],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                new_row2 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$end[i],
                    end = seg$end[i - 1],
                    LOH_flag = seg$LOH_flag[i - 1],
                    log.ratio = seg$log.ratio[i - 1],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                seg <- seg[-(i - 1), ]
                seg <- rbind(seg, new_row1, new_row2)
            } else if (seg$start[i - 1] == seg$start[i]) {
                new_row <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$end[i - 1],
                    end = seg$end[i],
                    LOH_flag = seg$LOH_flag[i],
                    log.ratio = seg$log.ratio[i],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                seg <- seg[-(i), ]
                seg <- rbind(seg, new_row)
            } else if (seg$region_size[i] < seg$region_size[i - 1]) {
                new_row1 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$start[i - 1],
                    end = seg$start[i],
                    LOH_flag = seg$LOH_flag[i - 1],
                    log.ratio = seg$log.ratio[i - 1],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                new_row2 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$start[i],
                    end = seg$end[i - 1],
                    LOH_flag = seg$LOH_flag[i],
                    log.ratio = seg$log.ratio[i],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                new_row3 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$end[i - 1],
                    end = seg$end[i],
                    LOH_flag = seg$LOH_flag[i],
                    log.ratio = seg$log.ratio[i],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                seg <- seg[-c(i, i - 1), ]
                seg <- rbind(seg, new_row1, new_row2, new_row3)
            } else if (seg$region_size[i] > seg$region_size[i - 1]) {
                new_row1 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$start[i - 1],
                    end = seg$start[i],
                    LOH_flag = seg$LOH_flag[i - 1],
                    log.ratio = seg$log.ratio[i - 1],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                new_row2 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$start[i],
                    end = seg$end[i - 1],
                    LOH_flag = seg$LOH_flag[i - 1],
                    log.ratio = seg$log.ratio[i - 1],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                new_row3 <- data.frame(
                    ID = seg$ID[i],
                    chrom = seg$chrom[i],
                    start = seg$end[i - 1],
                    end = seg$end[i],
                    LOH_flag = seg$LOH_flag[i],
                    log.ratio = seg$log.ratio[i],
                    overlap_status = "NOToverlap",
                    region_size = "FALSE"
                )
                seg <- seg[-c(i, i - 1), ]
                seg <- rbind(seg, new_row1, new_row2, new_row3)
            }
        }
        seg <- seg %>%
            arrange(ID, chrom, start, end)
    }
    seg <- seg %>% arrange(ID, chrom, start, end)
    seg <- check_overlap(seg)
    while ("overlap" %in% seg$overlap_status) {
        seg <- check_overlap(solve_overlap(seg))
    }
    seg <- rbind(non_overlap, seg) %>%
        arrange(ID, chrom, start, end) %>%
        select(-overlap_status, -region_size) %>%
        filter(!start == end)
    return(seg)
}
