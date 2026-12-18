#' @title Label GISTIC peaks with the curated copy number drivers
#'
#' @description Match each significant GISTIC peak from
#' [GAMBLR.data::get_gistic_peaks()] against the curated copy number drivers in
#' [GAMBLR.data::get_cn_drivers()], and return a `bed_data` of labels ready for
#' `GAMBLR.viz::prettyChromoplot(labels_bed = )`. **Every** peak gets a label:
#' a matched peak is named for its curated driver, an unmatched one for its
#' cytoband, so novel peaks are visible rather than silently absent.
#'
#' @details Matching is deliberately strict, because the wide peak of a broad
#' event can be tens of Mb and would otherwise swallow unrelated drivers. A
#' curated row matches a peak when the direction agrees **and** either
#'
#' * the cytobands agree -- the same band, the peak being a sub-band of a
#'   coarser curated band (curated `10q23` matches peak `10q23.31`), or the
#'   peak falling inside a curated range (`10q23-q25` matches `10q23.31` and
#'   `10q24.1`); or
#' * for a row naming a gene, the gene body overlaps the **narrow** peak.
#'
#' Cytoband agreement is not redundant with the overlap test, and dropping it
#' would lose canonical drivers: TNFRSF14 (chr1:2,487,078-2,496,821) sits about
#' 25 kb outside the FL 1p36.32 narrow peak (chr1:2,521,431-2,534,977) yet is
#' the attributed driver of that band. Conversely the overlap test catches a
#' gene whose curated band label differs from the peak's.
#'
#' Requiring the band to agree is what makes this strict rather than generous:
#' an FL 6q14.1 curated row does **not** match the 6q14.3 peak, though the
#' latter's 9.7 Mb wide peak covers it.
#'
#' `match_type` separates three cases that look alike on a plot: `curated` (a
#' driver curated for this entity), `other_entity` (curated for a different
#' entity only -- e.g. the 1q23.3 gain is a tier 1 DLBCL driver attributed to
#' FCGR2B, with no FL row, so an FL 1q23.3 peak is `other_entity`), and `novel`
#' (no curated row anywhere). Only `curated` is starred by default.
#'
#' A peak is labelled with a gene wherever any matching row names one, even
#' when the row curating it for this entity does not. Curation leaves plenty
#' of events as regions with no gene attributed, and another entity often has
#' the gene: DLBCL curates the 9p13.2 gain as a region, while a tFL row names
#' ZCCHC7 at the same band. Labelling that peak `9p13.2` throws away a name
#' the matching step has already found. `match_type` is unaffected -- it says
#' whether THIS entity curates the event, not where the name came from -- and
#' `curated_tier` stays this entity's tier, so a borrowed gene never reports
#' another entity's tier as ours. `gene_entity` is what says the name was
#' borrowed. Set `borrow_gene_names = FALSE` for the old cytoband labels.
#'
#' Borrowing inherits the matching rule, which accepts band agreement alone.
#' A gene curated at one end of a coarse band can therefore end up labelling a
#' peak that does not contain it; `gene_entity` and `curated_region` are there
#' to check against when a borrowed name looks surprising.
#'
#' @param entity Entity whose peaks and curated drivers to use, e.g. "FL".
#' @param projection Genome build. Only "grch37" is available so far.
#' @param max_q Optional q value cutoff on the peaks. GISTIC reports peaks
#'   above the usual thresholds, so a run carries peaks you would not call
#'   significant; 0.1 or 0.25 is typical. Default NULL: every bundled peak.
#' @param known_marker Appended to the name of a peak curated for this entity,
#'   to separate established drivers from candidates on a plot. Default `" *"`;
#'   set to `""` for no marker.
#' @param other_entity_marker Appended to the name of a peak curated only for a
#'   different entity. Default `""` (treated like a novel peak). Set to e.g.
#'   `" +"` to show them as a third class.
#' @param label Which peaks to return labels for: "all" (default), "curated"
#'   (only peaks matching a curated driver for this entity) or "novel" (only
#'   peaks with no curated row for this entity).
#' @param borrow_gene_names Use a gene named by a matching row from another
#'   entity when this entity's own rows name none. Default TRUE. FALSE labels
#'   those peaks by cytoband, as before.
#' @param run_id Optional run(s) to restrict the peaks to.
#'
#' @return A `bed_data` object with chrom, start, end (the **narrow** peak) and
#'   name (the label), plus cytoband, direction, q_value, match_type,
#'   curated_gene, curated_region, curated_tier, gene_entity and
#'   curated_entities. Rows are ordered by q value. `gene_entity` is the entity
#'   whose curated row supplied the gene in `name`; it differs from `entity`
#'   when the name was borrowed, and is NA when the peak is labelled by
#'   cytoband.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' lab <- gistic_peak_labels("FL", max_q = 0.1)
#' GAMBLR.viz::prettyChromoplot(
#'     scores_df = GAMBLR.data::get_gistic_scores("FL"),
#'     labels_bed = lab, cutoff = 1, hide_neutral = TRUE)
#' }
gistic_peak_labels = function(entity,
                              projection = "grch37",
                              max_q = NULL,
                              known_marker = " *",
                              other_entity_marker = "",
                              label = "all",
                              borrow_gene_names = TRUE,
                              run_id = NULL){

    label = match.arg(label, c("all", "curated", "novel"))
    if(missing(entity) || length(entity) != 1){
        stop("give exactly one entity, e.g. entity = \"FL\"")
    }

    peaks = GAMBLR.data::get_gistic_peaks(entity = entity, run_id = run_id,
                                          max_q = max_q, projection = projection)
    if(!nrow(peaks)){
        stop("no bundled GISTIC peaks for entity \"", entity, "\"",
             if(!is.null(max_q)) paste0(" at q <= ", max_q))
    }
    drivers = GAMBLR.data::get_cn_drivers()

    gc_tbl = if(projection == "grch37"){
        GAMBLR.data::grch37_gene_coordinates
    }else{
        GAMBLR.data::hg38_gene_coordinates
    }

    ## A curated row's gene body, or NULL. which(): hugo_symbol is NA for most
    ## of the rows of the coordinate table, so logical indexing returns NA rows.
    gene_span = function(gene){
        if(is.na(gene) || !nzchar(gene)) return(NULL)
        g = gc_tbl[which(gc_tbl$hugo_symbol == gene &
                         !grepl("PATCH|HG|GL", gc_tbl$chromosome)), ]
        if(!nrow(g)) return(NULL)
        list(chrom = gsub("^chr", "", as.character(g$chromosome[1])),
             start = g$start[1], end = g$end[1])
    }

    ## "10q23.31" -> chrom 10, arm q, major 23. NA where it does not parse.
    parse_band = function(x){
        m = regmatches(x, regexec("^([0-9]+|X|Y)([pq])([0-9]+)", x))
        do.call(rbind, lapply(m, function(p){
            if(length(p) != 4){
                return(data.frame(chrom = NA_character_, arm = NA_character_,
                                  major = NA_integer_, stringsAsFactors = FALSE))
            }
            data.frame(chrom = p[2], arm = p[3], major = as.integer(p[4]),
                       stringsAsFactors = FALSE)
        }))
    }

    ## Does a curated region cover a peak's cytoband?
    band_covers = function(region, peak_band){
        if(is.na(region) || !nzchar(region)) return(FALSE)
        if(identical(region, peak_band)) return(TRUE)
        # a coarser curated band: "10q23" covers "10q23.31"
        if(startsWith(peak_band, paste0(region, "."))) return(TRUE)
        parts = strsplit(region, "-")[[1]]
        if(length(parts) < 2) return(FALSE)
        # a range, "10q23-q25": the second end inherits the chromosome, and the
        # arm too when written bare
        pb = parse_band(peak_band)
        lo = parse_band(parts[1])
        hi_txt = parts[2]
        if(!grepl("^[0-9]", hi_txt)) hi_txt = paste0(lo$chrom, hi_txt)
        hi = parse_band(hi_txt)
        if(any(is.na(c(pb$chrom, lo$chrom, hi$chrom)))) return(FALSE)
        pb$chrom == lo$chrom && pb$chrom == hi$chrom &&
            pb$arm == lo$arm && pb$arm == hi$arm &&
            pb$major >= lo$major && pb$major <= hi$major
    }

    ## Curated rows matching one peak, over every entity
    matches_for = function(pk){
        d = drivers[drivers$direction == pk$direction, , drop = FALSE]
        if(!nrow(d)) return(d[0, , drop = FALSE])
        keep = vapply(seq_len(nrow(d)), function(j){
            if(band_covers(d$region[j], pk$cytoband)) return(TRUE)
            sp = gene_span(d$gene[j])
            if(is.null(sp) || sp$chrom != pk$chrom) return(FALSE)
            # the NARROW peak, never the wide one
            sp$end >= pk$peak_start && sp$start <= pk$peak_end
        }, logical(1))
        d[keep, , drop = FALSE]
    }

    ## The best gene-naming row in a set, by tier, or NULL when none names one
    best_named = function(d){
        if(is.null(d) || !nrow(d)) return(NULL)
        named = d[!is.na(d$gene) & nzchar(d$gene), , drop = FALSE]
        if(!nrow(named)) return(NULL)
        named[order(suppressWarnings(as.numeric(named$tier)))[1], , drop = FALSE]
    }

    out = do.call(rbind, lapply(seq_len(nrow(peaks)), function(i){
        pk = peaks[i, ]
        m = matches_for(pk)
        mine = m[m$entity == entity, , drop = FALSE]
        # The gene comes from this entity's own curation where there is one.
        # Failing that it is borrowed from another entity matching the same
        # peak: a region-only row here beside a gene-naming row there is the
        # common case (DLBCL curates 9p13.2 gain with no gene; a tFL row names
        # ZCCHC7), and labelling the peak by its cytoband throws away a name
        # the function has already matched. gene_entity records where the name
        # came from, because the marker does not.
        src = best_named(mine)
        if(is.null(src) && borrow_gene_names){
            src = best_named(m[m$entity != entity, , drop = FALSE])
        }
        if(nrow(mine)){
            # this entity's own best row still sets the region and the tier,
            # so a borrowed gene never reports another entity's tier as ours
            ord = order(is.na(mine$gene) | !nzchar(mine$gene),
                        suppressWarnings(as.numeric(mine$tier)))
            best = mine[ord[1], ]
            nm = if(!is.null(src)) src$gene else best$region
            data.frame(chrom = pk$chrom, start = pk$peak_start, end = pk$peak_end,
                       name = paste0(nm, known_marker),
                       cytoband = pk$cytoband, direction = pk$direction,
                       q_value = pk$q_value, match_type = "curated",
                       curated_gene = if(is.null(src)) NA_character_ else src$gene,
                       curated_region = best$region,
                       curated_tier = best$tier,
                       gene_entity = if(is.null(src)) NA_character_ else src$entity,
                       curated_entities = paste(sort(unique(m$entity)), collapse = ";"),
                       stringsAsFactors = FALSE)
        }else{
            mt = if(nrow(m)) "other_entity" else "novel"
            mk = if(nrow(m)) other_entity_marker else ""
            nm = if(!is.null(src)) src$gene else pk$cytoband
            data.frame(chrom = pk$chrom, start = pk$peak_start, end = pk$peak_end,
                       name = paste0(nm, mk),
                       cytoband = pk$cytoband, direction = pk$direction,
                       q_value = pk$q_value, match_type = mt,
                       curated_gene = if(is.null(src)) NA_character_ else src$gene,
                       curated_region = if(is.null(src)) NA_character_ else src$region,
                       curated_tier = if(is.null(src)) NA_character_ else src$tier,
                       gene_entity = if(is.null(src)) NA_character_ else src$entity,
                       curated_entities = if(nrow(m)) paste(sort(unique(m$entity)), collapse = ";") else NA_character_,
                       stringsAsFactors = FALSE)
        }
    }))

    if(label == "curated") out = out[out$match_type == "curated", , drop = FALSE]
    if(label == "novel")   out = out[out$match_type != "curated", , drop = FALSE]

    out = out[order(out$q_value), , drop = FALSE]
    # Names must be unique: prettyChromoplot keeps only the first occurrence of
    # a name. Two peaks collide either because one curated range covers both
    # (10q23-q25 matches the 10q23.31 and 10q24.1 peaks), where the cytoband
    # separates them, or because one band carries a gain and a loss peak, where
    # the direction does. Try the cytoband first, then the direction, so the
    # suffix always says something.
    disambiguate = function(nm, extra){
        # skip a suffix that just repeats the name: a novel peak is already
        # named for its cytoband, so "6p21.32 (6p21.32)" says nothing and the
        # direction pass should handle it instead
        dup = nm %in% nm[duplicated(nm)] & !mapply(grepl, extra, nm, fixed = TRUE)
        nm[dup] = paste0(nm[dup], " (", extra[dup], ")")
        nm
    }
    out$name = disambiguate(out$name, out$cytoband)
    out$name = disambiguate(out$name, out$direction)
    if(anyDuplicated(out$name)) out$name = make.unique(out$name, sep = " #")
    rownames(out) = NULL

    create_bed_data(out, genome_build = projection)
}
