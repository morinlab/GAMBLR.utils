#' @title Apply curated hit rules
#'
#' @description For each sample and gene, whether the gene is hit according to
#' the hit rules derived from the LLMPP curation (GAMBLR.data's reference
#' database, table \code{hit_rules}): which mutations, copy number changes and
#' rearrangements count as a hit for that gene in the sample's entity. Used for
#' pathway figures, where each gene's hits are counted across entities.
#'
#' @details
#' ## Rules
#' Each gene and entity has a rule: space-separated terms, any one of which is a
#' hit.
#' \describe{
#'   \item{\code{MUT}}{any non-silent coding mutation
#'     (\code{GAMBLR.helpers::vc_nonSynonymous}).}
#'   \item{\code{MUT=TRUNC}}{a truncating mutation (nonsense, frameshift or
#'     splice site).}
#'   \item{\code{MUT=HOTSPOT}}{a mutation matching a curated hotspot, region or
#'     truncation group (\code{\link{get_driver_coordinates}}, as
#'     \code{\link{annotate_curated_drivers}} uses them), plus, with
#'     \code{hotspots = "all"}, a missense or in-frame mutation at a residue of
#'     \code{called_hotspots}. Also a mutation in a curated non-coding
#'     driver region (a region whose classes are all non-coding, e.g. the
#'     NFKBIZ 3' UTR), with the region's classes (see Non-coding regions).}
#'   \item{\code{GAIN}, \code{AMP}, \code{LOSS}, \code{HOMDEL}}{copy number over
#'     the gene: any gain, a level 2 gain, any loss, a level 2 loss, called by
#'     \code{\link{segmented_data_to_cnv_status}}, each tumour on its own scale
#'     (\code{value_scale = "auto"}: absolute copy number on CN, a change of
#'     0.5 copies from the sample's dominant level, HOMDEL at CN 0.5 or less,
#'     AMP 1.5 copies above it; relative copy number on the log ratio, 0.1 and
#'     0.9 from its median; see \code{\link{cnv_calling_settings}}), with gene features limited to
#'     changes of 30 Mb or less (\code{max_event_length}, as LymphGen's gene
#'     features). A change's length is measured along the run of neighbouring
#'     segments at its level (\code{event_extent = "run"}), so only focal-like
#'     events count, not arm-level changes split into shorter segments.
#'     \code{cnv_args} can change the calling, e.g.
#'     \code{list(gene_rule = "lymphgen")} to judge each segment on its own
#'     length as LymphGen's training data do. Only for genes curated as copy
#'     number drivers of the entity, at that level.}
#'   \item{\code{SV=<partners>}}{a rearrangement of the gene with one of the
#'     listed partners (\code{IGH}, \code{IGK}, \code{IGL}; \code{non-IG} for any
#'     other annotated partner). Only for curated driver rearrangements of the
#'     entity.}
#' }
#' With \code{hits = "all"} every non-silent coding mutation counts, plus
#' mutations in curated non-coding driver regions.
#' With \code{hits = "conservative"} mutations count only as the gene's role
#' implies: truncating mutations and hotspots for loss-of-function genes,
#' hotspots for gain-of-function (and neomorphic) genes, and none for genes of
#' unknown role. Roles come from the curated mutation effect, else the direction
#' of a curated copy number driver, else a driver rearrangement with an IG
#' partner, each from the entity itself or else from the gene's other entities
#' when they agree. \code{inferred_roles = TRUE} also uses the role implied by
#' the gene's mutation pattern in GAMBL's dNdScv results where there is no
#' other evidence.
#'
#' ## Non-coding regions
#' Curated non-coding driver regions (\code{\link{get_driver_coordinates}}
#' entries of class "region" whose classes are all non-coding; currently the
#' NFKBIZ 3' UTR and HNRNPH1 exon 4 with its flanking intron, whose splice region, silent
#' and intronic mutations count) count for \code{MUT} and \code{MUT=HOTSPOT}. Their mutations
#' are taken from \code{noncoding_maf}, else from the non-coding rows of
#' \code{maf_data} (a coding-only MAF has none), for genomes and exomes alike
#' (exome capture covers the NFKBIZ 3' UTR hotspot region). Other non-coding classes listed for coding entries
#' (e.g. Splice_Region in truncation groups) don't count.
#' #' ## Entities
#' A sample's entity is its \code{entity_column} value (by default the
#' pathology). In an entity with a curated gene list, only the genes on it (up
#' to \code{max_tier}), or curated as its copy number or rearrangement drivers,
#' are counted; the others are never hit there. Samples of any other entity
#' (e.g. HGBL-NOS) use each gene's default rule: mutations only, for genes up to
#' \code{max_tier} in some entity.
#'
#' ## Uncounted genes
#' With \code{uncounted = TRUE}, genes that aren't counted in a sample's entity
#' are scored too, for display: each sample and requested gene without a rule
#' in the entity gets a row with \code{counted} FALSE, using the gene's default
#' rule (mutations only; from the \code{max_tier} rules, else the gene's tier 2
#' rules, else any non-silent mutation in \code{hits = "all"} and nothing in
#' \code{hits = "conservative"}). Genes with no rule at all are included.
#' Genes curated only for a copy number or rearrangement event (no mutation
#' term in any rule, e.g. REL gain) are scored with that event instead (their
#' first rule, \code{max_tier} first), so their cells show the event's
#' frequency rather than mutations the data may not hold.
#' \code{\link{summarize_hit_rules}} leaves these rows out of its tests and
#' of the any-gene totals.
#'
#' ## Ignoring the gene lists
#' With \code{lists = "ignore"}, every requested gene counts in every entity:
#' the gene lists only decide which genes have rules. Genes on an entity's
#' list keep the entity's rule; the others use the gene's default rule, as
#' with \code{uncounted = TRUE}, and are counted. Default rules have mutation
#' terms only, so a gene with copy number or rearrangement terms in some
#' entity is counted differently across entities (a message names these).
#'
#' ## Data not assessed
#' A rule's copy number terms can only be hit in samples with segments in
#' \code{seg_data} (or \code{cn_available} TRUE in the metadata, if it has that
#' column), and its rearrangement terms only in samples with calls in
#' \code{sv_data}, a result in an \code{sv_from_metadata} field or
#' \code{sv_available} TRUE. The \code{complete} column of the result says
#' whether every data type the rule uses was assessed, so callers can choose
#' their denominators. Mutation terms assume every sample was sequenced (pass
#' the MAF of all of them).
#'
#' Break-apart FISH results (\code{sv_from_metadata}) don't name the partner, so
#' a positive result counts for any of the gene's \code{SV} terms.
#'
#' @param maf_data MAF data frame of coding mutations for the samples (e.g.
#'   from \code{get_all_coding_ssm} or \code{get_ssm_by_genes}).
#' @param these_samples_metadata Metadata of the samples to report: one row per
#'   sample, with \code{sample_id} and \code{entity_column}. Mutations of other
#'   samples are dropped.
#' @param genes Genes to report. Default NULL: every gene with a rule.
#' @param noncoding_maf Optional MAF with non-coding mutations (e.g. from
#'   \code{get_ssm_by_regions}) for curated non-coding driver regions. Default:
#'   the non-coding rows of \code{maf_data}.
#' @param seg_data Optional segmented copy number data (as for
#'   \code{\link{segmented_data_to_cnv_status}}; grch37 only). Without it,
#'   copy number terms are never hit and rules using them aren't
#'   \code{complete}.
#' @param sv_data Optional SV calls in bedpe format, annotated by
#'   \code{\link{annotate_sv}} or raw (annotated here).
#' @param hits "all" (default) or "conservative".
#' @param hotspots "curated" (default) or "all" (also \code{called_hotspots}).
#' @param called_hotspots With \code{hotspots = "all"}, a table of called
#'   hotspot residues, one row per residue, with \code{gene} and the residue's
#'   coordinates in the MAF's build (\code{grch37_chrom}, \code{grch37_start},
#'   \code{grch37_end} or the \code{hg38_} equivalents; the format of LLMPP's
#'   \code{hotspots/hotspot_residues.tsv}).
#' @param max_tier Highest tier of the curated gene lists counted: 2 (default)
#'   or 1.
#' @param inferred_roles With \code{hits = "conservative"}, also use roles
#'   inferred from dNdScv mutation patterns. Default FALSE.
#' @param hit_rules Optional hit rules table; default the \code{hit_rules}
#'   table of GAMBLR.data's reference database.
#' @param entity_column Metadata column giving each sample's entity. Default
#'   "pathology".
#' @param sv_from_metadata Named vector mapping genes to metadata fields with
#'   break-apart results, as for \code{\link{assemble_genetic_features}}.
#'   NULL to ignore them.
#' @param sv_positive_values Values of those fields that mean a rearrangement.
#'   Default "POS".
#' @param cnv_args Optional named list of further arguments for
#'   \code{\link{segmented_data_to_cnv_status}} (e.g.
#'   \code{list(value_scale = "CN")}); they override the defaults here
#'   (\code{value_scale = "auto"}, \code{gene_rule = "fraction"},
#'   \code{event_extent = "run"}).
#' @param genome_build Genome build of the MAF, segments and SVs. Default: the
#'   MAF's \code{genome_build} attribute, else "grch37".
#' @param uncounted Also score genes that aren't counted in a sample's entity
#'   (see Uncounted genes). Default FALSE.
#' @param lists "entity" (default): a gene counts only in the entities whose
#'   curated list (or driver tables) includes it. "ignore": every requested gene
#'   counts in every entity (see Ignoring the gene lists).
#'
#' @return A list:
#' \describe{
#'   \item{\code{status}}{one row per sample and gene with a rule in the
#'     sample's entity: \code{sample_id}, \code{entity}, \code{gene},
#'     \code{rule} (empty when nothing qualifies: conservative counting of a
#'     gene of unknown role), \code{role}, \code{hit} (TRUE/FALSE), \code{hit_by} (the
#'     terms hit, ";"-separated), \code{complete} (every data type the rule
#'     uses was assessed) and \code{counted} (FALSE for the rows added by
#'     \code{uncounted = TRUE}).}
#'   \item{\code{matrix}}{samples by genes, 1 for a hit and 0 otherwise (NA for
#'     genes not counted in the sample's entity, also with
#'     \code{uncounted = TRUE}).}
#'   \item{\code{rules}}{the rule used for each gene and entity, with
#'     \code{counted}.}
#' }
#'
#' @import dplyr
#' @export
#'
#' @examples
#' \dontrun{
#' meta = GAMBLR.open::get_gambl_metadata() %>%
#'   dplyr::filter(pathology %in% c("DLBCL", "FL", "BL"))
#' maf = GAMBLR.open::get_all_coding_ssm(meta)
#' hits = apply_hit_rules(maf, meta, genes = c("CREBBP", "EP300", "KMT2D", "EZH2"),
#'                        hits = "conservative")
#' hits$status %>% dplyr::count(entity, gene, wt = hit)
#' }
apply_hit_rules = function(maf_data,
                           these_samples_metadata,
                           genes = NULL,
                           noncoding_maf = NULL,
                           seg_data = NULL,
                           sv_data = NULL,
                           hits = "all",
                           hotspots = "curated",
                           called_hotspots = NULL,
                           max_tier = 2,
                           inferred_roles = FALSE,
                           hit_rules = NULL,
                           entity_column = "pathology",
                           sv_from_metadata = c(BCL2 = "bcl2_ba", BCL6 = "bcl6_ba", MYC = "myc_ba"),
                           sv_positive_values = "POS",
                           cnv_args = list(),
                           genome_build = NULL,
                           uncounted = FALSE,
                           lists = "entity"){
  hits = match.arg(hits, c("all", "conservative"))
  lists = match.arg(lists, c("entity", "ignore"))
  if(lists == "ignore") uncounted = TRUE
  hotspots = match.arg(hotspots, c("curated", "all"))
  if(!max_tier %in% 1:2) stop("max_tier must be 1 or 2")
  if(hotspots == "all" && is.null(called_hotspots)){
    stop("hotspots = \"all\" needs called_hotspots (e.g. LLMPP's hotspots/hotspot_residues.tsv)")
  }
  meta = as.data.frame(these_samples_metadata)
  if(!all(c("sample_id", entity_column) %in% colnames(meta))){
    stop("these_samples_metadata needs sample_id and ", entity_column, " columns")
  }
  if(anyDuplicated(meta$sample_id)) stop("these_samples_metadata has duplicate sample_id values")
  if(is.null(genome_build)){
    genome_build = get_genome_build(maf_data)
    if(is.null(genome_build)) genome_build = "grch37"
  }

  # ---- rules for each sample's entity ----
  if(is.null(hit_rules)){
    con = GAMBLR.data::gambl_reference_db()
    if(!"hit_rules" %in% DBI::dbListTables(con)){
      stop("GAMBLR.data's reference database has no hit_rules table; update GAMBLR.data")
    }
    hit_rules = DBI::dbGetQuery(con, "SELECT * FROM hit_rules")
  }
  all_rules = as.data.frame(hit_rules)
  rule_col = if(hits == "all") "rule_all" else if(inferred_roles) "rule_conservative_inferred" else "rule_conservative"
  all_rules$rule = all_rules[[rule_col]]
  all_rules$rule[is.na(all_rules$rule)] = ""
  if(hits == "conservative" && inferred_roles){
    use_inferred = all_rules$role == "unknown" & !is.na(all_rules$role_inferred)
    all_rules$role[use_inferred] = paste0(all_rules$role_inferred[use_inferred], " (inferred)")
  }
  rules = all_rules[all_rules$max_tier == max_tier, , drop = FALSE]
  # entities with a curated gene list, from every rule (not just the requested genes' rules: an entity whose list
  # has none of the requested genes still has a list, and doesn't fall back to the default rules)
  listed = unique(rules$entity[!is.na(rules$tier)])
  with_rows = unique(rules$entity[rules$entity != "*"])
  if(!is.null(genes)){
    unknown = setdiff(genes, rules$gene)
    if(length(unknown)){
      message("No hit rule (not curated up to tier ", max_tier, ", nor a curated CN or SV driver): ",
              paste(unknown, collapse = ", "), if(uncounted) " (scored as uncounted)")
    }
    rules = rules[rules$gene %in% genes, , drop = FALSE]
  }
  # entities with a curated gene list (rows with a tier); others use the default ("*") rows
  meta$.entity = as.character(meta[[entity_column]])
  meta$.rule_entity = ifelse(meta$.entity %in% listed | meta$.entity %in% with_rows, meta$.entity, "*")
  # a listed entity uses only its own rows (a gene not on its list isn't counted there)
  status = merge(meta[, c("sample_id", ".entity", ".rule_entity")],
                 rules[, c("gene", "entity", "rule", "role")],
                 by.x = ".rule_entity", by.y = "entity")
  # an unlisted entity with its own CN/SV rows (e.g. tFL) also takes the default rows for its other genes
  extra = meta[!meta$.entity %in% listed & meta$.rule_entity != "*", c("sample_id", ".entity", ".rule_entity")]
  if(nrow(extra)){
    def = merge(transform(extra, .rule_entity = "*"), rules[rules$entity == "*", c("gene", "entity", "rule", "role")],
                by.x = ".rule_entity", by.y = "entity")
    def = def[!paste(def$sample_id, def$gene) %in% paste(status$sample_id, status$gene), , drop = FALSE]
    status = rbind(status, def)
  }
  status$counted = rep(TRUE, nrow(status))
  if(uncounted){
    want = if(is.null(genes)) unique(rules$gene) else unique(genes)
    # each gene's default (entity "*") rule, mutation terms only: from max_tier, else tier 2, else a fallback
    defaults = all_rules[all_rules$entity == "*" & all_rules$gene %in% want, , drop = FALSE]
    defaults = defaults[order(defaults$gene, defaults$max_tier != max_tier), , drop = FALSE]
    defaults = defaults[!duplicated(defaults$gene), c("gene", "rule", "role"), drop = FALSE]
    missing_genes = setdiff(want, defaults$gene)
    # genes curated only for copy number or rearrangements (no mutation term in any of their rules, e.g. REL gain):
    # their default is that event (their first rule, max_tier first), not mutations the data may not even hold
    has_mut = tapply(vapply(strsplit(all_rules$rule, " ", fixed = TRUE), function(t) any(startsWith(t, "MUT")), TRUE),
                     all_rules$gene, any)
    event_only = intersect(missing_genes, names(has_mut)[!has_mut])
    event_defaults = all_rules[all_rules$gene %in% event_only & nzchar(all_rules$rule), , drop = FALSE]
    event_defaults = event_defaults[order(event_defaults$gene, event_defaults$max_tier != max_tier), , drop = FALSE]
    event_defaults = event_defaults[!duplicated(event_defaults$gene), c("gene", "rule", "role"), drop = FALSE]
    missing_genes = setdiff(missing_genes, event_defaults$gene)
    if(length(missing_genes)){
      defaults = rbind(defaults, data.frame(gene = missing_genes, rule = if(hits == "all") "MUT" else "",
                                            role = "unknown", stringsAsFactors = FALSE))
    }
    defaults$rule = vapply(strsplit(defaults$rule, " ", fixed = TRUE),
                           function(t) paste(t[startsWith(t, "MUT")], collapse = " "), "")
    defaults = rbind(defaults, event_defaults)
    grid = merge(meta[, c("sample_id", ".entity", ".rule_entity")], defaults, by = NULL)
    grid = grid[!paste(grid$sample_id, grid$gene) %in% paste(status$sample_id, status$gene), , drop = FALSE]
    if(nrow(grid)){
      grid$counted = FALSE
      status = rbind(status, grid[, colnames(status)])
    }
    if(lists == "ignore"){
      cn_sv = unique(rules$gene[grepl("GAIN|AMP|LOSS|HOMDEL|SV=", rules$rule)])
      mixed = intersect(cn_sv, unique(status$gene[!status$counted]))
      if(length(mixed)){
        message("Counted with mutations only in entities without their copy number or rearrangement rule: ",
                paste(mixed, collapse = ", "))
      }
      status$counted = TRUE
    }
  }
  # rows with an empty rule are kept: the gene is counted in the entity but nothing qualifies (conservative counting
  # of a gene whose role is unknown), which is reported as never hit rather than left out
  terms = strsplit(status$rule, " ", fixed = TRUE)
  all_terms = unique(unlist(terms))
  need_genes = unique(status$gene)
  # other names of each gene (e.g. WHSC1 for NSD2, old histone names), as the data may use either
  alias_map = unlist(lapply(need_genes, function(g){ a = expand_gene_aliases(g); stats::setNames(rep(g, length(a)), a) }))
  to_rule_gene = function(x) unname(alias_map[as.character(x)])

  # ---- mutation evidence ----
  maf = as.data.frame(strip_genomic_classes(maf_data))
  maf = maf[maf$Tumor_Sample_Barcode %in% meta$sample_id & maf$Hugo_Symbol %in% names(alias_map) &
              maf$Variant_Classification %in% GAMBLR.helpers::vc_nonSynonymous, , drop = FALSE]
  maf$Hugo_Symbol = to_rule_gene(maf$Hugo_Symbol)
  key = function(s, g) paste(s, g, sep = "\r")
  mut_any = unique(key(maf$Tumor_Sample_Barcode, maf$Hugo_Symbol))
  trunc = maf$Variant_Classification %in% c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site")
  mut_trunc = unique(key(maf$Tumor_Sample_Barcode[trunc], maf$Hugo_Symbol[trunc]))
  mut_hot = character(0)
  if("MUT=HOTSPOT" %in% all_terms && nrow(maf)){
    coords = get_driver_coordinates(genome_build)
    if(hotspots == "all") coords = dplyr::bind_rows(coords, called_hotspot_coordinates(called_hotspots, genome_build))
    coords = coords[coords$Hugo_Symbol %in% names(alias_map), , drop = FALSE]
    coords$Hugo_Symbol = to_rule_gene(coords$Hugo_Symbol)
    if(nrow(coords)){
      ann = suppressMessages(suppressWarnings(
        annotate_curated_drivers(maf, genome_build = genome_build, custom_coordinates = coords)))
      ann = as.data.frame(ann)
      hot = ann$driver %in% c(TRUE, "TRUE")
      mut_hot = unique(key(ann$Tumor_Sample_Barcode[hot], ann$Hugo_Symbol[hot]))
    }
  }

  # curated non-coding driver regions (e.g. the NFKBIZ 3' UTR, HNRNPH1 exon 4): regions whose classes are all non-coding. Mutations
  # from noncoding_maf, else maf_data's non-coding rows; they count for MUT and MUT=HOTSPOT
  if(any(c("MUT", "MUT=HOTSPOT") %in% all_terms)){
    regions = get_driver_coordinates(genome_build)
    regions = regions[regions$class == "region" & regions$Hugo_Symbol %in% names(alias_map), , drop = FALSE]
    nc_cls = strsplit(as.character(regions$classes), "|", fixed = TRUE)
    regions = regions[vapply(nc_cls, function(x) length(x) && !any(x %in% GAMBLR.helpers::vc_nonSynonymous), logical(1)), , drop = FALSE]
    if(nrow(regions)){
      regions$Hugo_Symbol = to_rule_gene(regions$Hugo_Symbol)
      nc = as.data.frame(strip_genomic_classes(if(is.null(noncoding_maf)) maf_data else noncoding_maf))
      nc = nc[nc$Tumor_Sample_Barcode %in% meta$sample_id &
                !nc$Variant_Classification %in% GAMBLR.helpers::vc_nonSynonymous, , drop = FALSE]
      chr = function(x) sub("^chr", "", as.character(x))
      for(i in seq_len(nrow(regions))){
        cls = strsplit(as.character(regions$classes[i]), "|", fixed = TRUE)[[1]]
        inr = chr(nc$Chromosome) == chr(regions$chrom[i]) & nc$Start_Position >= regions$start[i] &
          nc$Start_Position <= regions$end[i] & nc$Variant_Classification %in% cls
        ks = unique(key(nc$Tumor_Sample_Barcode[inr], rep(regions$Hugo_Symbol[i], sum(inr))))
        mut_any = union(mut_any, ks)
        mut_hot = union(mut_hot, ks)
      }
    }
  }

  # ---- copy number evidence ----
  cn_terms = intersect(all_terms, c("GAIN", "AMP", "LOSS", "HOMDEL"))
  cn_hit = list(GAIN = character(0), AMP = character(0), LOSS = character(0), HOMDEL = character(0))
  cn_assessed = character(0)
  if(length(cn_terms) && !is.null(seg_data)){
    seg_ids = unique(as.character(as.data.frame(seg_data)$ID))
    cn_assessed = meta$sample_id[meta$sample_id %in% seg_ids]
    if("cn_available" %in% colnames(meta)){
      cn_assessed = intersect(cn_assessed, meta$sample_id[meta$cn_available %in% TRUE])
    }
    cn_genes = unique(status$gene[vapply(terms, function(t) any(t %in% cn_terms), logical(1))])
    features = gene_cnv_features(cn_genes, c("gain", "loss"), extent = "focal", genome_build = genome_build)
    if(nrow(features)){
      # each tumour on its own scale (value_scale "auto": absolute copy number on CN from the sample's dominant
      # level, relative on the log ratio from its median; see cnv_calling_settings), as GAMBLR calls copy number
      # elsewhere. Focal-like events only: changes up to 30 Mb, measured along the run of neighbouring segments
      # at the call's level (so a broad change split into short segments doesn't count); cnv_args can override,
      # e.g. gene_rule = "lymphgen" to judge each segment on its own length as LymphGen's training data do
      args = utils::modifyList(list(seg_data = seg_data, cnv_features = features,
                                    these_samples_metadata = meta[meta$sample_id %in% cn_assessed, , drop = FALSE],
                                    genome_build = genome_build, output_format = "long", value_scale = "auto",
                                    gene_rule = "fraction", event_extent = "run"),
                               cnv_args)
      cn = do.call(segmented_data_to_cnv_status, args)
      cn = as.data.frame(cn)
      sample_col = intersect(c("sample_id", "ID"), colnames(cn))[1]
      lvl = cn$level
      gene = sub("_(gain|loss)$", "", cn$name)
      gain = grepl("_gain$", cn$name)
      ks = key(cn[[sample_col]], gene)
      cn_hit$GAIN = unique(ks[gain & lvl >= 1])
      cn_hit$AMP = unique(ks[gain & lvl >= 2])
      cn_hit$LOSS = unique(ks[!gain & lvl >= 1])
      cn_hit$HOMDEL = unique(ks[!gain & lvl >= 2])
    }
  }

  # ---- rearrangement evidence ----
  sv_partners = list()      # key -> partners seen
  sv_assessed = character(0)
  if(any(startsWith(all_terms, "SV="))){
    if(!is.null(sv_data)){
      sv = as.data.frame(sv_data)
      if(!all(c("gene", "partner") %in% colnames(sv))) sv = as.data.frame(annotate_sv(sv, genome_build = genome_build))
      sv_assessed = intersect(meta$sample_id, unique(as.character(as.data.frame(sv_data)$tumour_sample_id)))
      sv = sv[sv$tumour_sample_id %in% meta$sample_id & sv$gene %in% names(alias_map) & !is.na(sv$partner), , drop = FALSE]
      sv$gene = to_rule_gene(sv$gene)
      if(nrow(sv)){
        sv_partners = split(as.character(sv$partner), key(sv$tumour_sample_id, sv$gene))
      }
    }
    if(!is.null(sv_from_metadata)){
      for(g in intersect(names(sv_from_metadata), need_genes)){
        field = sv_from_metadata[[g]]
        if(!field %in% colnames(meta)) next
        val = as.character(meta[[field]])
        sv_assessed = union(sv_assessed, meta$sample_id[!is.na(val) & nzchar(val)])
        pos = meta$sample_id[val %in% sv_positive_values]
        for(k in key(pos, g)) sv_partners[[k]] = c(sv_partners[[k]], "FISH")
      }
    }
    if("sv_available" %in% colnames(meta)){
      sv_assessed = union(sv_assessed, meta$sample_id[meta$sv_available %in% TRUE])
    }
  }
  ig = c("IGH", "IGK", "IGL")

  # ---- apply ----
  sk = key(status$sample_id, status$gene)
  hit_by = vapply(seq_len(nrow(status)), function(i){
    k = sk[i]
    got = vapply(terms[[i]], function(t){
      if(t == "MUT") return(k %in% mut_any)
      if(t == "MUT=TRUNC") return(k %in% mut_trunc)
      if(t == "MUT=HOTSPOT") return(k %in% mut_hot)
      if(t %in% names(cn_hit)) return(k %in% cn_hit[[t]])
      if(startsWith(t, "SV=")){
        seen = sv_partners[[k]]
        if(is.null(seen)) return(FALSE)
        want = strsplit(sub("^SV=", "", t), ",", fixed = TRUE)[[1]]
        return(any(seen == "FISH") || any(seen %in% want) || ("non-IG" %in% want && any(!seen %in% c(ig, "FISH"))))
      }
      stop("unknown hit rule term: ", t)
    }, logical(1))
    paste(terms[[i]][got], collapse = ";")
  }, character(1))
  uses_cn = vapply(terms, function(t) any(t %in% names(cn_hit)), logical(1))
  uses_sv = vapply(terms, function(t) any(startsWith(t, "SV=")), logical(1))
  complete = (!uses_cn | status$sample_id %in% cn_assessed) & (!uses_sv | status$sample_id %in% sv_assessed)

  out = data.frame(sample_id = status$sample_id, entity = status$.entity, gene = status$gene,
                   rule = status$rule, role = status$role, hit = nzchar(hit_by), hit_by = hit_by,
                   complete = complete, counted = status$counted, stringsAsFactors = FALSE)
  out = out[order(match(out$sample_id, meta$sample_id), out$gene), , drop = FALSE]
  rownames(out) = NULL

  gene_order = if(is.null(genes)) sort(unique(out$gene)) else intersect(genes, unique(out$gene))
  mat = matrix(NA_integer_, nrow = nrow(meta), ncol = length(gene_order),
               dimnames = list(meta$sample_id, gene_order))
  cnt = out[out$counted, , drop = FALSE]
  mat[cbind(match(cnt$sample_id, meta$sample_id), match(cnt$gene, gene_order))] = as.integer(cnt$hit)

  used = unique(status[, c(".rule_entity", "gene", "rule", "role", "counted")])
  colnames(used)[1] = "entity"
  rownames(used) = NULL
  list(status = out, matrix = mat, rules = used[order(used$gene, used$entity), , drop = FALSE])
}


#' @title Coordinates of called hotspot residues
#'
#' @description Converts a table of called hotspot residues (LLMPP's
#' \code{hotspots/hotspot_residues.tsv}: OncodriveCLUSTL and HotMAPS calls,
#' one row per residue) into the coordinate table that
#' \code{\link{annotate_curated_drivers}} takes as \code{custom_coordinates},
#' counting missense and in-frame mutations at each residue.
#'
#' @param called_hotspots Data frame with \code{gene}, \code{residue} and the
#'   residue's coordinates in \code{genome_build}: \code{grch37_chrom},
#'   \code{grch37_start}, \code{grch37_end} (or \code{hg38_chrom}, ...).
#' @param genome_build "grch37" or "hg38".
#'
#' @return A data frame with \code{Hugo_Symbol}, \code{chrom}, \code{start},
#'   \code{end}, \code{alias}, \code{class} ("hotspot") and \code{classes}.
#' @export
called_hotspot_coordinates = function(called_hotspots, genome_build = "grch37"){
  prefix = if(genome_build %in% c("grch37", "hg19", "GRCh37", "hs37d5")) "grch37" else
    if(genome_build %in% c("hg38", "grch38", "GRCh38")) "hg38" else stop("unsupported genome_build: ", genome_build)
  h = as.data.frame(called_hotspots)
  cols = paste0(prefix, c("_chrom", "_start", "_end"))
  if(!all(c("gene", "residue", cols) %in% colnames(h))){
    stop("called_hotspots needs gene, residue, ", paste(cols, collapse = ", "))
  }
  h = h[!is.na(h[[cols[2]]]), , drop = FALSE]
  out = data.frame(Hugo_Symbol = h$gene, chrom = sub("^chr", "", as.character(h[[cols[1]]])),
                   start = as.numeric(h[[cols[2]]]), end = as.numeric(h[[cols[3]]]),
                   alias = paste0(h$gene, "_", h$residue, "_called"), class = "hotspot",
                   classes = "Missense_Mutation|In_Frame_Del|In_Frame_Ins", stringsAsFactors = FALSE)
  out$start2 = pmin(out$start, out$end); out$end = pmax(out$start, out$end); out$start = out$start2; out$start2 = NULL
  unique(out)
}


