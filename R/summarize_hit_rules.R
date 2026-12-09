#' @title Summarize hit rules by entity
#'
#' @description How often each gene is hit in each entity, from
#' \code{\link{apply_hit_rules}}, with exact binomial confidence intervals and,
#' for each gene, a test of each entity against the other entities pooled.
#' Also the share of samples with a hit in any of the genes (e.g. a pathway).
#'
#' @details Each gene is compared only across the entities where it has a rule
#' (an entity whose curated list doesn't include the gene has no row for it).
#' Tests are Fisher's exact test of the entity against the others pooled, with
#' Benjamini-Hochberg q-values across the entities of each gene; entities with
#' fewer than \code{min_samples} samples are reported but not tested.
#'
#' Rows scored with \code{apply_hit_rules(uncounted = TRUE)} (gene not counted
#' in the entity) get frequencies and intervals, with \code{counted} FALSE, but
#' no test, and don't take part in the other entities' tests or in the
#' any-gene totals.
#'
#' Denominators are every sample of the entity given to
#' \code{apply_hit_rules}, since every sample has mutation data. With
#' \code{complete_only = TRUE}, each gene's denominator is instead the samples
#' where every data type its rule uses (e.g. copy number) was assessed.
#'
#' @param hits The result of \code{\link{apply_hit_rules}}, or its
#'   \code{status} element.
#' @param complete_only Count only samples where the gene's rule was fully
#'   assessed. Default FALSE.
#' @param min_samples Smallest entity tested. Default 10.
#' @param groups Optional named vector giving each sample's group (names are
#'   sample IDs), e.g. the LymphGen class of DLBCL samples. Summaries and
#'   tests are then by group instead of entity (the \code{entity} column of the
#'   result holds the group); samples without a group are left out, with a
#'   message. The hit rules applied are still those of each sample's entity.
#'
#' @return A list:
#' \describe{
#'   \item{\code{genes}}{one row per entity and gene: \code{entity},
#'     \code{gene}, \code{role}, \code{rule}, \code{n_samples}, \code{n_hit},
#'     \code{frequency}, \code{ci_lower}, \code{ci_upper} (exact binomial 95\%),
#'     \code{odds_ratio}, \code{p_value}, \code{q_value} (this entity against
#'     the others pooled; NA when not tested), \code{counted}.}
#'   \item{\code{any}}{one row per entity: \code{n_samples}, \code{n_hit}
#'     (samples with a hit in any of the genes), \code{frequency},
#'     \code{ci_lower}, \code{ci_upper}.}
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' hits = apply_hit_rules(maf, meta, genes = c("CREBBP", "EP300", "KMT2D", "EZH2"))
#' summarize_hit_rules(hits)$genes
#' }
summarize_hit_rules = function(hits, complete_only = FALSE, min_samples = 10, groups = NULL){
  st = if(is.data.frame(hits)) hits else hits$status
  need = c("sample_id", "entity", "gene", "hit", "complete", "role", "rule")
  if(!all(need %in% colnames(st))) stop("hits must be apply_hit_rules() output (status needs ", paste(need, collapse = ", "), ")")
  st = as.data.frame(st)
  if(!is.null(groups)){
    if(is.null(names(groups))) stop("groups must be named by sample ID")
    st$entity = unname(as.character(groups)[match(st$sample_id, names(groups))])
    ungrouped = unique(st$sample_id[is.na(st$entity) | !nzchar(st$entity)])
    if(length(ungrouped)) message(length(ungrouped), " sample(s) without a group left out")
    st = st[!st$sample_id %in% ungrouped, , drop = FALSE]
    if(!nrow(st)) stop("no sample of hits has a group")
  }
  if(!"counted" %in% colnames(st)) st$counted = TRUE
  if(complete_only) st = st[st$complete, , drop = FALSE]
  ci = function(x, n) {
    lo = ifelse(n > 0, stats::qbeta(0.025, x, n - x + 1), NA_real_)
    hi = ifelse(n > 0, stats::qbeta(0.975, x + 1, n - x), NA_real_)
    lo[x == 0] = 0; hi[x == n & n > 0] = 1
    data.frame(lower = lo, upper = hi)
  }
  rows = lapply(split(st, st$gene), function(g){
    by = split(g, g$entity)
    d = data.frame(entity = names(by), gene = g$gene[1],
                   role = vapply(by, function(x) x$role[1], ""), rule = vapply(by, function(x) x$rule[1], ""),
                   n_samples = vapply(by, nrow, 1L), n_hit = vapply(by, function(x) sum(x$hit), 1L),
                   counted = vapply(by, function(x) all(x$counted), TRUE),
                   stringsAsFactors = FALSE)
    d$frequency = d$n_hit / d$n_samples
    tested = d$n_samples >= min_samples & d$counted
    d$odds_ratio = NA_real_; d$p_value = NA_real_
    if(sum(tested) >= 2){
      for(i in which(tested)){
        others = tested & seq_len(nrow(d)) != i
        tab = matrix(c(d$n_hit[i], d$n_samples[i] - d$n_hit[i],
                       sum(d$n_hit[others]), sum(d$n_samples[others] - d$n_hit[others])), 2)
        ft = stats::fisher.test(tab)
        d$odds_ratio[i] = unname(ft$estimate); d$p_value[i] = ft$p.value
      }
    }
    d$q_value = stats::p.adjust(d$p_value, method = "BH")
    d
  })
  genes = do.call(rbind, rows)
  cis = ci(genes$n_hit, genes$n_samples)
  genes$ci_lower = cis$lower; genes$ci_upper = cis$upper
  genes = genes[, c("entity", "gene", "role", "rule", "n_samples", "n_hit", "frequency", "ci_lower", "ci_upper",
                    "odds_ratio", "p_value", "q_value", "counted")]
  rownames(genes) = NULL

  per_sample = tapply(st$hit & st$counted, st$sample_id, any)
  ent = tapply(st$entity, st$sample_id, `[`, 1)
  any_hit = data.frame(entity = sort(unique(ent)), stringsAsFactors = FALSE)
  any_hit$n_samples = vapply(any_hit$entity, function(e) sum(ent == e), 1L)
  any_hit$n_hit = vapply(any_hit$entity, function(e) sum(per_sample[ent == e]), 1L)
  any_hit$frequency = any_hit$n_hit / any_hit$n_samples
  cis = ci(any_hit$n_hit, any_hit$n_samples)
  any_hit$ci_lower = cis$lower; any_hit$ci_upper = cis$upper
  rownames(any_hit) = NULL
  list(genes = genes, any = any_hit)
}
