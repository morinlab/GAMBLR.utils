#' @title Resolve gene symbols, aliases and Entrez IDs
#'
#' @description Translates between gene symbols (current or retired), their
#' aliases and Entrez IDs, using the [GAMBLR.data::gene_aliases] and
#' [GAMBLR.data::gene_symbols] maps bundled with GAMBLR.data. It is a drop-in for
#' the `AnnotationDbi::mapIds()` calls this package used to make against
#' org.Hs.eg.db, without that 456 MB dependency: the maps are snapshots of the
#' same relations taken when the data is built, and reproduce
#' `mapIds(multiVals = "first")` exactly in each direction.
#'
#' @details `from` picks the map, and the distinction matters. `"symbol"` looks
#' only at current HGNC symbols, as `keytype = "SYMBOL"` did; `"alias"` looks at
#' every alias, retired and current symbol, as `keytype = "ALIAS"` did. They are
#' not interchangeable: around 0.4% of current symbols are also an alias of a
#' different gene, so `lookup_gene_ids("RPS12", from = "alias")` returns MRPS12's
#' Entrez ID while `from = "symbol"` returns RPS12's. Resolve a known-current
#' symbol with `"symbol"`, and fall back to `"alias"` only for what that misses,
#' which is the order [get_gene_tss()] uses.
#'
#' Returns a vector the length of `keys`, named by `keys`, NA where a key does
#' not resolve, exactly as `mapIds()` did. Unlike `mapIds()` it does not error
#' when none of the keys are valid.
#'
#' Entrez IDs come back as character, matching `mapIds()` and the `entrez` column
#' of [gene_tss], even though the maps store them as integers. Matching is exact
#' and case-sensitive.
#'
#' @param keys Gene symbols, aliases or Entrez IDs to resolve.
#' @param from What `keys` are: "alias", "symbol" or "entrez".
#' @param to What to return: "entrez" or "symbol".
#'
#' @return A named character vector, one element per key, NA where unresolved.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # retired symbols to current ones
#' lookup_gene_ids(c("WHSC1", "MLLT4", "FAM46C"), from = "alias", to = "symbol")
#' # a current symbol to its Entrez id
#' lookup_gene_ids("RPS12", from = "symbol", to = "entrez")
#' # and back
#' lookup_gene_ids("4609", from = "entrez", to = "symbol")
#' }
lookup_gene_ids = function(keys,
                           from = c("alias", "symbol", "entrez"),
                           to = c("entrez", "symbol")){

    from = match.arg(from)
    to = match.arg(to)
    if(from == "entrez" && to == "entrez"){
        stop("from and to are both \"entrez\"; nothing to resolve")
    }
    if(from == "symbol" && to == "symbol"){
        stop("from and to are both \"symbol\"; nothing to resolve")
    }

    keys = as.character(keys)
    out = stats::setNames(rep(NA_character_, length(keys)), keys)
    if(length(keys) == 0) return(out)

    sym = GAMBLR.data::gene_symbols

    # entrez for each key, from whichever map matches keytype mapIds() used
    entrez = switch(from,
        alias = {
            al = GAMBLR.data::gene_aliases
            # pairs are in source order and not deduplicated, so the first match
            # is what multiVals = "first" returned
            al$entrez_id[match(keys, al$alias_symbol)]
        },
        symbol = sym$entrez_id[match(keys, sym$symbol)],
        entrez = suppressWarnings(as.integer(keys))
    )

    out[] = if(to == "entrez"){
        as.character(entrez)
    }else{
        sym$symbol[match(entrez, sym$entrez_id)]
    }
    out[!is.na(out) & !nzchar(out)] = NA_character_
    out
}
