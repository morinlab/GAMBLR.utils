#!/usr/bin/env Rscript
# DLBClass clusters for the registry (inst/extdata/classifier_features.tsv), and
# the features the final DLBClass model doesn't use.
#
# The DLBClass network doesn't take the 163 GSM features directly: DLBclass-tool's
# src/format_data.py (construct_reduced_winning_version) sums them into 21
# vectors, listed there under "# C1" ... "# C5" headings. A feature's group is
# the cluster(s) whose vectors contain it (one row per cluster, as for LymphGen
# features used by two subtypes). These are the clusters the features are
# grouped under, like Chapuy 2018's cluster-defining alterations; the network
# weighs every vector for all five clusters. The "# MISC" vector (2p16.1 gain)
# repeats a C2 feature and gives no group.
#
# Five copy number features are in no vector ("largest 5 removed manually", the
# removeN5 of the final model, FINALMODEL_..._removeN5): 1q, 5q and 1q23.3
# gains and 4q35.1 and 9q21.13 deletions. They are dropped from the registry.
#
# Sourced by classifier_features_seed.R; run on its own from the GAMBLR.utils
# root, it updates the master TSVs in place:
#   Rscript data-raw/classifier_features_dlbclass_clusters.R
# then rerun data-raw/classifier_features.R.

dlbclass_format_file = "~/git/DLBClass-tool/src/format_data.py"

# classifier_feature -> cluster(s), from the vectors in format_data.py
dlbclass_clusters = function(format_file = dlbclass_format_file){
  src = readLines(format_file)
  start = grep("def construct_reduced_winning_version", src)
  end = grep("reduced_feature_dict", src)
  end = end[end > start][1]
  cluster = NA_character_
  out = list()
  for(line in src[start:end]){
    h = regmatches(line, regexpr("#\\s*(C[1-5]|MISC)\\b", line))
    if(length(h)){ cluster = sub("#\\s*", "", h); next }
    if(is.na(cluster) || cluster == "MISC") next
    feats = regmatches(line, gregexpr('"[^"]+"', line))[[1]]
    if(length(feats)) out[[length(out) + 1]] = data.frame(classifier_feature = gsub('"', "", feats),
                                                          group = cluster)
  }
  unique(do.call(rbind, out))
}

# the registry's DLBClass rows: drop the unused features, one row per cluster
add_dlbclass_clusters = function(classifier_map, clusters = dlbclass_clusters()){
  d = classifier_map$classifier == "DLBClass"
  unused = setdiff(unique(classifier_map$classifier_feature[d]), clusters$classifier_feature)
  missing = setdiff(clusters$classifier_feature, classifier_map$classifier_feature[d])
  if(length(missing)) stop("format_data.py features not in the registry: ", paste(missing, collapse = ", "))
  message("DLBClass features in no vector (dropped): ", paste(unused, collapse = ", "))
  dl = classifier_map[d & !classifier_map$classifier_feature %in% unused, , drop = FALSE]
  dl$group = NULL
  dl$row = seq_len(nrow(dl))
  dl = merge(dl, clusters, by = "classifier_feature", sort = FALSE)
  # GSM order, then cluster, keeping each feature's own row order (nonsilent before silent)
  dl = dl[order(as.integer(dl$feature_order), dl$group, dl$row), names(classifier_map)]
  # other classifiers' rows stay as they were (DLBClass sorts first, as in the seed)
  out = rbind(dl, classifier_map[!d, , drop = FALSE])
  rownames(out) = NULL
  out
}

if(sys.nframe() == 0L){
  suppressMessages(library(readr))
  map_file = "inst/extdata/classifier_features.tsv"
  feat_file = "inst/extdata/genetic_features.grch37.tsv"
  m = read_tsv(map_file, col_types = cols(.default = "c"), na = c("", "NA"))
  m = as.data.frame(m)
  new = add_dlbclass_clusters(m)
  # shared feature definitions no classifier uses any more (the dropped copy number features)
  f = as.data.frame(read_tsv(feat_file, col_types = cols(.default = "c"), na = c("", "NA")))
  orphan = setdiff(f$feature[f$data_type == "cnv"], new$feature)
  orphan = orphan[orphan %in% m$feature]
  message("Feature definitions dropped (no classifier uses them): ", paste(orphan, collapse = ", "))
  write_tsv(f[!f$feature %in% orphan, , drop = FALSE], feat_file, na = "")
  write_tsv(new, map_file, na = "")
  print(table(new$group[new$classifier == "DLBClass"]))
  cat(length(unique(new$classifier_feature[new$classifier == "DLBClass"])), "DLBClass features\n")
}
