# whole autosomes at CN 2, with whole-arm losses of 17p and 6q (grch37)
arm_loss_genome = function(id){
  arms = as.data.frame(GAMBLR.data::chromosome_arms_grch37)
  arms$chromosome = gsub("^chr", "", arms$chromosome)
  arms = arms[arms$chromosome %in% as.character(1:22), ]
  cn = ifelse((arms$chromosome == "17" & arms$arm == "p") | (arms$chromosome == "6" & arms$arm == "q"), 1, 2)
  data.frame(ID = id, chrom = arms$chromosome, start = arms$start, end = arms$end, CN = cn, log.ratio = log2(cn / 2))
}
segs = arm_loss_genome("s1")
tab = as.data.frame(cnv_features_grch37)
call = function(f, ...) suppressMessages(segmented_data_to_cnv_status(segs, cnv_features = f, genome_build = "grch37",
                                                                      value_scale = "CN", centering = "none", ...))

test_that("background_arm overrides are a single set's recipe, ignored in pooled tables", {
  arm17p = tab[tab$name == "17p_loss" & tab$feature_set %in% "DLBClass", ]
  tp53 = tab[tab$name == "TP53_loss" & is.na(tab$feature_set), ]          # curated, background_arm "none"
  expect_equal(tp53$background_arm, "none")
  # the curated gene alone: lost with the arm
  expect_equal(call(tp53)["s1", "TP53_loss"], 1)
  # pooled with the DLBClass arm: measured beyond the arm, so not nested in 17p_loss
  pooled = rbind(arm17p, tp53)
  expect_message(segmented_data_to_cnv_status(segs, cnv_features = pooled, genome_build = "grch37", value_scale = "CN",
                                              centering = "none"), "Pooled feature table")
  m = call(pooled)
  expect_equal(m["s1", "17p_loss"], 1)
  expect_equal(m["s1", "TP53_loss"], 0)
  # a single classifier set keeps its overrides: LymphGen's genes are genome-relative even with their arm present
  lg = tab[tab$feature_set %in% "LymphGen" & tab$name %in% c("6q_loss", "TNFAIP3_loss"), ]
  expect_true(all(c("6q_loss", "TNFAIP3_loss") %in% lg$name))
  expect_equal(call(lg)["s1", "TNFAIP3_loss"], 1)
  # the core set is pooled (DLBClass + curated)
  expect_true(GAMBLR.utils:::.is_pooled_feature_table(get_cnv_features("grch37")))
  expect_false(GAMBLR.utils:::.is_pooled_feature_table(get_cnv_features("grch37", feature_set = "DLBClass")))
})

test_that("unadjusted = TRUE adds genome-relative companions of arm-relative features", {
  arm17p = tab[tab$name == "17p_loss" & tab$feature_set %in% "DLBClass", ]
  tp53 = tab[tab$name == "TP53_loss" & is.na(tab$feature_set), ]
  pooled = rbind(arm17p, tp53)
  m = call(pooled, unadjusted = TRUE)
  expect_equal(colnames(m), c("17p_loss", "TP53_loss", "TP53_loss_unadjusted"))
  expect_equal(unlist(m["s1", ]), c(`17p_loss` = 1, TP53_loss = 0, TP53_loss_unadjusted = 1))
  long = call(pooled, unadjusted = TRUE, output_format = "long")
  expect_equal(long$name, c("17p_loss", "TP53_loss", "TP53_loss_unadjusted"))
  # nothing arm-relative: unchanged, with a message
  expect_message(x <- segmented_data_to_cnv_status(segs, cnv_features = tp53, genome_build = "grch37", value_scale = "CN",
                                                   centering = "none", unadjusted = TRUE), "no feature is measured relative")
  expect_equal(colnames(x), "TP53_loss")
  expect_error(call(pooled, unadjusted = TRUE, output_format = "gsm"), "gsm")
  # with per-scale calling too
  segs$cn_type = "absolute"
  a = suppressMessages(segmented_data_to_cnv_status(segs, cnv_features = pooled, genome_build = "grch37",
                                                    value_scale = "auto", unadjusted = TRUE))
  expect_equal(unlist(a["s1", ]), c(`17p_loss` = 1, TP53_loss = 0, TP53_loss_unadjusted = 1))
})
