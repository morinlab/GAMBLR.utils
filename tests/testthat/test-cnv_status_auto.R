# whole autosomes at CN 2, with a focal change over CDKN2A (9p21, grch37)
focal_genome = function(id, cn, lr, cn_type = NULL){
  arms = as.data.frame(GAMBLR.data::chromosome_arms_grch37)
  arms$chromosome = gsub("^chr", "", arms$chromosome)
  arms = arms[arms$chromosome %in% as.character(1:22), ]
  s = data.frame(ID = id, chrom = arms$chromosome, start = arms$start, end = arms$end,
                 CN = 2, log.ratio = 0)
  p9 = which(s$chrom == "9" & s$start < 22e6)
  arm = s[p9, ]
  pieces = rbind(transform(arm, end = 21.9e6), transform(arm, start = 21.9e6, end = 22.1e6, CN = cn, log.ratio = lr),
                 transform(arm, start = 22.1e6))
  s = rbind(s[-p9, ], pieces)
  if(!is.null(cn_type)) s$cn_type = cn_type
  s[order(s$chrom, s$start), ]
}
cdkn2a_feature = data.frame(name = "CDKN2A_loss", type = "gene", region_name = "CDKN2A", chrom = "9",
                            start = 21967750, end = 21995300, direction = "loss", min_fraction = 0.01,
                            min_coverage = 0.5, background_arm = "none")

test_that("value_scale = 'auto' calls each sample on its own scale", {
  # absolute: 0.6 copies down (called on CN), but a log ratio of only -0.05
  # relative: log ratio -0.15 (called at 0.1), but CN rounds to 2
  segs = rbind(focal_genome("abs", cn = 1.4, lr = -0.05, cn_type = "absolute"),
               focal_genome("rel", cn = 2, lr = -0.15, cn_type = "relative"))
  call = function(...) segmented_data_to_cnv_status(segs, cnv_features = cdkn2a_feature, genome_build = "grch37", ...)
  auto = call(value_scale = "auto")
  expect_equal(auto[c("abs", "rel"), "CDKN2A_loss"], c(1, 1))
  expect_equal(call(value_scale = "CN")[c("abs", "rel"), "CDKN2A_loss"], c(1, 0))
  expect_equal(call(value_scale = "log_ratio")[c("abs", "rel"), "CDKN2A_loss"], c(0, 1))
  # the same as calling each group with cnv_calling_settings() itself
  st = cnv_calling_settings(c("x", "y"), cn_type = c("absolute", "relative"))
  one = function(id, s) segmented_data_to_cnv_status(segs[segs$ID == id, ], cnv_features = cdkn2a_feature,
                                                     genome_build = "grch37", value_scale = s$value_scale,
                                                     centering = s$centering, single_thresh = s$single_thresh,
                                                     high_thresh = s$high_thresh)
  expect_equal(auto["abs", , drop = FALSE], one("abs", st[1, ]))
  expect_equal(auto["rel", , drop = FALSE], one("rel", st[2, ]))
  # given thresholds apply to every sample
  expect_equal(call(value_scale = "auto", single_thresh = 0.7)[c("abs", "rel"), "CDKN2A_loss"], c(0, 0))
})

test_that("value_scale = 'auto' keeps sample order and samples without segments", {
  segs = rbind(focal_genome("b_rel", cn = 2, lr = -0.15, cn_type = "relative"),
               focal_genome("a_abs", cn = 1.4, lr = -0.05, cn_type = "absolute"))
  meta = data.frame(sample_id = c("a_abs", "b_rel", "c_none"))
  long = suppressWarnings(segmented_data_to_cnv_status(segs, cnv_features = cdkn2a_feature, genome_build = "grch37",
                                                       these_samples_metadata = meta, value_scale = "auto",
                                                       output_format = "long"))
  expect_equal(long$sample_id, c("a_abs", "b_rel", "c_none"))
  expect_equal(long$level, c(1, 1, 0))
  # without cn_type, the pipeline decides; without either, relative
  segs$cn_type = NULL
  segs$cn_pipeline = ifelse(segs$ID == "a_abs", "battenberg", "gatk_cnv")
  m = segmented_data_to_cnv_status(segs, cnv_features = cdkn2a_feature, genome_build = "grch37", value_scale = "auto")
  expect_equal(m[c("a_abs", "b_rel"), "CDKN2A_loss"], c(1, 1))
  segs$cn_pipeline = NULL
  expect_message(m <- segmented_data_to_cnv_status(segs, cnv_features = cdkn2a_feature, genome_build = "grch37",
                                                   value_scale = "auto"), "no cn_type or pipeline")
  expect_equal(m[c("a_abs", "b_rel"), "CDKN2A_loss"], c(0, 1))
})

test_that("a classifier set's conventions apply only to a table from that one set", {
  # absolute sample: 0.6 copies down (called on CN) but a log ratio of only -0.05
  segs = focal_genome("abs", cn = 1.4, lr = -0.05, cn_type = "absolute")
  dlbclass_only = cdkn2a_feature; dlbclass_only$feature_set = "DLBClass"
  pooled = rbind(dlbclass_only, transform(cdkn2a_feature, name = "CDKN2A_loss_curated", feature_set = NA))
  call = function(f) segmented_data_to_cnv_status(segs, cnv_features = f, genome_build = "grch37", value_scale = "auto")
  expect_equal(call(dlbclass_only)["abs", "CDKN2A_loss"], 0)     # DLBClass: log ratio
  expect_equal(call(pooled)["abs", "CDKN2A_loss"], 1)            # pooled: per-scale defaults (CN)
  expect_equal(call(pooled)["abs", "CDKN2A_loss_curated"], 1)
})
