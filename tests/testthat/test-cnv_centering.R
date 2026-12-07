arm_seg = function(id, cn_first = 2, cn_rest = 2, lr_offset = 0){
  arms = as.data.frame(GAMBLR.data::chromosome_arms_grch37)
  arms$chromosome = gsub("^chr", "", arms$chromosome)
  arms = arms[arms$chromosome %in% as.character(1:22), ]
  cn = c(rep(cn_first, 10), rep(cn_rest, nrow(arms) - 10))
  data.frame(ID = id, chrom = arms$chromosome, start = arms$start, end = arms$end,
             CN = cn, log.ratio = log2(cn / 2) + lr_offset)
}

test_that("default centring is the GAMBLR mode baseline when CN is present, else the median", {
  # tetraploid: dominant state 4, with gains to 5 on the first 10 arms
  tet = arm_seg("tet", cn_first = 5, cn_rest = 4, lr_offset = -1)   # caller lr already ~0 at CN 4
  expect_equal(unname(cnv_sample_baseline(tet, "CN")), 4)
  # log ratio: the mean log ratio of segments in the baseline CN state
  expect_equal(unname(cnv_sample_baseline(tet, "log_ratio")), 0)
  expect_equal(unname(cnv_sample_baseline(tet, "log_ratio", "mode")), 0)
  # without CN, the median
  no_cn = tet; no_cn$CN = NULL
  expect_equal(unname(cnv_sample_baseline(no_cn, "log_ratio")),
               unname(cnv_sample_baseline(tet, "log_ratio", "median")))
  expect_error(cnv_sample_baseline(no_cn, "log_ratio", "mode"), "needs copy number")
  expect_identical(GAMBLR.utils:::.resolve_centering(NULL, tet, "gsm"), "median")
  expect_identical(GAMBLR.utils:::.resolve_centering("none", tet), "none")
})

test_that("a mode baseline_cn already on the segments is used", {
  s = arm_seg("s1")
  s$baseline_cn = 3; s$baseline_method = "mode"
  expect_equal(unname(cnv_sample_baseline(s, "CN")), 3)
  s$baseline_method = "mean"   # another method's baseline is not
  expect_equal(unname(cnv_sample_baseline(s, "CN")), 2)
})

test_that("calculate_pga centres by default and measures against diploid with centering = 'none'", {
  tet = arm_seg("tet", cn_first = 4, cn_rest = 4)   # whole genome at 4, nothing altered relative to it
  centred = calculate_pga(tet, value_scale = "CN")
  diploid = calculate_pga(tet, value_scale = "CN", centering = "none")
  expect_equal(centred$PGA, 0)
  expect_gt(diploid$PGA, 0.95)
  # controlfreec (altered regions only) is measured against 2 whichever way
  cf = arm_seg("cf", cn_first = 3, cn_rest = 3)[1:6, ]; cf$cn_pipeline = "controlfreec"
  expect_gt(calculate_pga(cf, value_scale = "CN")$PGA, 0)
})
