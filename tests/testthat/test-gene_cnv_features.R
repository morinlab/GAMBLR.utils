test_that("gene_cnv_features builds the two named extents", {
  expect_error(gene_cnv_features("TP53", "loss"), "extent is required")
  expect_error(gene_cnv_features("TP53", "loss", extent = "arm"), "focal")
  f = gene_cnv_features(c("PRDM1", "REL"), c("gain", "loss"), extent = "focal")
  expect_equal(f$name, c("PRDM1_gain", "REL_gain", "PRDM1_loss", "REL_loss"))
  expect_true(all(f$min_fraction == 0.01 & f$max_event_length == 30e6 & f$background_arm == "none" & f$min_coverage == 0.5))
  a = gene_cnv_features("PRDM1", "loss", extent = "any")
  expect_equal(a$min_fraction, 0.1); expect_true(is.na(a$max_event_length)); expect_equal(a$extent, "any")
  expect_message(g <- gene_cnv_features(c("TP53", "NOT_A_GENE_XYZ"), "loss", extent = "any"), "NOT_A_GENE_XYZ")
  expect_equal(g$name, "TP53_loss")
  expect_message(none <- gene_cnv_features("NOT_A_GENE_XYZ", "loss", extent = "any"), "NOT_A_GENE_XYZ")
  expect_equal(nrow(none), 0)
  # usable as segmented_data_to_cnv_status features
  expect_silent(GAMBLR.utils:::.validate_cnv_features(f))
})

test_that("the extents match the bundled definitions they name", {
  tab = as.data.frame(cnv_features_grch37)
  # "any": the curated gene features (e.g. TP53_loss, SPIB_gain)
  curated = tab[is.na(tab$feature_set) & tab$type == "gene", ]
  expect_gt(nrow(curated), 0)
  expect_true(all(curated$min_fraction == 0.1 & curated$min_coverage == 0.5 & is.na(curated$max_event_length) &
                    curated$background_arm == "none"))
  # "focal": the LymphGen_model gene features
  lg = tab[tab$feature_set %in% "LymphGen_model" & tab$type == "gene", ]
  expect_true(all(lg$min_fraction == 0.01 & lg$max_event_length == 30e6))
})
