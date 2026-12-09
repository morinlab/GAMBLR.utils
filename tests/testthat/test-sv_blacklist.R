sv_fixture <- function() data.frame(
  CHROM_A = c("3", "3", "3", "8", "14", "8"), START_A = c(72551560, 189255427, 72551600, 128748200, 106329500, 128748300),
  END_A = c(72551570, 189255437, 72551610, 128748210, 106329510, 128748310),
  CHROM_B = c("3", "3", "3", "14", "18", "14"), START_B = c(189255427, 72551560, 189255500, 106176200, 60793500, 106176250),
  END_B = c(189255437, 72551570, 189255510, 106176210, 60793510, 106176260),
  tumour_sample_id = c("t1", "t2", "t3", "t4", "t5", "t6"),
  pair_status = c("unmatched", "unmatched", "unmatched", "unmatched", "matched", "matched"),
  VAF_tumour = c(0.3, 0.4, 0.2, 0.5, 0.3, 0.4))

test_that("find_recurrent_unmatched_svs flags unmatched-only recurrent pairs in either orientation", {
  r <- find_recurrent_unmatched_svs(sv_fixture())
  expect_equal(nrow(r), 1)
  expect_equal(r$n_patients, 3)          # t2 is the same event written B-A
  expect_equal(r$chrom_a, "3")
  expect_equal(r$start_b, 189255427)
  # patients, not tumours
  meta <- data.frame(sample_id = c("t1", "t2", "t3"), patient_id = c("p1", "p1", "p2"))
  expect_equal(find_recurrent_unmatched_svs(sv_fixture(), meta)$n_patients, 2)
  # an event seen in a matched genome isn't flagged (t4 unmatched, t6 matched: same MYC-IGH pair)
  expect_false(any(r$chrom_a == "8"))
})

test_that("filter_sv_blacklist drops blacklisted calls and keeps the rest and the class", {
  sv <- create_genomic_data(sv_fixture(), "grch37")
  expect_message(out <- filter_sv_blacklist(sv), "dropped 3")
  expect_equal(out$tumour_sample_id, c("t4", "t5", "t6"))
  expect_equal(get_genome_build(out), "grch37")
  expect_s3_class(out, "genomic_data")
  # hg38 coordinates with chr prefixes
  h <- data.frame(CHROM_A = "chr3", START_A = 72502405, END_A = 72502417, CHROM_B = "chr3", START_B = 189537638,
                  END_B = 189537650, tumour_sample_id = "t1")
  expect_equal(nrow(filter_sv_blacklist(h, "hg38", verbose = FALSE)), 0)
  expect_equal(nrow(filter_sv_blacklist(h, "grch37", verbose = FALSE)), 1)
  expect_equal(nrow(filter_sv_blacklist(sv, unmatched_only = TRUE, verbose = FALSE)), 3)
  expect_equal(nrow(get_sv_blacklist("hg38")), 2)
})
