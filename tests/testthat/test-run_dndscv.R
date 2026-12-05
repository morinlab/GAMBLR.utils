test_that(".dndscv_samples keeps genomes/exomes and one tumour per patient", {
  meta = data.frame(
    sample_id = c("a1", "a2", "b1", "b2", "c1", "d1", "e1"),
    patient_id = c("A", "A", "B", "B", "C", "D", "E"),
    seq_type = c("capture", "genome", "capture", "capture", "mrna", "genome", "capture"),
    time_point = c("A", "A", "B", "A", NA, NA, NA),
    pairing_status = c("matched", "unmatched", "matched", "matched", NA, "matched", "matched"),
    protocol = c("Exome", NA, "Exome", "Exome", NA, NA, "Panel"))
  out = suppressMessages(suppressWarnings(GAMBLR.utils:::.dndscv_samples(meta)))
  expect_setequal(out$sample_id, c("a2", "b2", "d1"))   # genome over capture; earliest time point
  out2 = suppressMessages(suppressWarnings(GAMBLR.utils:::.dndscv_samples(meta, one_per_patient = FALSE)))
  expect_setequal(out2$sample_id, c("a1", "a2", "b1", "b2", "d1"))
})

test_that(".dndscv_input converts maf_data and restricts to the samples", {
  maf = data.frame(Tumor_Sample_Barcode = c("s1", "s1", "s2", "x"),
                   Chromosome = c("chr1", "chr1", "2", "3"),
                   Start_Position = c(100, 100, 200, 300),
                   Reference_Allele = c("A", "A", "-", "G"),
                   Tumor_Seq_Allele2 = c("T", "T", "C", "A"))
  m = suppressMessages(GAMBLR.utils:::.dndscv_input(maf, c("s1", "s2")))
  expect_equal(nrow(m), 2)
  expect_equal(m$chr, c("1", "2"))
  expect_named(m, c("sampleID", "chr", "pos", "ref", "mut"))
})

test_that("the dNdScv blacklist lists whole families and flags retrocopies", {
  bl = get_dndscv_blacklist()
  expect_true(all(c("gene", "family", "reason", "evidence", "action") %in% colnames(bl)))
  expect_true(all(bl$action %in% c("exclude", "flag")))
  expect_false(anyDuplicated(bl$gene) > 0)
  expect_true(all(paste0("PRAMEF", 1:22) %in% bl$gene[bl$action == "exclude"]))
  expect_setequal(bl$gene[bl$action == "flag"], c("EIF5AL1", "FKBP1C"))
})

test_that(".dndscv_readthrough finds read-throughs but not HLA-A-style names", {
  g = c("MEF2BNB-MEF2B", "MEF2BNB", "MEF2B", "HLA-A", "CSNK2B-LY6G5B-1181", "CSNK2B", "LY6G5B")
  expect_equal(GAMBLR.utils:::.dndscv_readthrough(g), c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that(".dndscv_tidy leaves blacklisted genes out of the q values", {
  genes = c("PRAMEF3", "FKBP1C", "MEF2BNB-MEF2B", "MEF2BNB", "MEF2B", "TP53")
  p = c(1e-6, 1e-4, 1e-5, 0.5, 1e-3, 1e-8)
  sel_cv = data.frame(gene_name = genes, n_syn = 0, n_mis = 1, n_non = 0, n_spl = 0, n_ind = 0,
                      wmis_cv = 1, wnon_cv = 1, wspl_cv = 1, wind_cv = 1,
                      pmis_cv = p, ptrunc_cv = p, psubpos_cv = p, pindpos_cv = p, pglobalpos_cv = p)
  annotmuts = data.frame(sampleID = c("m1", "u1", "u2"), chr = "1", pos = c(1, 2, 2), mut = "A",
                         gene = "PRAMEF3", impact = "Missense")
  meta = data.frame(sample_id = c("m1", "u1", "u2"), pairing_status = c("matched", "unmatched", "unmatched"))
  out = GAMBLR.utils:::.dndscv_tidy(list(sel_cv = sel_cv, annotmuts = annotmuts), meta)
  expect_equal(out$blacklisted, c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(out$readthrough, c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_true(all(is.na(out$qglobal_cv[c(1, 3)])))
  ok = c(2, 4, 5, 6)
  expect_equal(out$qglobal_cv[ok], p.adjust(p[ok], "BH"))
  expect_false(is.na(out$flag[2]))
  expect_equal(out$frac_unmatched[1], 2/3)
  expect_equal(out$n_matched[1], 1)
  expect_equal(out$top_site_frac[1], 2/3)
  out2 = GAMBLR.utils:::.dndscv_tidy(list(sel_cv = sel_cv, annotmuts = annotmuts), meta, blacklist = FALSE)
  expect_false(out2$blacklisted[1])
  expect_false(is.na(out2$qglobal_cv[1]))
})

test_that("find_dndscv_blacklist_candidates flags genes missing from matched tumours", {
  sel = data.frame(gene_name = c("ART", "REAL", "FEW", "NS"), qglobal_cv = c(1e-5, 1e-5, 1e-3, 0.5),
                   n_mis = c(20, 20, 2, 20), n_non = 0, n_spl = 0, n_ind = 0,
                   n_matched = c(0, 8, 0, NA), frac_unmatched = c(1, 0.6, 1, NA))
  c1 = find_dndscv_blacklist_candidates(sel, cohort_frac_unmatched = 0.5)
  expect_equal(c1$gene_name, "ART")          # REAL has matched mutations; FEW too few expected; NS not significant
  expect_equal(c1$expected_matched, 10)
  expect_error(find_dndscv_blacklist_candidates(sel), "cohort_frac_unmatched")
})

test_that(".dndscv_spanning_models finds clone-named read-throughs, not named clusters", {
  m = function(name, ...) list(gene_name = name, chr = "chr6", intervals_cds = rbind(...))
  RefCDS = list(m("CSNK2B", c(100, 150), c(200, 250)),
                m("LY6G5B", c(400, 450)),
                m("AL662899.2", c(200, 250), c(400, 450)),          # spans CSNK2B and LY6G5B
                m("PCDHA1", c(1000, 1100)), m("PCDHA2", c(1000, 1100)),
                m("PCDHA3", c(1000, 1100)),                          # cluster sharing exons: named, left alone
                m("AC000001.1", c(1000, 1100)))                      # overlaps genes that overlap each other
  expect_equal(GAMBLR.utils:::.dndscv_spanning_models(RefCDS), "AL662899.2")
})
