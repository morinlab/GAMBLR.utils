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
