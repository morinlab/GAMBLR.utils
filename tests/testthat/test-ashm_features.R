test_that("count_ashm_mutations counts by position, one column per region", {
  regions = data.frame(
    chr_name = c("chr1", "chr1", "chr2"),
    hg19_start = c(100, 1000, 100),
    hg19_end = c(200, 1100, 200),
    gene = c("GENEA", "GENEA", "GENEB"),
    region = c("TSS", "intron-1", "TSS")
  )
  maf = data.frame(
    Chromosome = c("1", "1", "1", "1", "2", "3"),
    Start_Position = c(110, 120, 1050, 5000, 150, 150),
    End_Position = c(110, 120, 1050, 5000, 150, 150),
    Variant_Classification = rep("Intron", 6),
    Tumor_Sample_Barcode = c("s1", "s1", "s1", "s1", "s2", "s2")
  )
  md = data.frame(sample_id = c("s1", "s2", "s3"))

  counts = count_ashm_mutations(maf, regions, md)

  expect_equal(nrow(counts), 3)
  expect_equal(rownames(counts), c("s1", "s2", "s3"))
  expect_equal(colnames(counts), c("GENEA_TSS", "GENEA_intron-1", "GENEB_TSS"))
  # s1: two in GENEA_TSS, one in GENEA_intron-1, one outside every region
  expect_equal(counts["s1", "GENEA_TSS"], 2L)
  expect_equal(counts["s1", "GENEA_intron-1"], 1L)
  expect_equal(counts["s1", "GENEB_TSS"], 0L)
  # s2: one in GENEB_TSS, one on a chromosome with no region
  expect_equal(counts["s2", "GENEB_TSS"], 1L)
  # s3 has no mutations at all but still gets a row of zeroes
  expect_true(all(counts["s3", ] == 0))

  # the chr prefix is handled on either side
  maf_chr = maf
  maf_chr$Chromosome = paste0("chr", maf_chr$Chromosome)
  expect_equal(count_ashm_mutations(maf_chr, regions, md), counts)
})

test_that("count_ashm_mutations warns when handed a coding-only MAF", {
  regions = data.frame(chrom = "1", start = 100, end = 200, name = "R1")
  coding = data.frame(
    Chromosome = "1", Start_Position = 150, End_Position = 150,
    Variant_Classification = "Missense_Mutation", Tumor_Sample_Barcode = "s1"
  )
  expect_warning(count_ashm_mutations(coding, regions), "non-coding")
})

test_that("binarise_ashm_counts applies the published median + 3 rule", {
  counts = as.data.frame(matrix(
    c(0, 1, 2, 10,
      5, 5, 5, 5),
    ncol = 2,
    dimnames = list(c("d1", "d2", "d3", "f1"), c("R1", "R2"))
  ))
  # reference median of R1 over d1-d3 is 1, so the threshold is 4
  called = binarise_ashm_counts(counts, reference_samples = c("d1", "d2", "d3"))
  expect_equal(attr(called, "thresholds")[["R1"]], 4)
  expect_equal(as.integer(called[, "R1"]), c(0L, 0L, 0L, 1L))
  # R2 is flat at 5, so its threshold is 8 and nothing reaches it
  expect_equal(attr(called, "thresholds")[["R2"]], 8)
  expect_true(all(called[, "R2"] == 0))

  # thresholds can be reused so new samples are called the same way
  again = binarise_ashm_counts(counts["f1", , drop = FALSE],
                               thresholds = attr(called, "thresholds"))
  expect_equal(as.integer(again), c(1L, 0L))

  # the offset is settable, and the default reference is every row
  all_rows = binarise_ashm_counts(counts, offset = 0)
  expect_equal(attr(all_rows, "thresholds")[["R1"]], 1.5)
})

test_that("assemble_genetic_features adds one column per aSHM region", {
  regions = data.frame(
    chrom = c("1", "2"), start = c(100, 100), end = c(200, 200),
    name = c("GENEA_TSS", "GENEB_TSS")
  )
  maf = data.frame(
    Hugo_Symbol = c("GENEC", "GENEA", "GENEA", "GENEB"),
    Chromosome = c("3", "1", "1", "2"),
    Start_Position = c(1, 110, 120, 150),
    End_Position = c(1, 110, 120, 150),
    Variant_Classification = c("Missense_Mutation", "Intron", "Intron", "Intron"),
    HGVSp_Short = c("p.A1B", "", "", ""),
    Tumor_Sample_Barcode = c("s1", "s1", "s1", "s2")
  )
  md = data.frame(sample_id = c("s1", "s2"))

  feat = assemble_genetic_features(
    unannotated_maf = maf, genes_coding = "GENEC", genes_noncoding = NULL,
    genes_hotspot = NULL, genes_driver = NULL, sv_from_metadata = NULL,
    these_samples_metadata = md, ashm_regions = regions, genome_build = "grch37"
  )
  expect_true(all(c("GENEA_TSS", "GENEB_TSS") %in% colnames(feat)))
  expect_equal(feat["s1", "GENEA_TSS"], 2)
  expect_equal(feat["s2", "GENEB_TSS"], 1)
  expect_equal(feat["s2", "GENEA_TSS"], 0)

  # presence encoding collapses the count to the non-coding encoding value
  pres = assemble_genetic_features(
    unannotated_maf = maf, genes_coding = "GENEC", genes_noncoding = NULL,
    genes_hotspot = NULL, genes_driver = NULL, sv_from_metadata = NULL,
    these_samples_metadata = md, ashm_regions = regions,
    ashm_encoding = "presence", genome_build = "grch37"
  )
  expect_equal(pres["s1", "GENEA_TSS"], 1)

  # a precomputed matrix is used as given
  supplied = data.frame(GENEA_TSS = c(7, 0), GENEB_TSS = c(0, 9),
                        row.names = c("s1", "s2"))
  from_matrix = assemble_genetic_features(
    unannotated_maf = maf, genes_coding = "GENEC", genes_noncoding = NULL,
    genes_hotspot = NULL, genes_driver = NULL, sv_from_metadata = NULL,
    these_samples_metadata = md, ashm_counts = supplied, genome_build = "grch37"
  )
  expect_equal(from_matrix["s1", "GENEA_TSS"], 7)
  expect_equal(from_matrix["s2", "GENEB_TSS"], 9)
})

test_that("genes_hotspot errors rather than silently dropping driver mutations", {
  # a gene whose curated entries are regions annotates as GENE_driver, not
  # GENE_hotspot; dropping that column would lose the mutations without a word
  maf = data.frame(
    Hugo_Symbol = c("EZH2", "EZH2", "MYD88"),
    Chromosome = c("7", "7", "3"),
    Start_Position = c(148508727, 148506300, 38182641),
    End_Position = c(148508727, 148506300, 38182641),
    Variant_Classification = rep("Missense_Mutation", 3),
    HGVSp_Short = c("p.Y646N", "p.A682G", "p.L265P"),
    Tumor_Sample_Barcode = c("s1", "s2", "s1")
  )
  md = data.frame(sample_id = c("s1", "s2"))

  expect_error(
    assemble_genetic_features(
      unannotated_maf = maf, genes_coding = c("EZH2", "MYD88"),
      genes_noncoding = NULL, genes_hotspot = c("EZH2", "MYD88"),
      genes_driver = NULL, sv_from_metadata = NULL,
      these_samples_metadata = md, genome_build = "grch37"
    ),
    "EZH2"
  )

  # MYD88 alone is fine: its only curated entry is a hotspot
  ok = assemble_genetic_features(
    unannotated_maf = maf, genes_coding = c("EZH2", "MYD88"),
    genes_noncoding = NULL, genes_hotspot = "MYD88", genes_driver = NULL,
    sv_from_metadata = NULL, these_samples_metadata = md,
    genome_build = "grch37"
  )
  expect_true("MYD88_hotspot" %in% colnames(ok))
  # and EZH2's driver mutation is still counted, not dropped
  expect_true(ok["s1", "EZH2"] > 0)
})
