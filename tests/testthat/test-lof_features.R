# Union ("deletion or truncating mutation") features: lof_features

test_that(".validate_lof_features normalises both spec forms", {
  v <- GAMBLR.utils:::.validate_lof_features(list(PTEN = "PTEN_loss"))
  expect_equal(v$PTEN$cnv, "PTEN_loss")
  expect_true("PTEN" %in% v$PTEN$genes)

  # gene symbols default to the entry name plus its HGNC aliases
  v2 <- GAMBLR.utils:::.validate_lof_features(list(LCOR = "C10orf12_loss"))
  expect_true(all(c("LCOR", "C10orf12") %in% v2$LCOR$genes))

  # explicit genes override the alias expansion
  v3 <- GAMBLR.utils:::.validate_lof_features(
    list(X = list(cnv = c("A_loss", "B_loss"), genes = "FOO")))
  expect_equal(v3$X$genes, "FOO")
  expect_equal(v3$X$cnv, c("A_loss", "B_loss"))
})

test_that(".validate_lof_features rejects malformed input", {
  expect_error(GAMBLR.utils:::.validate_lof_features(list("PTEN_loss")),
               "named list")
  expect_error(GAMBLR.utils:::.validate_lof_features(list(PTEN = list())),
               "character vector")
  expect_error(
    GAMBLR.utils:::.validate_lof_features(
      list(PTEN = list(cnv = "PTEN_loss", wrong = 1))),
    "unknown element")
})

test_that("lof_features unions a deletion with truncating mutations only", {
  # s1 truncating only, s2 deletion only, s3 both, s4 missense only, s5 neither
  maf <- data.frame(
    Tumor_Sample_Barcode = c("s1", "s3", "s4"),
    Hugo_Symbol = "PTEN",
    Variant_Classification = c("Nonsense_Mutation", "Frame_Shift_Del",
                               "Missense_Mutation"),
    Chromosome = "10", Start_Position = 89700000,
    End_Position = 89700000, Reference_Allele = "A",
    Tumor_Seq_Allele2 = "T", stringsAsFactors = FALSE
  )
  samples <- paste0("s", 1:5)
  meta <- data.frame(sample_id = samples, seq_type = "genome",
                     stringsAsFactors = FALSE)
  # a single-copy loss in s2 and a deeper loss in s3. Each sample needs a
  # neutral backdrop: value_scale = "auto" centres every sample on its own
  # baseline, so a lone deletion segment would define that baseline itself.
  flank <- function(id) data.frame(
    ID = id, chrom = "10",
    start = c(1, 89800001), end = c(89600000, 135000000),
    LOH_flag = 0, log.ratio = 0, CN = 2, stringsAsFactors = FALSE
  )
  focal <- function(id, lr, cn) data.frame(
    ID = id, chrom = "10", start = 89600001, end = 89800000,
    LOH_flag = 0, log.ratio = lr, CN = cn, stringsAsFactors = FALSE
  )
  segs <- rbind(
    do.call(rbind, lapply(samples, flank)),
    focal("s2", -0.9, 1), focal("s3", -2.5, 0)
  )
  feats <- get_cnv_features("grch37", feature_set = "all")
  feats <- feats[feats$name == "PTEN_loss", ]

  res <- assemble_genetic_features(
    unannotated_maf = maf,
    genes_coding = "PTEN",
    genes_noncoding = character(0),
    genes_hotspot = "MYD88",
    genes_driver = character(0),
    these_samples_metadata = meta,
    sv_from_metadata = NULL,
    seg_data = segs,
    cnv_features = feats,
    lof_features = list(PTEN = "PTEN_loss"),
    genome_build = "grch37"
  )

  # the union column exists and both constituents are gone
  expect_true("PTEN_LOF" %in% colnames(res))
  expect_false("PTEN_loss" %in% colnames(res))
  expect_false("PTEN" %in% colnames(res))

  v <- res[samples, "PTEN_LOF"]
  names(v) <- samples
  expect_gt(v[["s1"]], 0)   # truncating mutation alone
  expect_gt(v[["s2"]], 0)   # deletion alone
  expect_gt(v[["s3"]], 0)   # both
  expect_equal(v[["s4"]], 0) # missense does NOT count
  expect_equal(v[["s5"]], 0) # neither
})
