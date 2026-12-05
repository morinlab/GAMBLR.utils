toy_rules = data.frame(
  max_tier = 1L,
  gene = c("CREBBP", "CREBBP", "EZH2", "EZH2", "MYC", "MYC", "GENEX"),
  entity = c("FL", "*", "FL", "*", "BL", "*", "FL"),
  tier = c(1L, NA, 1L, NA, 1L, NA, 1L),
  role = c("lof", "lof", "gof", "gof", "gof", "gof", "unknown"),
  role_inferred = NA_character_,
  rule_all = c("MUT", "MUT", "MUT", "MUT", "MUT SV=IGH,IGK,IGL", "MUT", "MUT"),
  rule_conservative = c("MUT=TRUNC MUT=HOTSPOT", "MUT=TRUNC MUT=HOTSPOT", "MUT=HOTSPOT", "MUT=HOTSPOT",
                        "MUT=HOTSPOT SV=IGH,IGK,IGL", "MUT=HOTSPOT", ""),
  rule_conservative_inferred = c("MUT=TRUNC MUT=HOTSPOT", "MUT=TRUNC MUT=HOTSPOT", "MUT=HOTSPOT", "MUT=HOTSPOT",
                                 "MUT=HOTSPOT SV=IGH,IGK,IGL", "MUT=HOTSPOT", ""),
  stringsAsFactors = FALSE)

toy_meta = data.frame(sample_id = c("s1", "s2", "s3", "s4"),
                      pathology = c("FL", "FL", "BL", "HGBL-NOS"),
                      myc_ba = c(NA, NA, "POS", NA), stringsAsFactors = FALSE)

# s1: CREBBP missense (not curated) and EZH2 missense outside the Y646 hotspot; s2: CREBBP nonsense;
# s4: EZH2 missense; s5 isn't in the metadata
toy_maf = data.frame(
  Tumor_Sample_Barcode = c("s1", "s1", "s2", "s4", "s5", "s1"),
  Hugo_Symbol = c("CREBBP", "EZH2", "CREBBP", "EZH2", "CREBBP", "GENEX"),
  Variant_Classification = c("Missense_Mutation", "Missense_Mutation", "Nonsense_Mutation", "Missense_Mutation",
                             "Nonsense_Mutation", "Missense_Mutation"),
  Chromosome = c("16", "7", "16", "7", "16", "1"),
  Start_Position = c(3900000, 148500000, 3800000, 148500000, 3800000, 1000),
  End_Position = c(3900000, 148500000, 3800000, 148500000, 3800000, 1000),
  stringsAsFactors = FALSE)

test_that("rules count mutations by mode and entity", {
  all = apply_hit_rules(toy_maf, toy_meta, hit_rules = toy_rules, genome_build = "grch37")$status
  key = function(s, g) all$hit[all$sample_id == s & all$gene == g]
  expect_true(key("s1", "CREBBP"))
  expect_true(key("s1", "GENEX"))
  expect_true(key("s3", "MYC"))                  # myc_ba POS (default sv_from_metadata) hits the SV term
  expect_true(key("s4", "EZH2"))                 # HGBL-NOS has no list: the default rule applies
  expect_false("s5" %in% all$sample_id)
  expect_false(any(all$sample_id == "s3" & all$gene == "CREBBP"))   # BL has a list without CREBBP: not counted

  cons = apply_hit_rules(toy_maf, toy_meta, hit_rules = toy_rules, hits = "conservative", genome_build = "grch37")
  st = cons$status
  expect_false(st$hit[st$sample_id == "s1" & st$gene == "CREBBP"])  # missense outside curated regions
  expect_true(st$hit[st$sample_id == "s2" & st$gene == "CREBBP"])   # truncating, LOF gene
  expect_match(st$hit_by[st$sample_id == "s2" & st$gene == "CREBBP"], "MUT=TRUNC")
  expect_false(any(st$gene == "GENEX"))                              # unknown role: nothing counts
  expect_equal(dim(cons$matrix), c(4L, 3L))
})

test_that("break-apart FISH counts for SV terms and makes them assessed", {
  r = apply_hit_rules(toy_maf, toy_meta, hit_rules = toy_rules, genome_build = "grch37")$status
  myc = r[r$sample_id == "s3" & r$gene == "MYC", ]
  expect_equal(myc$hit_by, "SV=IGH,IGK,IGL")
  expect_true(myc$complete)
  none = apply_hit_rules(toy_maf, toy_meta, hit_rules = toy_rules, genome_build = "grch37", sv_from_metadata = NULL)$status
  myc = none[none$sample_id == "s3" & none$gene == "MYC", ]
  expect_false(myc$hit)
  expect_false(myc$complete)                     # no SV data and no FISH: the SV term wasn't assessed
})

test_that("called hotspots convert to annotate_curated_drivers coordinates", {
  called = data.frame(gene = "EZH2", residue = 646, grch37_chrom = "7", grch37_start = 148508728,
                      grch37_end = 148508726)
  co = called_hotspot_coordinates(called, "grch37")
  expect_equal(co$start, 148508726)
  expect_equal(co$end, 148508728)
  expect_equal(co$class, "hotspot")
  expect_error(apply_hit_rules(toy_maf, toy_meta, hit_rules = toy_rules, hotspots = "all"), "called_hotspots")
})
