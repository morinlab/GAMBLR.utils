toy_rules = data.frame(
  max_tier = 2L,   # the default cut-off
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
  genex = st[st$gene == "GENEX", ]                                   # unknown role: kept, never hit
  expect_true(nrow(genex) == 2 && !any(genex$hit) && all(genex$rule == ""))
  expect_equal(dim(cons$matrix), c(4L, 4L))                       # GENEX included, never hit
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

test_that("summarize_hit_rules counts, tests and pools any-gene hits", {
  st = data.frame(sample_id = rep(paste0("s", 1:40), each = 2), entity = rep(c("A", "B"), each = 40),
                  gene = rep(c("G1", "G2"), 40), stringsAsFactors = FALSE)
  st$hit = (st$gene == "G1" & st$entity == "A" & as.integer(sub("s", "", st$sample_id)) <= 15) |
           (st$gene == "G2" & st$sample_id %in% c("s1", "s30"))
  st$complete = TRUE; st$role = "lof"; st$rule = "MUT"
  s = summarize_hit_rules(st)
  g1 = s$genes[s$genes$gene == "G1", ]
  expect_equal(g1$n_hit[g1$entity == "A"], 15L)
  expect_equal(g1$n_samples[g1$entity == "A"], 20L)
  expect_lt(g1$q_value[g1$entity == "A"], 0.001)
  expect_equal(g1$ci_lower[g1$entity == "B"], 0)
  expect_equal(s$any$n_hit[s$any$entity == "A"], 15L)    # s1 has both genes: counted once
  expect_equal(s$any$n_hit[s$any$entity == "B"], 1L)
})

test_that("summarize_hit_rules summarises by given sample groups", {
  st = data.frame(sample_id = rep(paste0("s", 1:40), each = 2), entity = "A",
                  gene = rep(c("G1", "G2"), 40), stringsAsFactors = FALSE)
  st$hit = st$gene == "G1" & as.integer(sub("s", "", st$sample_id)) <= 15
  st$complete = TRUE; st$role = "lof"; st$rule = "MUT"
  grp = setNames(rep(c("X", "Y"), each = 20), paste0("s", 1:40))
  grp["s40"] = NA
  expect_message(s <- summarize_hit_rules(st, groups = grp), "1 sample")
  g1 = s$genes[s$genes$gene == "G1", ]
  expect_setequal(g1$entity, c("X", "Y"))
  expect_equal(g1$n_hit[g1$entity == "X"], 15L)
  expect_equal(g1$n_samples[g1$entity == "Y"], 19L)
  expect_lt(g1$q_value[g1$entity == "X"], 0.001)
  expect_equal(s$any$n_samples, c(20L, 19L))
  expect_error(summarize_hit_rules(st, groups = unname(grp)), "named")
})

test_that("uncounted genes curated only for an event are scored with that event", {
  rules = rbind(toy_rules, transform(toy_rules[toy_rules$gene == "GENEX", ], gene = "BCL2", role = "gof",
                                     rule_all = "SV=IGH", rule_conservative = "SV=IGH",
                                     rule_conservative_inferred = "SV=IGH"))
  meta = transform(toy_meta, bcl2_ba = c(NA, NA, "POS", NA))
  r = apply_hit_rules(toy_maf, meta, genes = c("BCL2", "EZH2"), hit_rules = rules, uncounted = TRUE,
                      genome_build = "grch37")$status
  b = r[r$gene == "BCL2" & r$sample_id == "s3", ]   # BL: BCL2 not on its list
  expect_false(b$counted)
  expect_equal(b$rule, "SV=IGH")
  expect_true(b$hit)
  e = r[r$gene == "EZH2" & r$sample_id == "s3", ]   # mutation genes keep their mutation-only default
  expect_equal(e$rule, "MUT")
})

test_that("mutations annotated under a gene's other name count for it", {
  rules = rbind(toy_rules, transform(toy_rules[toy_rules$gene == "EZH2" & toy_rules$entity == "*", ], gene = "NSD2"))
  maf = rbind(toy_maf, transform(toy_maf[4, ], Hugo_Symbol = "WHSC1", Chromosome = "4", Start_Position = 1900000,
                                 End_Position = 1900000))
  r = apply_hit_rules(maf, toy_meta, hit_rules = rules, genome_build = "grch37")$status
  expect_true(r$hit[r$sample_id == "s4" & r$gene == "NSD2"])
})

test_that("uncounted = TRUE scores genes not counted in the entity, kept out of totals and tests", {
  maf = rbind(toy_maf, transform(toy_maf[3, ], Tumor_Sample_Barcode = "s3"),               # BL CREBBP nonsense
              transform(toy_maf[1, ], Hugo_Symbol = "NOVEL", Chromosome = "2"))             # gene with no rule
  r = apply_hit_rules(maf, toy_meta, genes = c("CREBBP", "MYC", "NOVEL"), hit_rules = toy_rules,
                      genome_build = "grch37", uncounted = TRUE)
  st = r$status
  bl = st[st$sample_id == "s3" & st$gene == "CREBBP", ]
  expect_true(bl$hit && !bl$counted)               # BL's list lacks CREBBP: scored with the default rule
  expect_true(all(st$counted[st$sample_id == "s1" & st$gene == "CREBBP"]))
  fl_myc = st[st$sample_id == "s1" & st$gene == "MYC", ]
  expect_false(fl_myc$counted)
  expect_equal(fl_myc$rule, "MUT")                 # default rule, mutation terms only
  nov = st[st$sample_id == "s1" & st$gene == "NOVEL", ]
  expect_true(nov$hit && !nov$counted)             # no rule anywhere: any non-silent mutation
  expect_true(is.na(r$matrix["s3", "CREBBP"]))     # matrix stays counted-only
  expect_equal(nrow(st), 4L * 3L)                  # every sample x gene
  cons = apply_hit_rules(maf, toy_meta, genes = "NOVEL", hit_rules = toy_rules, hits = "conservative",
                         genome_build = "grch37", uncounted = TRUE)$status
  expect_false(any(cons$hit))                      # conservative: unknown role, nothing qualifies

  s = summarize_hit_rules(r)
  cr = s$genes[s$genes$gene == "CREBBP", ]
  expect_false(cr$counted[cr$entity == "BL"])
  expect_true(is.na(cr$p_value[cr$entity == "BL"]))
  expect_equal(cr$n_hit[cr$entity == "BL"], 1L)
  expect_equal(s$any$n_hit[s$any$entity == "BL"], 1L)   # s3's MYC FISH counts; its CREBBP hit doesn't add
  only_uncounted = summarize_hit_rules(st[st$gene == "NOVEL", ])
  expect_equal(sum(only_uncounted$any$n_hit), 0L)
})

test_that("lists = 'ignore' counts every requested gene in every entity", {
  maf = rbind(toy_maf, transform(toy_maf[3, ], Tumor_Sample_Barcode = "s3"))
  r = apply_hit_rules(maf, toy_meta, genes = c("CREBBP", "MYC"), hit_rules = toy_rules, genome_build = "grch37",
                      lists = "ignore")
  expect_true(all(r$status$counted))
  expect_equal(nrow(r$status), 4L * 2L)
  expect_equal(r$matrix["s3", "CREBBP"], 1L)            # BL's list lacks CREBBP, counted anyway
  expect_message(apply_hit_rules(maf, toy_meta, genes = "MYC", hit_rules = toy_rules, genome_build = "grch37",
                                 lists = "ignore"), "MYC")   # MYC's SV term applies only in BL
  s = summarize_hit_rules(r)
  expect_true(all(s$genes$counted))
  expect_equal(s$any$n_hit[s$any$entity == "BL"], 1L)
})

test_that("an entity whose list has none of the requested genes still has a list", {
  r = apply_hit_rules(toy_maf, toy_meta, genes = "MYC", hit_rules = toy_rules, genome_build = "grch37")$status
  expect_false(any(r$entity == "FL"))           # FL's list lacks MYC: not counted (no default fallback)
  expect_true(any(r$entity == "HGBL-NOS"))      # no list: default rule
})

test_that("curated non-coding driver regions (NFKBIZ 3' UTR) count; Splice_Region in truncation groups doesn't", {
  rules = rbind(toy_rules,
                transform(toy_rules[toy_rules$gene == "EZH2" & toy_rules$entity == "*", ], gene = "NFKBIZ"),
                transform(toy_rules[toy_rules$gene == "CREBBP" & toy_rules$entity == "*", ], gene = "TNFAIP3"))
  meta = data.frame(sample_id = c("g1", "g2", "c1"), pathology = "DLBCL", seq_type = c("genome", "genome", "capture"),
                    stringsAsFactors = FALSE)
  # g1: NFKBIZ 3' UTR in the curated region; g2: 3' UTR outside it and a TNFAIP3 Splice_Region; c1 (exome): nothing
  maf = data.frame(Tumor_Sample_Barcode = c("g1", "g2", "g2"), Hugo_Symbol = c("NFKBIZ", "NFKBIZ", "TNFAIP3"),
                   Variant_Classification = c("3'UTR", "3'UTR", "Splice_Region"),
                   Chromosome = c("3", "3", "6"), Start_Position = c(101578300, 101579500, 138196060),
                   End_Position = c(101578300, 101579500, 138196060), stringsAsFactors = FALSE)
  for(h in c("all", "conservative")){
    r = apply_hit_rules(maf, meta, hit_rules = rules, hits = h, genome_build = "grch37")$status
    hit = function(s, g) r$hit[r$sample_id == s & r$gene == g]
    expect_true(hit("g1", "NFKBIZ"))
    expect_false(hit("g2", "NFKBIZ"))
    expect_false(hit("g2", "TNFAIP3"))
    expect_true(all(r$complete[r$gene == "NFKBIZ"]))   # exomes cover the UTR hotspot region too
  }
  # the same mutation from a separate non-coding MAF, with a coding MAF that has none
  r = apply_hit_rules(maf[0, ], meta, hit_rules = rules, noncoding_maf = maf, genome_build = "grch37")$status
  expect_true(r$hit[r$sample_id == "g1" & r$gene == "NFKBIZ"])
})
