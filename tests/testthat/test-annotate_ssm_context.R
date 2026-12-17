# The fixture is a 2-contig FASTA built so every motif position is known by
# construction: chr1 is "AACCTT" x 20, which puts one forward WRCY (AACC) every
# 6 bases with its target C at positions 3, 9, 15, ... and contains no G, so the
# reverse-complement motif RGYW never matches. chr2 is the same sequence with a
# 30 bp run of N in the middle, which is what pins the reference-gap behaviour.
mini_fa <- function() test_path("fixtures", "mini_ref.fa")
CHR1 <- strrep("AACCTT", 20)
CHR2 <- paste0(strrep("AACCTT", 5), strrep("N", 30), strrep("AACCTT", 5))

test_that("the FASTA fetcher reads an indexed FASTA without Bioconductor", {
    f <- .fasta_fetcher(mini_fa())

    expect_equal(f("chr1", 1, 6), "AACCTT")
    expect_equal(f("chr1", 1, 120), CHR1)
    # a span crossing the 60-base line boundary, where the offset arithmetic
    # has to skip a newline
    expect_equal(f("chr1", 58, 64), substr(CHR1, 58, 64))
    expect_equal(f("chr2", 31, 40), strrep("N", 10))
    # vectorised, and in one call
    expect_equal(f(c("chr1", "chr2"), c(1, 1), c(6, 6)), c("AACCTT", "AACCTT"))
})

test_that("the FASTA fetcher matches chromosome naming and clamps to the contig", {
    f <- .fasta_fetcher(mini_fa())

    # the fixture is "chr"-prefixed; a MAF-style bare name must still resolve
    expect_equal(f("1", 1, 6), "AACCTT")
    # past either end, the sequence is truncated rather than erroring
    expect_equal(f("chr1", -5, 6), "AACCTT")
    expect_equal(f("chr1", 119, 130), substr(CHR1, 119, 120))
    # a contig the reference does not have
    expect_true(is.na(f("chrZ", 1, 10)))
    expect_equal(f(c("chr1", "chrZ"), c(1, 1), c(6, 10)), c("AACCTT", NA))
})

test_that("a soft-masked reference reads the same as a hard-masked one", {
    soft <- file.path(tempdir(), "soft_ref.fa")
    writeLines(sub("^(>.*)$", "\\1", tolower(readLines(mini_fa()))), soft)
    # lowercasing does not change any byte offset, so the index carries over
    sub_fa <- readLines(soft)
    sub_fa[grepl("^>", tolower(sub_fa))] <- c(">chr1", ">chr2")
    writeLines(sub_fa, soft)
    file.copy(paste0(mini_fa(), ".fai"), paste0(soft, ".fai"), overwrite = TRUE)

    expect_equal(.fasta_fetcher(soft)("chr1", 1, 6), "AACCTT")
})

test_that("a missing FASTA or index is reported clearly", {
    expect_error(.fasta_fetcher(file.path(tempdir(), "no_such.fa")), "does not exist")

    bare <- file.path(tempdir(), "unindexed.fa")
    writeLines(c(">chr1", "AACCTT"), bare)
    expect_error(.fasta_fetcher(bare), "samtools faidx")
})

test_that("annotate_ssm_context labels SITE, MOTIF and FALSE from the FASTA", {
    maf <- data.frame(
        Chromosome        = rep("1", 4),
        Start_Position    = c(9, 10, 11, 15),
        Reference_Allele  = c("C", "C", "T", "C"),
        Tumor_Seq_Allele2 = c("T", "T", "C", "T"),
        stringsAsFactors  = FALSE)

    ann <- annotate_ssm_context(maf, motif = "WRCY", index = 3,
                                fastaPath = mini_fa())
    # 9 and 15 are the C of an AACC; 10 is the Y of the same motif; 11 is outside
    expect_equal(ann$WRCY, c("SITE", "MOTIF", "FALSE", "SITE"))
    # the reported window is 2 * nchar(motif) - 1 centred on the variant
    expect_equal(ann$seq[1], substr(CHR1, 6, 12))
    expect_equal(nchar(ann$seq[1]), 7L)
})

test_that("non-SNVs are not assessed", {
    maf <- data.frame(
        Chromosome        = c("1", "1", "1"),
        Start_Position    = c(9, 9, 9),
        Reference_Allele  = c("AA", "-", "C"),
        Tumor_Seq_Allele2 = c("A", "AT", "C"),
        stringsAsFactors  = FALSE)

    ann <- annotate_ssm_context(maf, fastaPath = mini_fa())
    # an MNV, an insertion, and a non-substitution all get NA
    expect_true(all(is.na(ann$WRCY)))
})

test_that("a reference gap contributes no motif matches", {
    # Every N would match every motif letter if ambiguity codes were honoured in
    # the subject, which used to push the expected fraction above 1. Only
    # literal A/C/G/T may match, so chr2 scores exactly like its called bases:
    # 10 target C's among 20 eligible C/G bases.
    maf <- data.frame(
        Chromosome        = rep("2", 5),
        Start_Position    = c(9, 15, 21, 27, 63),
        Reference_Allele  = rep("C", 5),
        Tumor_Seq_Allele2 = rep("T", 5),
        stringsAsFactors  = FALSE)
    regions <- data.frame(chrom = "2", start = 1, end = 90, name = "gap_region",
                          stringsAsFactors = FALSE)

    res <- calc_motif_enrichment(maf, regions = regions, fastaPath = mini_fa())

    expect_equal(nrow(res), 1L)
    expect_lte(res$expected_fraction, 1)
    expect_equal(res$expected_fraction, 0.5)
    expect_equal(res$n_snv, 5L)
    expect_equal(res$n_site, 5L)
    expect_equal(res$observed_fraction, 1)
    expect_equal(res$enrichment, 2)
    expect_true(res$p_value < 0.05)
})

test_that("a gap-free region of the same sequence scores identically", {
    maf <- data.frame(
        Chromosome        = rep("1", 5),
        Start_Position    = c(9, 15, 21, 27, 33),
        Reference_Allele  = rep("C", 5),
        Tumor_Seq_Allele2 = rep("T", 5),
        stringsAsFactors  = FALSE)
    regions <- data.frame(chrom = "1", start = 1, end = 120, name = "clean_region",
                          stringsAsFactors = FALSE)

    res <- calc_motif_enrichment(maf, regions = regions, fastaPath = mini_fa())
    expect_equal(res$expected_fraction, 0.5)
})

test_that("the BSgenome route is optional and reaches the same sequence", {
    skip_if_not_installed("BSgenome")
    skip_if_not_installed("GenomeInfoDb")
    skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg38")

    f <- .bsgenome_fetcher("hg38")
    s <- f("1", 1000000, 1000009)
    expect_equal(nchar(s), 10L)
    expect_match(s, "^[ACGTN]+$")
    # bare and prefixed chromosome names both resolve; unknown contigs are NA
    expect_equal(f("chr1", 1000000, 1000009), s)
    expect_true(is.na(f("chrZZ", 1, 10)))
})

test_that("an unsupported build or absent genome is reported, not assumed", {
    expect_error(.bsgenome_fetcher("hg19"), "unsupported genome_build")
})

# ---- finding the reference without being told where it is --------------------

test_that("an option names the reference, per build or for every build", {
    old <- options(GAMBLR.genome_fasta = NULL); on.exit(options(old), add = TRUE)

    # one path for whatever build is asked for
    options(GAMBLR.genome_fasta = mini_fa())
    expect_equal(suppressMessages(.resolve_genome_fasta("hg38")), mini_fa())

    # one path per build: the right build resolves, another does not
    options(GAMBLR.genome_fasta = c(hg38 = mini_fa()))
    expect_equal(suppressMessages(.resolve_genome_fasta("hg38")), mini_fa())
    expect_null(.resolve_genome_fasta("grch37"))

    # {genome_build} is filled in
    tmpl <- file.path(dirname(mini_fa()), "{genome_build}_ref.fa")
    file.copy(mini_fa(), sub("\\{genome_build\\}", "hg38", tmpl), overwrite = TRUE)
    file.copy(paste0(mini_fa(), ".fai"),
              paste0(sub("\\{genome_build\\}", "hg38", tmpl), ".fai"), overwrite = TRUE)
    on.exit(unlink(c(sub("\\{genome_build\\}", "hg38", tmpl),
                     paste0(sub("\\{genome_build\\}", "hg38", tmpl), ".fai"))), add = TRUE)
    options(GAMBLR.genome_fasta = tmpl)
    expect_equal(suppressMessages(.resolve_genome_fasta("hg38")),
                 sub("\\{genome_build\\}", "hg38", tmpl))
})

test_that("an unreadable or unindexed candidate is passed over, not used", {
    old <- options(GAMBLR.genome_fasta = NULL); on.exit(options(old), add = TRUE)

    # Isolate the option route. Without this the fall-through reaches the config route, which
    # on a machine whose GAMBLR config resolves to a real reference returns that path instead
    # of NULL, so the test would pass or fail on local setup rather than on the behaviour.
    old_env <- Sys.getenv("R_CONFIG_FILE", unset = NA)
    on.exit(if(is.na(old_env)) Sys.unsetenv("R_CONFIG_FILE") else
            Sys.setenv(R_CONFIG_FILE = old_env), add = TRUE)
    bare_cfg <- file.path(tempdir(), "no_genome_fasta_config.yml")
    writeLines(c("default:", '    project_base: "/nonexistent/"'), bare_cfg)
    on.exit(unlink(bare_cfg), add = TRUE)
    Sys.setenv(R_CONFIG_FILE = bare_cfg)

    options(GAMBLR.genome_fasta = file.path(tempdir(), "absent.fa"))
    expect_null(.resolve_genome_fasta("hg38"))

    # present but with no .fai, which the FASTA reader needs
    unindexed <- file.path(tempdir(), "unindexed_ref.fa")
    file.copy(mini_fa(), unindexed, overwrite = TRUE)
    on.exit(unlink(unindexed), add = TRUE)
    options(GAMBLR.genome_fasta = unindexed)
    expect_null(.resolve_genome_fasta("hg38"))

    expect_null(.resolve_genome_fasta(NULL))
})

test_that("the GAMBLR config supplies the reference, relative to project_base", {
    old <- options(GAMBLR.genome_fasta = NULL); on.exit(options(old), add = TRUE)
    old_env <- Sys.getenv("R_CONFIG_FILE", unset = NA)
    on.exit(if(is.na(old_env)) Sys.unsetenv("R_CONFIG_FILE") else
            Sys.setenv(R_CONFIG_FILE = old_env), add = TRUE)

    cfg <- file.path(tempdir(), "test_config.yml")
    writeLines(c("default:",
                 paste0('    project_base: "', normalizePath(dirname(mini_fa())), '"'),
                 "    resources:",
                 '        genome_fasta: "mini_ref.fa"'), cfg)
    Sys.setenv(R_CONFIG_FILE = cfg)

    expect_equal(normalizePath(suppressMessages(.resolve_genome_fasta("hg38"))),
                 normalizePath(mini_fa()))

    # a build the config cannot satisfy falls through rather than erroring
    writeLines(c("default:",
                 paste0('    project_base: "', normalizePath(dirname(mini_fa())), '"'),
                 "    resources:",
                 "        genome_fasta:",
                 '            grch37: "mini_ref.fa"'), cfg)
    expect_equal(normalizePath(suppressMessages(.resolve_genome_fasta("grch37"))),
                 normalizePath(mini_fa()))
    expect_null(.resolve_genome_fasta("hg38"))
})

test_that("a config that cannot be read is not an error", {
    old <- options(GAMBLR.genome_fasta = NULL); on.exit(options(old), add = TRUE)
    old_env <- Sys.getenv("R_CONFIG_FILE", unset = NA)
    on.exit(if(is.na(old_env)) Sys.unsetenv("R_CONFIG_FILE") else
            Sys.setenv(R_CONFIG_FILE = old_env), add = TRUE)

    cfg <- file.path(tempdir(), "keyless_config.yml")
    writeLines(c("default:", '    project_base: "/nowhere"'), cfg)
    Sys.setenv(R_CONFIG_FILE = cfg)
    # resources$genome_fasta is absent, so check_config_and_value() stops; that
    # must read as "nothing configured", not as a failure
    expect_null(.resolve_genome_fasta("hg38"))
})

test_that("annotate_ssm_context finds the reference on its own", {
    old <- options(GAMBLR.genome_fasta = c(hg38 = mini_fa()))
    on.exit(options(old), add = TRUE)

    maf <- data.frame(
        Chromosome        = c("1", "1", "1"),
        Start_Position    = c(9, 10, 11),
        Reference_Allele  = c("C", "C", "T"),
        Tumor_Seq_Allele2 = c("T", "T", "C"),
        stringsAsFactors  = FALSE)

    ann <- suppressMessages(annotate_ssm_context(maf, genome_build = "hg38"))
    expect_equal(ann$WRCY, c("SITE", "MOTIF", "FALSE"))
    # and it says which reference it used
    expect_message(annotate_ssm_context(maf, genome_build = "hg38"),
                   "reference FASTA from options")
})

test_that("an explicit fastaPath still wins over anything configured", {
    old <- options(GAMBLR.genome_fasta = file.path(tempdir(), "absent.fa"))
    on.exit(options(old), add = TRUE)
    # the option points at nothing; naming the file directly must still work and
    # must not consult the option at all
    expect_equal(.fasta_fetcher(mini_fa())("chr1", 1, 6), "AACCTT")
    maf <- data.frame(Chromosome = "1", Start_Position = 9,
                      Reference_Allele = "C", Tumor_Seq_Allele2 = "T",
                      stringsAsFactors = FALSE)
    expect_silent(ann <- annotate_ssm_context(maf, fastaPath = mini_fa()))
    expect_equal(ann$WRCY, "SITE")
})
