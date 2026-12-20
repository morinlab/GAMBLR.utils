#' @title Annotate mutations with their sequence-motif context
#'
#' @description Labels each single-nucleotide variant by whether it falls at
#' the target base of a sequence motif (e.g. the C of the AID hotspot WRCY),
#' elsewhere within the motif, or outside it. Both strands are checked.
#'
#' @details For each SNV the reference sequence around the mutated base is
#' retrieved (once per distinct position). A variant is labelled:
#' \describe{
#'   \item{SITE}{the mutated base is the `index` base of the motif on the
#'   forward strand, or the corresponding base of its reverse complement
#'   (e.g. the G of RGYW for WRCY);}
#'   \item{MOTIF}{the mutated base lies inside an occurrence of the motif
#'   (either strand) but not at the indexed base;}
#'   \item{FALSE}{neither.}
#' }
#' Indels and multi-base substitutions are not assessed and get `NA`.
#'
#' With `aid_alleles = TRUE`, a SITE also requires the substitution expected
#' from AID/error-prone repair, read on the motif's strand: C>T or C>G at a C
#' target, A>G or A>T at an A target (e.g. the WA motif of polymerase eta).
#' Substitutions at the site with other alleles are then labelled MOTIF.
#'
#' The reference comes from `fastaPath` when given: an uncompressed FASTA with
#' a `.fai` index beside it, which is read directly and needs no other packages.
#' With no `fastaPath`, one is looked for, in order: the `GAMBLR.genome_fasta`
#' option, then the GAMBLR config key `resources$genome_fasta`, taken relative
#' to `project_base` unless it starts with `/` or `~`. Either may hold a single
#' template containing `{genome_build}` or one value per build, and a candidate
#' counts only when its `.fai` is there too, so an unindexed reference is passed
#' over rather than failing later. To point at your own copy for a session:
#' `options(GAMBLR.genome_fasta = c(hg38 = "~/gambl_results/ref/genome.fa"))`.
#' Failing all of those the reference comes from the BSgenome package for
#' `genome_build`
#' (BSgenome.Hsapiens.UCSC.hg19 for grch37, BSgenome.Hsapiens.UCSC.hg38 for
#' hg38), which has to be installed alongside BSgenome and GenomeInfoDb. Those
#' are suggested rather than required, so the FASTA route works on its own.
#' Chromosome names with or without a "chr" prefix are matched to the
#' reference's naming automatically, and sequence is read uppercase, so a
#' soft-masked reference behaves like a hard-masked one.
#'
#' @param maf MAF data frame (required columns: Chromosome, Start_Position,
#'   Reference_Allele, Tumor_Seq_Allele2).
#' @param motif Motif in IUPAC code (default "WRCY"). A vector annotates
#'   several motifs at once, adding one column per motif.
#' @param index Position of the target base within the motif (default 3, the
#'   C of WRCY). Recycled to the length of `motif`.
#' @param genome_build "grch37" or "hg38". Taken from `maf` when it is a
#'   maf_data object.
#' @param fastaPath Optional path to an uncompressed, `.fai`-indexed FASTA of
#'   the matching build. Supplying one avoids the BSgenome packages entirely and
#'   skips the option and config lookup described in Details.
#' @param aid_alleles If TRUE, require an AID-type substitution for SITE (see
#'   Details). Default FALSE.
#' @param motif_strand If TRUE, add a `<motif>_strand` column giving the strand
#'   on which the motif was found for SITE calls: "+" (the reference base is
#'   the motif's target) or "-" (it is the target's complement on the reverse
#'   strand). Default FALSE.
#'
#' @return `maf` with a `seq` column (reference sequence centred on the
#'   variant, spanning the first motif's length either side) and one column per
#'   motif, named after the motif, with values "SITE", "MOTIF", "FALSE" or NA.
#'
#' @import dplyr
#' @export
#'
#' @examples
#' \dontrun{
#' my_maf <- GAMBLR.open::get_coding_ssm() %>%
#'   dplyr::filter(Hugo_Symbol=="BCL2")
#'
#' annotated = annotate_ssm_context(maf = my_maf,
#'                                  motif = c("WRCY", "AGCT", "WA"),
#'                                  index = c(3, 3, 2),
#'                                  genome_build = "grch37",
#'                                  aid_alleles = TRUE)
#' table(annotated$WRCY, useNA = "ifany")
#'}
annotate_ssm_context <- function(maf,
                                 motif = "WRCY",
                                 index = 3,
                                 genome_build,
                                 fastaPath,
                                 aid_alleles = FALSE,
                                 motif_strand = FALSE){

    if(missing(genome_build)) genome_build = NULL
    if(is.null(genome_build) && "maf_data" %in% class(maf)){
        genome_build = get_genome_build(maf)
    }
    index = rep_len(index, length(motif))
    for(i in seq_along(motif)){
        if(index[i] < 1 || index[i] > nchar(motif[i])){
            stop("index ", index[i], " is outside motif ", motif[i])
        }
    }
    needed = c("Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2")
    if(!all(needed %in% colnames(maf))){
        stop("maf must contain the columns ", paste(needed, collapse = ", "))
    }
    fetch = .reference_fetcher(genome_build, if(missing(fastaPath)) NULL else fastaPath)

    ref = toupper(as.character(maf$Reference_Allele))
    alt = toupper(as.character(maf$Tumor_Seq_Allele2))
    is_snv = nchar(ref) == 1 & nchar(alt) == 1 & ref %in% c("A", "C", "G", "T") &
        alt %in% c("A", "C", "G", "T") & ref != alt

    # one reference lookup per distinct position, wide enough for every motif
    flank = max(nchar(motif)) - 1
    chrom = as.character(maf$Chromosome)
    pos = as.numeric(maf$Start_Position)
    key = paste(chrom, pos, sep = ":")
    ukey = unique(key[is_snv])
    win = rep(NA_character_, length(key))
    if(length(ukey)){
        uchrom = sub(":[^:]*$", "", ukey)
        upos = as.numeric(sub(".*:", "", ukey))
        useq = fetch(uchrom, upos - flank, upos + flank)
        win[is_snv] = useq[match(key[is_snv], ukey)]
    }
    centre = flank + 1

    for(i in seq_along(motif)){
        maf[[motif[i]]] = .motif_status(win, ref, alt, is_snv, motif[i], index[i], centre,
                                         aid_alleles, strand_col = FALSE)
        if(motif_strand){
            maf[[paste0(motif[i], "_strand")]] = .motif_status(win, ref, alt, is_snv, motif[i],
                                                                 index[i], centre, aid_alleles,
                                                                 strand_col = TRUE)
        }
    }
    l1 = nchar(motif[1])
    maf$seq = ifelse(is.na(win), NA_character_, substr(win, centre - l1 + 1, centre + l1 - 1))
    maf
}


#' @title Enrichment of mutations at a sequence motif
#'
#' @description Tests whether the single-nucleotide variants in each gene or
#' region fall at the target base of a motif (e.g. the C of the AID hotspot
#' WRCY) more often than expected from that region's own sequence.
#'
#' @details Only SNVs whose reference base could be a motif target are
#' counted (for WRCY: C on the forward strand or G on the reverse, i.e. any
#' C/G). The observed fraction is the share of those SNVs labelled SITE by
#' [annotate_ssm_context()]. The expected fraction is the share of the same
#' bases in the region's reference sequence that are motif targets, so the
#' comparison controls for base composition and for C/G mutations being more
#' common than A/T ones. A one-sided binomial test asks whether the observed
#' fraction exceeds the expected one. Only a literal A, C, G or T can match the
#' motif, so a region overlapping a reference gap is scored from its called
#' bases alone rather than treating each N as a wildcard.
#'
#' With `aid_alleles = TRUE`, SITE also requires an AID-type allele and the
#' expected fraction is multiplied by 2/3 (two of the three possible
#' substitutions), which assumes the three alternatives are equally likely
#' at random.
#'
#' The expected fraction comes from the whole region's sequence, so the SNVs
#' should come from data that cover it evenly: use genome data, or restrict
#' `regions` to the captured sequence for exome/capture data.
#'
#' Regions: supply `regions` (data frame with columns chrom, start, end, name;
#' mutations are assigned to every region they fall in). Otherwise each value
#' of `group_col` (default Hugo_Symbol) is one region spanning its SNVs, padded
#' by `pad` bp on each side; this assumes one chromosome per group.
#'
#' @param maf MAF data frame (columns as for [annotate_ssm_context()]).
#' @param motif Motif in IUPAC code (default "WRCY").
#' @param index Position of the target base in the motif (default 3).
#' @param genome_build "grch37" or "hg38" (taken from a maf_data object).
#' @param fastaPath Optional path to an uncompressed, `.fai`-indexed FASTA of
#'   the matching build. Supplying one avoids the BSgenome packages entirely and
#'   skips the option and config lookup described in Details.
#' @param regions Optional data frame of regions (chrom, start, end, name).
#' @param group_col Column defining groups when `regions` is not given.
#' @param pad Padding (bp) added to each group's span. Default 0.
#' @param aid_alleles Require AID-type alleles at SITE (default FALSE).
#' @param min_snv Groups with fewer eligible SNVs are reported without a test.
#'   Default 5.
#'
#' @return A data frame with one row per region: name, chrom, start, end,
#'   n_snv (eligible SNVs), n_site, observed_fraction, expected_fraction,
#'   enrichment (observed / expected) and p_value.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' maf = GAMBLR.open::get_ssm_by_regions(regions_list = c("12:7055631-7070479", "18:60790579-60987361"))
#' calc_motif_enrichment(maf, genome_build = "grch37")
#' }
calc_motif_enrichment <- function(maf,
                                  motif = "WRCY",
                                  index = 3,
                                  genome_build,
                                  fastaPath,
                                  regions,
                                  group_col = "Hugo_Symbol",
                                  pad = 0,
                                  aid_alleles = FALSE,
                                  min_snv = 5){

    if(missing(genome_build)) genome_build = NULL
    if(is.null(genome_build) && "maf_data" %in% class(maf)){
        genome_build = get_genome_build(maf)
    }
    fp = if(missing(fastaPath)) NULL else fastaPath
    fetch = .reference_fetcher(genome_build, fp)
    ann = annotate_ssm_context(as.data.frame(maf), motif = motif, index = index,
                               genome_build = genome_build,
                               fastaPath = if(is.null(fp)) NULL else fp,
                               aid_alleles = aid_alleles)
    status = ann[[motif]]
    target = .motif_target_bases(motif, index)   # e.g. c("C", "G") for WRCY
    eligible = !is.na(status) & toupper(ann$Reference_Allele) %in% target
    chrom = sub("^chr", "", as.character(ann$Chromosome))
    pos = as.numeric(ann$Start_Position)

    if(missing(regions)){
        if(!group_col %in% colnames(ann)) stop("group_col ", group_col, " is not a column of maf")
        g = as.character(ann[[group_col]])
        keep = eligible & !is.na(g) & g != ""
        if(!any(keep)) stop("no eligible SNVs to test")
        regions = do.call(rbind, lapply(split(which(keep), g[keep]), function(ix){
            data.frame(chrom = names(sort(table(chrom[ix]), decreasing = TRUE))[1],
                       start = min(pos[ix]) - pad, end = max(pos[ix]) + pad,
                       name = g[ix[1]], stringsAsFactors = FALSE)
        }))
    }else{
        regions = as.data.frame(regions)
        if(!all(c("chrom", "start", "end", "name") %in% colnames(regions))){
            stop("regions needs columns chrom, start, end and name")
        }
        regions$chrom = sub("^chr", "", as.character(regions$chrom))
    }
    regions$start = pmax(1, regions$start)

    seqs = fetch(regions$chrom, regions$start, regions$end)
    out = lapply(seq_len(nrow(regions)), function(i){
        inr = eligible & chrom == regions$chrom[i] & pos >= regions$start[i] & pos <= regions$end[i]
        n_snv = sum(inr)
        n_site = sum(status[inr] == "SITE")
        exp_frac = .expected_site_fraction(seqs[i], motif, index)
        if(aid_alleles) exp_frac = exp_frac * 2 / 3
        p = if(n_snv >= min_snv && is.finite(exp_frac) && exp_frac > 0){
            stats::binom.test(n_site, n_snv, p = exp_frac, alternative = "greater")$p.value
        }else NA_real_
        data.frame(name = regions$name[i], chrom = regions$chrom[i], start = regions$start[i],
                   end = regions$end[i], n_snv = n_snv, n_site = n_site,
                   observed_fraction = if(n_snv) n_site / n_snv else NA_real_,
                   expected_fraction = exp_frac,
                   enrichment = if(n_snv && exp_frac > 0) (n_site / n_snv) / exp_frac else NA_real_,
                   p_value = p, stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}


# ---- internal helpers -------------------------------------------------------

.iupac_regex <- c(A = "A", C = "C", G = "G", T = "T", R = "[AG]", Y = "[CT]", S = "[GC]",
                  W = "[AT]", K = "[GT]", M = "[AC]", B = "[CGT]", D = "[AGT]", H = "[ACT]",
                  V = "[ACG]", N = "[ACGT]")
.iupac_comp <- c(A = "T", T = "A", C = "G", G = "C", R = "Y", Y = "R", S = "S", W = "W",
                 K = "M", M = "K", B = "V", D = "H", H = "D", V = "B", N = "N")

.motif_regex <- function(m){
    b = strsplit(toupper(m), "")[[1]]
    if(!all(b %in% names(.iupac_regex))) stop("motif ", m, " contains non-IUPAC letters")
    paste0("^", paste(.iupac_regex[b], collapse = ""), "$")
}
.revcomp_motif <- function(m) paste(rev(.iupac_comp[strsplit(toupper(m), "")[[1]]]), collapse = "")

# reference bases that can be the target: the forward target letter and its complement
.motif_target_bases <- function(motif, index){
    b = substr(toupper(motif), index, index)
    fwd = strsplit(gsub("[][]", "", .iupac_regex[b]), "")[[1]]
    rev = strsplit(gsub("[][]", "", .iupac_regex[.iupac_comp[b]]), "")[[1]]
    unique(c(fwd, rev))
}

# SITE/MOTIF/FALSE (or the strand of SITE) for each row
.motif_status <- function(win, ref, alt, is_snv, motif, index, centre, aid_alleles, strand_col){
    L = nchar(motif)
    rc = .revcomp_motif(motif)
    rindex = L - index + 1
    fwd_re = .motif_regex(motif)
    rev_re = .motif_regex(rc)
    ok = is_snv & !is.na(win)
    fwd_sub = substr(win, centre - index + 1, centre - index + L)
    rev_sub = substr(win, centre - rindex + 1, centre - rindex + L)
    fwd_site = ok & grepl(fwd_re, fwd_sub)
    rev_site = ok & grepl(rev_re, rev_sub)
    if(aid_alleles){
        comp = c(A = "T", C = "G", G = "C", T = "A")
        allowed = function(r, a) (r == "C" & a %in% c("T", "G")) | (r == "A" & a %in% c("G", "T"))
        fwd_site = fwd_site & allowed(ref, alt)
        rev_site = rev_site & allowed(unname(comp[ref]), unname(comp[alt]))
    }
    if(strand_col){
        return(ifelse(fwd_site & rev_site, "both", ifelse(fwd_site, "+", ifelse(rev_site, "-", NA_character_))))
    }
    in_motif = rep(FALSE, length(win))
    for(s in seq_len(L)){   # every L-mer that contains the centre base
        sub = substr(win, centre - L + s, centre - 1 + s)
        in_motif = in_motif | (ok & (grepl(fwd_re, sub) | grepl(rev_re, sub)))
    }
    out = ifelse(fwd_site | rev_site, "SITE", ifelse(in_motif, "MOTIF", "FALSE"))
    out[!ok] = NA_character_
    out
}

# fraction of target-eligible bases in seq that are motif targets (either strand)
# Every L-mer is tested with the same IUPAC regex .motif_status() uses, so only a
# literal A, C, G or T in the reference can match. An N (a reference gap) matches
# nothing, which keeps the fraction inside [0, 1]; interpreting it as a wildcard,
# as Biostrings::matchPattern(fixed = FALSE) does, let gap-rich regions report an
# expected fraction above 1.
.expected_site_fraction <- function(seq, motif, index){
    if(is.na(seq) || !nchar(seq)) return(NA_real_)
    s = toupper(seq)
    L = nchar(motif)
    n = nchar(s)
    if(n < L) return(NA_real_)
    starts = seq_len(n - L + 1)
    kmers = substring(s, starts, starts + L - 1)
    fwd = starts[grepl(.motif_regex(motif), kmers)]
    rev = starts[grepl(.motif_regex(.revcomp_motif(motif)), kmers)]
    targets = unique(c(fwd + index - 1, rev + (L - index)))
    bases = strsplit(s, "")[[1]]
    n_eligible = sum(bases %in% .motif_target_bases(motif, index))
    if(n_eligible == 0) return(NA_real_)
    length(targets) / n_eligible
}

# returns function(chrom, start, end) -> character sequences, matching the
# reference's chromosome naming whatever the input uses. Sequences come back
# uppercase, so a soft-masked reference reads the same as a hard one.
.reference_fetcher <- function(genome_build, fastaPath = NULL){
    if(is.null(fastaPath)) fastaPath = .resolve_genome_fasta(genome_build)
    if(!is.null(fastaPath)) return(.fasta_fetcher(fastaPath))
    if(is.null(genome_build)){
        stop("Provide genome_build (or a maf_data object that carries it) or fastaPath")
    }
    .bsgenome_fetcher(genome_build)
}

# Where to look for a reference FASTA when the caller named none. Tried in
# order, each skipped without complaint when it yields nothing:
#   1. options(GAMBLR.genome_fasta = ...)
#   2. the GAMBLR config key resources$genome_fasta, read through
#      GAMBLR.helpers, relative to project_base unless it is an absolute path
# Either source may hold one template containing {genome_build}, or one value
# per build, matching how the config states blacklists. A candidate counts only
# when its .fai is there too, so an unindexed reference is passed over here
# rather than failing once a lookup is attempted. Returns NULL when nothing is
# configured or nothing configured is readable, which leaves BSgenome to it.
.resolve_genome_fasta <- function(genome_build){
    if(is.null(genome_build) || !nzchar(genome_build)) return(NULL)

    for_build = function(x){
        if(is.null(x)) return(NULL)
        if(is.list(x) || length(x) > 1 || !is.null(names(x))){
            if(!genome_build %in% names(x)) return(NULL)
            x = x[[genome_build]]
        }
        x = as.character(x)
        if(length(x) != 1 || is.na(x) || !nzchar(x)) return(NULL)
        gsub("{genome_build}", genome_build, x, fixed = TRUE)
    }
    readable = function(path){
        if(is.null(path)) return(NULL)
        path = path.expand(path)
        if(file.exists(path) && file.exists(paste0(path, ".fai"))) path else NULL
    }

    found = readable(for_build(getOption("GAMBLR.genome_fasta")))
    if(!is.null(found)){
        message("reference FASTA from options(GAMBLR.genome_fasta): ", found)
        return(found)
    }

    found = readable(tryCatch({
        rel = for_build(GAMBLR.helpers::check_config_and_value("resources$genome_fasta"))
        if(is.null(rel)){
            NULL
        }else if(grepl("^(/|~)", rel)){
            rel
        }else{
            file.path(sub("/+$", "", GAMBLR.helpers::check_config_and_value("project_base")), rel)
        }
    }, error = function(e) NULL))
    if(!is.null(found)){
        message("reference FASTA from the GAMBLR config (resources$genome_fasta): ", found)
        return(found)
    }

    NULL
}

# An indexed FASTA is read directly: the .fai gives each sequence's byte offset
# and line layout, so the offset of any base is arithmetic and the bases are one
# seek away. This needs no Bioconductor, which is why it is the path that always
# works. It reads uncompressed FASTA only - a bgzipped reference still has to go
# through Rsamtools, or be decompressed first.
.fasta_fetcher <- function(fastaPath){
    if(!file.exists(fastaPath)) stop("fastaPath ", fastaPath, " does not exist")
    fai_path = paste0(fastaPath, ".fai")
    if(!file.exists(fai_path)){
        stop("No FASTA index beside ", fastaPath, " (expected ", fai_path,
             "). Create one with `samtools faidx`.")
    }
    fai = utils::read.table(fai_path, sep = "\t", quote = "", comment.char = "",
                            stringsAsFactors = FALSE,
                            col.names = c("name", "length", "offset", "linebases", "linewidth"),
                            colClasses = c("character", "numeric", "numeric", "numeric", "numeric"))
    row_of = stats::setNames(seq_len(nrow(fai)), fai$name)
    use_chr = any(grepl("^chr", fai$name))
    # byte offset of base i (1-based) of the sequence on index row r
    byte_at = function(r, i){
        fai$offset[r] + (i - 1) %/% fai$linebases[r] * fai$linewidth[r] +
            (i - 1) %% fai$linebases[r]
    }
    function(chrom, start, end){
        chrom = sub("^chr", "", as.character(chrom))
        if(use_chr) chrom = paste0("chr", chrom)
        out = rep(NA_character_, length(chrom))
        r = row_of[chrom]
        con = file(fastaPath, open = "rb")
        on.exit(close(con))
        for(k in which(!is.na(r))){
            rr = r[[k]]
            from = max(1, start[k])
            to   = min(fai$length[rr], end[k])
            if(to < from) next
            b0 = byte_at(rr, from)
            b1 = byte_at(rr, to)
            seek(con, where = b0, origin = "start", rw = "read")
            raw = readChar(con, nchars = b1 - b0 + 1, useBytes = TRUE)
            out[k] = gsub("[\r\n]", "", raw, useBytes = TRUE)
        }
        toupper(out)
    }
}

# The BSgenome route stays available but costs nothing to leave optional: anyone
# who has a BSgenome.Hsapiens.* genome installed already has BSgenome itself and
# GenomeInfoDb, since the genome package depends on them.
.bsgenome_fetcher <- function(genome_build){
    pkg = switch(genome_build, grch37 = "BSgenome.Hsapiens.UCSC.hg19",
                 hg38 = "BSgenome.Hsapiens.UCSC.hg38",
                 stop("unsupported genome_build: ", genome_build))
    for(need in c(pkg, "BSgenome", "GenomeInfoDb")){
        if(!requireNamespace(need, quietly = TRUE)){
            stop("No fastaPath given and ", need, " is not installed. Install it, or ",
                 "supply fastaPath (an indexed FASTA needs no Bioconductor packages).")
        }
    }
    genome = getExportedValue(pkg, pkg)
    seqnames = names(genome)
    seqlens = GenomeInfoDb::seqlengths(genome)
    use_chr = any(grepl("^chr", seqnames))
    function(chrom, start, end){
        chrom = sub("^chr", "", as.character(chrom))
        if(use_chr) chrom = paste0("chr", chrom)
        out = rep(NA_character_, length(chrom))
        known = chrom %in% seqnames
        if(any(known)){
            ch = chrom[known]
            from = pmax(1, start[known])
            to   = pmin(unname(seqlens[ch]), end[known])
            ok = to >= from
            res = rep(NA_character_, length(ch))
            if(any(ok)){
                res[ok] = as.character(BSgenome::getSeq(genome, names = ch[ok],
                                                        start = from[ok], end = to[ok]))
            }
            out[known] = res
        }
        toupper(out)
    }
}
