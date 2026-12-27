### Genomic selection support functions ###
### Wraps PREGSF90 for single-step GBLUP (ssGBLUP)


#' Validate genomic specification
#'
#' Checks the genomic argument to remlf90() and sets defaults.
#'
#' @param genomic a list with genomic parameters. See \code{\link{remlf90}}.
#' @return The validated and defaulted genomic list.
check_genomic <- function(genomic) {

  if (!is.list(genomic))
    stop("'genomic' must be a list.", call. = FALSE)

  ## An element without a name (#251), then any name that is not one of the
  ## elements of ?remlf90, matched exactly, then a name given twice: ignored,
  ## it would leave its default in place and fit another model without notice,
  ## and `$` would read a name that extends an element's (whichGx as whichG)
  ## as that element (#225).
  refuse_unnamed_elements(as.call(c(quote(list), genomic)), environment(),
                          'genomic')
  known <- c('snp_file', 'map_file', 'whichG', 'tunedG', 'AlphaBeta',
             'minfreq', 'callrate', 'callrateAnim', 'verify_parentage',
             'saveG', 'saveA22', 'saveAscii', 'save_ginverse',
             'extra_options')
  unknown <- setdiff(names(genomic), known)
  if (length(unknown))
    stop('Unknown element', if (length(unknown) > 1) 's',
         ' in the genomic component: ',
         toString(paste0("'", unknown, "'")), '.', call. = FALSE)
  dup <- unique(names(genomic)[duplicated(names(genomic))])
  if (length(dup))
    stop(if (length(dup) > 1) 'Elements ' else 'Element ',
         toString(paste0("'", dup, "'")),
         if (length(dup) > 1) ' are' else ' is',
         ' given more than once in the genomic component.', call. = FALSE)

  # snp_file is required
  if (is.null(genomic$snp_file))
    stop("'genomic$snp_file' is required.", call. = FALSE)
  if (!file.exists(genomic$snp_file))
    stop("SNP file not found: ", genomic$snp_file, call. = FALSE)

  # map_file is optional but must exist if provided
  if (!is.null(genomic$map_file) && !file.exists(genomic$map_file))
    stop("Map file not found: ", genomic$map_file, call. = FALSE)

  # G matrix method: 1 (VanRaden), 2 (Amin), 3 (Yang)
  if (is.null(genomic$whichG)) genomic$whichG <- 1L
  if (!genomic$whichG %in% 1:3)
    stop("'genomic$whichG' must be 1, 2, or 3.", call. = FALSE)

  # G matrix tuning: 0-4 or 9
  if (is.null(genomic$tunedG)) genomic$tunedG <- 2L
  if (!genomic$tunedG %in% c(0:4, 9))
    stop("'genomic$tunedG' must be 0, 1, 2, 3, 4, or 9.", call. = FALSE)

  # Blending weights
  if (is.null(genomic$AlphaBeta)) genomic$AlphaBeta <- c(0.95, 0.05)
  if (!is.numeric(genomic$AlphaBeta) || length(genomic$AlphaBeta) != 2)
    stop("'genomic$AlphaBeta' must be a numeric vector of length 2.", call. = FALSE)

  # QC thresholds
  if (is.null(genomic$minfreq)) genomic$minfreq <- 0.05
  if (is.null(genomic[['callrate']])) genomic$callrate <- 0.90
  if (is.null(genomic$callrateAnim)) genomic$callrateAnim <- 0.90

  for (param in c('minfreq', 'callrate', 'callrateAnim')) {
    val <- genomic[[param]]
    if (!is.numeric(val) || length(val) != 1 || val < 0 || val > 1)
      stop("'genomic$", param, "' must be a single number between 0 and 1.",
           call. = FALSE)
  }

  # Parentage verification: 0 (none), 1 (detect), 3 (detect+eliminate)
  if (is.null(genomic$verify_parentage)) genomic$verify_parentage <- 3L
  if (!genomic$verify_parentage %in% 0:3)
    stop("'genomic$verify_parentage' must be 0, 1, 2, or 3.", call. = FALSE)

  # Save options
  if (is.null(genomic$saveG)) genomic$saveG <- FALSE
  if (is.null(genomic$saveA22)) genomic$saveA22 <- FALSE

  # Save the plain genomic G-inverse so a later postgsf90() GWAS run can read
  # it (postGSf90 needs the G-inverse via readGInverse, not the ssGBLUP
  # correction matrix GimA22i). Opt-in, since the file is large.
  if (is.null(genomic$save_ginverse)) genomic$save_ginverse <- FALSE
  if (!is.logical(genomic$save_ginverse) || length(genomic$save_ginverse) != 1)
    stop("'genomic$save_ginverse' must be a single logical.", call. = FALSE)

  # Extra raw options (character vector)
  if (!is.null(genomic$extra_options) && !is.character(genomic$extra_options))
    stop("'genomic$extra_options' must be a character vector.", call. = FALSE)

  return(genomic)
}


#' Build PROGSF90 option lines for genomic analysis
#'
#' Converts a validated genomic specification into a character vector of
#' OPTION lines for the PROGSF90 parameter file.
#'
#' @param genomic a validated genomic list (output of check_genomic).
#' @return Character vector of option strings (without the "OPTION" prefix,
#'   which is added by write.progsf90).
build_genomic_options <- function(genomic) {

  opts <- character(0)

  # Required: SNP file (use basename since files are copied to tmpdir)
  opts <- c(opts, paste("SNP_file", basename(genomic$snp_file)))

  # Map file
  if (!is.null(genomic$map_file))
    opts <- c(opts, paste("map_file", basename(genomic$map_file)))

  # G matrix construction
  opts <- c(opts, paste("whichG", genomic$whichG))
  opts <- c(opts, paste("tunedG", genomic$tunedG))
  opts <- c(opts, paste("AlphaBeta",
                         genomic$AlphaBeta[1], genomic$AlphaBeta[2]))

  # QC thresholds
  opts <- c(opts, paste("minfreq", genomic$minfreq))
  opts <- c(opts, paste("callrate", genomic$callrate))
  opts <- c(opts, paste("callrateAnim", genomic$callrateAnim))
  opts <- c(opts, paste("verify_parentage", genomic$verify_parentage))

  # Save options
  if (isTRUE(genomic$saveG)) opts <- c(opts, "saveG")
  if (isTRUE(genomic$saveA22)) opts <- c(opts, "saveA22")
  # Save the plain G-inverse for a downstream postgsf90() GWAS run.
  if (isTRUE(genomic$save_ginverse)) opts <- c(opts, "saveGInverse")

  # Save ASCII for inspection
  if (isTRUE(genomic$saveAscii)) opts <- c(opts, "saveAscii")

  # Extra raw options passed through directly
  if (!is.null(genomic$extra_options))
    opts <- c(opts, genomic$extra_options)

  return(opts)
}


# Session cache holding one copy of each genomic input file.
#
# Returns the directory holding the cached copy of `src`, staging it there the
# first time the file is seen and re-staging it if it has changed on disk since.
#
# Keyed on the resolved source path, which is exact. Deriving the key from the
# file's own properties instead -- size and mtime, say -- is tempting because it
# needs no bookkeeping, but two files a second apart with the same name and byte
# count then share a cache entry and the wrong genotypes are served. Not a
# hypothetical: the first test written against that version hit it.
# tools::md5sum() keys exactly too, at the price of reading a multi-GB genotype
# file on every fit, which is the cost this cache exists to avoid.
#
# A changed source gets a *new* cache directory rather than an overwritten one:
# working directories staged earlier hold hard links to the old copy, and
# rewriting it in place would reach through them and alter an earlier fit's
# input. The superseded copy is left for the session to clean up.
breedR_input_cache <- function(src) {

  env <- breedR.get.breedREnv()
  if (!exists('input_cache', envir = env))
    assign('input_cache', new.env(parent = emptyenv()), envir = env)
  cache <- get('input_cache', envir = env)

  key  <- normalizePath(src, winslash = '/', mustWork = TRUE)
  fi   <- file.info(src)
  ent  <- cache[[key]]

  ## Fresh means the source has not moved on *and* the cached copy is still
  ## the one that was put there. The second half matters because the copy is
  ## hard linked into working directories: a backend that rewrote its input in
  ## place would reach back through the link, and comparing only against the
  ## source would never notice. Two stats, no reads.
  ##
  ## The copy is checked on its own mtime and not only on its size, because the
  ## rewrite that matters most is one of equal byte count: two genotype files
  ## for the same markers have the same length, and a backend rewriting fixed
  ## width records in place does not change it either. Size alone calls those
  ## fresh and serves the clobbered copy to every later fit in the session.
  ##
  ## Where mtime is coarse (FAT's two seconds) a rewrite landing in the same
  ## tick as the original copy still slips through. This is the backstop; what
  ## keeps the copy intact in the first place is that everything writing into a
  ## working directory goes through stage_input(), which unlinks before it
  ## writes.
  cached <- if (is.null(ent)) NULL else file.info(file.path(ent$dir,
                                                            basename(src)))
  fresh <- !is.null(ent) &&
    identical(ent$size, fi$size) &&
    identical(ent$mtime, fi$mtime) &&
    !is.na(cached$size) &&
    identical(cached$size, fi$size) &&
    identical(cached$mtime, ent$copy_mtime)

  if (!fresh) {
    d <- tempfile('input_', tmpdir = file.path(tempdir(), 'breedR_inputs'))
    dir.create(d, recursive = TRUE)
    dest <- file.path(d, basename(src))
    if (!file.copy(src, dest, overwrite = TRUE))
      stop("Could not stage the genomic input file: ", src, call. = FALSE)
    ## Stat the copy *after* writing it: file.copy() defaults to
    ## copy.date = FALSE, so it carries the copy time, not the source's.
    ent <- list(dir = d, size = fi$size, mtime = fi$mtime,
                copy_mtime = file.info(dest)$mtime)
    cache[[key]] <- ent
  }

  ent$dir
}


# Make `src` reachable as basename(src) from inside `dir`.
#
# The backend is given bare file names (OPTION SNP_file <name>) and runs with
# `dir` as its working directory, so the file has to be there under its own
# name. It used to be copied, which was free when every fit shared one
# directory and is not now that each fit has its own: a session of N fits kept
# N copies of the genotype file, unreclaimed until it ended.
#
# So: copy into a session cache the first time the file is seen, then hard link
# from the cache into each working directory. Cache and working directories are
# both under tempdir(), hence always on one volume, so the link succeeds where
# links exist at all; file.copy() is the fallback for filesystems without them
# (FAT, some network mounts), which is no worse than the old behaviour.
#
# The link is to the cache entry, never to the user's original, so nothing here
# can damage the file the user pointed at. It can damage the cache entry, and
# that entry is not private to one fit: every working directory staged from the
# same source holds a link to it, so a write through any one of those links
# reaches all of them at once.
#
# Hence the unlink() below, and hence this is the only way anything should put
# a file into a working directory. Copying over the destination by hand -- what
# predf90() used to do -- writes through the link and silently replaces the
# staged input of every other fit in the session.
stage_input <- function(src, dir) {

  dest <- file.path(dir, basename(src))

  ## Already where it needs to be -- the user pointed us at a file inside the
  ## working directory.
  if (normalizePath(src, mustWork = FALSE) ==
      normalizePath(dest, mustWork = FALSE))
    return(invisible(dest))

  cached <- file.path(breedR_input_cache(src), basename(src))

  ## file.link() both warns and returns FALSE when it cannot link, so the
  ## warning has to go: falling back to a copy is the designed behaviour here,
  ## not something to report.
  unlink(dest)
  if (!isTRUE(suppressWarnings(file.link(cached, dest))))
    file.copy(cached, dest, overwrite = TRUE)

  invisible(dest)
}


#' Run the full PREGSF90 genomic preprocessing pipeline
#'
#' Handles file copying, parameter file writing, PREGSF90 execution, and
#' GimA22i verification. Used internally by \code{remlf90()} and
#' \code{gibbsf90()} when \code{genomic} is specified.
#'
#' @param genomic validated genomic specification (from check_genomic).
#' @param genomic_opts character vector of genomic OPTION lines.
#' @param pf90 progsf90 object.
#' @param tmpdir working directory.
#' @param breedR.bin binary directory.
#' @param pedigree the renumbered pedigree (from the fitted genetic effect),
#'   used to derive the SNP cross-reference file. May be NULL.
#' @return List with updated \code{pf90} and \code{pregs_out}.
run_pregsf90_pipeline <- function(genomic, genomic_opts, pf90,
                                   tmpdir, breedR.bin, pedigree = NULL) {
  # Write parameter file for PREGSF90 with genomic options only
  pf90_pregs <- pf90
  pf90_pregs$parameter$options <- genomic_opts
  write.progsf90(pf90_pregs, dir = tmpdir)

  # Make the input files reachable from the working directory
  stage_input(genomic$snp_file, tmpdir)
  if (!is.null(genomic$map_file))
    stage_input(genomic$map_file, tmpdir)

  # preGSf90 needs a cross-reference file mapping each SNP-file (original)
  # animal ID to the renumbered pedigree code that breedR writes in the
  # pedigree/data files. Use a user-supplied XrefID if present, once it is
  # checked against the SNP file (and the pedigree, when there is one);
  # otherwise derive it from the pedigree's renumbering.
  xref_file <- paste0(genomic$snp_file, "_XrefID")
  if (file.exists(xref_file)) {
    check_xref_file(xref_file, genomic$snp_file, pedigree)
    stage_input(xref_file, tmpdir)
  } else if (!is.null(pedigree)) {
    write_xref_from_pedigree(genomic$snp_file, pedigree, tmpdir)
  } else {
    stop("Cannot build the genomic XrefID: no pedigree available and no ",
         "'", basename(xref_file), "' provided.", call. = FALSE)
  }

  # Check binaries
  if (!check_genomic_programs(breedR.bin, quiet = TRUE))
    stop("Genomic program binaries (preGSf90) not installed. ",
         "See ?install_genomic_programs", call. = FALSE)

  # Run PREGSF90
  pregs_out <- run_pregsf90(tmpdir, breedR.bin)
  writeLines(pregs_out, file.path(tmpdir, "pregsf90.out"))

  # Verify GimA22i
  if (!file.exists(file.path(tmpdir, "GimA22i")))
    stop("preGSf90 did not produce GimA22i. Check QC reports:\n",
         file.path(tmpdir, "pregsf90.out"), call. = FALSE)

  # Update pf90 options for downstream program. The map goes in too: it does
  # not change BLUPF90+'s solutions, but postgsf90() builds postGSf90's
  # parameter file from this one, and without a map postGSf90 places every SNP
  # on chromosome 1, position 1 (#222).
  pf90$parameter$options <- c(pf90$parameter$options,
                               paste("SNP_file", basename(genomic$snp_file)),
                               if (!is.null(genomic$map_file))
                                 paste("map_file", basename(genomic$map_file)),
                               ## preGSf90 wrote GimA22i as text: BLUPF90+
                               ## reads it as binary unless told so (#269).
                               ## gibbsf90() has it among its options already.
                               if (isTRUE(genomic$saveAscii) &&
                                   !"saveAscii" %in% pf90$parameter$options)
                                 "saveAscii",
                               "readGimA22i")

  return(list(pf90 = pf90, pregs_out = pregs_out))
}


#' Run PREGSF90 binary
#'
#' Executes the preGSf90 program in the specified directory.
#' The directory must already contain the parameter file, data, pedigree,
#' genotype file, and XrefID file.
#'
#' @param dir working directory containing all input files.
#' @param bin_path directory containing the preGSf90 binary.
#' @return Character vector of program stdout.
run_pregsf90 <- function(dir, bin_path) {

  pregs_name <- genomic_program_files(breedR.os.type())[1]
  pregs_src <- file.path(bin_path, pregs_name)

  if (!file.exists(pregs_src))
    stop("preGSf90 binary not found at: ", pregs_src,
         "\nInstall with install_genomic_programs().", call. = FALSE)

  # Copy binary to working directory to avoid DLL conflicts.
  # On Windows, the UGA genomic binaries are statically linked but will
  # pick up an incompatible libiomp5md.dll from the breedR bin directory
  # if run from there.
  pregs_bin <- file.path(dir, pregs_name)
  file.copy(pregs_src, pregs_bin, overwrite = TRUE)

  # Save and restore working directory
  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(pregs_bin)  # clean up copied binary
  })

  out <- system2(file.path(".", pregs_name), input = 'parameters',
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status'))) {
    # Save output for debugging before stopping
    writeLines(out, file.path(dir, "pregsf90.out"))
    stop("preGSf90 failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 30), collapse = "\n"),
         call. = FALSE)
  }

  return(out)
}


#' Parse PREGSF90 QC output files
#'
#' Reads the quality control reports produced by PREGSF90 and returns
#' them as a structured R list.
#'
#' @param dir directory containing PREGSF90 output files.
#' @param pedigree the pedigree of the fit, as returned by
#'   \code{get_pedigree()}, or \code{NULL}. PREGSF90 names animals by the
#'   codes of the pedigree file breedR wrote for it. When
#'   \code{build_pedigree()} recoded the pedigree, those codes are translated
#'   back so that excluded_animals and conflicts name animals by the ids given
#'   in the pedigree. Otherwise the reports are returned as written.
#' @return A list with components: freq, excluded_snp, excluded_animals,
#'   conflicts, freq_raw, n_snp_total, n_snp_passed, n_snp_excluded,
#'   n_animals_excluded. freq has a row for every SNP, with columns snp,
#'   frequency (\code{NA} for a SNP dropped by QC), exclusion_code (0 for a SNP
#'   kept, else the position of the reason in preGSf90's list: 1 Call Rate,
#'   2 MAF, 3 Monomorphic, 4 Excluded_by_user, 5 Mendelian_error, 6 HWE,
#'   7 High_Correlation, 8 Same_Position, 9 LD, 10 H2_Gene_Content_Test) and
#'   exclusion_reason (\code{"passed"} for a SNP kept, else the reason as
#'   preGSf90 names it). A reason not in that list (e.g. from a later
#'   preGSf90) is kept as written, with exclusion_code \code{NA}, and the SNP
#'   is still counted as dropped. excluded_snp holds the rows of the SNPs
#'   dropped, and is \code{NULL} when none was. The frequencies before QC are
#'   in freq_raw.
parse_pregsf90_qc <- function(dir, pedigree = NULL) {

  result <- list()

  ## element k is the user's id of the animal coded k; NULL when the codes
  ## already are the user's ids
  lab <- if (!is.null(attr(pedigree, 'map'))) pedigree_labels(pedigree)

  # Allele frequencies after QC. preGSf90 writes a row for every SNP: its index
  # and frequency, then, on the row of a SNP that QC dropped only, the reason
  # by name ("Call Rate", "MAF", "Mendelian_error", ...). So rows have two,
  # three or four fields, and read.table() cannot read them (#270). The code of
  # a reason is its position in preGSf90's own list of reasons; a row giving
  # the code instead of the name (the layout of the preGSf90 documentation) is
  # read as such.
  freq_file <- file.path(dir, "freqdata.count.after.clean")
  if (file.exists(freq_file)) {
    snp_exclusion_reasons <- c("Call Rate", "MAF", "Monomorphic",
                               "Excluded_by_user", "Mendelian_error", "HWE",
                               "High_Correlation", "Same_Position", "LD",
                               "H2_Gene_Content_Test")
    lines <- trimws(readLines(freq_file))
    lines <- lines[nzchar(lines)]
    fields <- regmatches(lines, regexec("^(\\S+)\\s+(\\S+)\\s*(.*)$", lines))
    field <- function(k) vapply(fields, `[`, "", k + 1L)

    reason <- field(3L)
    code <- match(reason, snp_exclusion_reasons)
    code[reason == ""] <- 0L
    is_code <- grepl("^[0-9]+$", reason)
    code[is_code] <- as.integer(reason[is_code])
    label <- c("passed", snp_exclusion_reasons)[code[is_code] + 1L]
    reason[is_code] <- ifelse(is.na(label), reason[is_code], label)
    reason[reason == ""] <- "passed"

    freq <- data.frame(snp = as.integer(field(1L)),
                       frequency = as.numeric(field(2L)),
                       exclusion_code = code,
                       exclusion_reason = reason,
                       stringsAsFactors = FALSE)
    # preGSf90 writes 0 as the frequency of most dropped SNPs; none was used
    dropped <- freq$exclusion_reason != "passed"
    freq$frequency[dropped] <- NA_real_
    if (any(dropped)) result$excluded_snp <- freq[dropped, ]
    result$freq <- freq
  }

  # Animals excluded by call rate
  callrate_file <- file.path(dir, "Gen_call_rate")
  if (file.exists(callrate_file) && file.info(callrate_file)$size > 0) {
    result$excluded_animals <- utils::read.table(callrate_file)
    ## the animal's code is the field before the call rate, which is last
    if (!is.null(lab)) {
      k <- ncol(result$excluded_animals) - 1L
      result$excluded_animals[[k]] <-
        as.integer(lab[result$excluded_animals[[k]]])
    }
  }

  # Mendelian conflicts
  conflict_file <- file.path(dir, "Gen_conflicts")
  if (file.exists(conflict_file) && file.info(conflict_file)$size > 0) {
    result$conflicts <- readLines(conflict_file)
    if (!is.null(lab))
      result$conflicts <- translate_qc_conflicts(result$conflicts, lab)
  }

  # Raw allele frequencies (before QC)
  raw_freq_file <- file.path(dir, "freqdata.count")
  if (file.exists(raw_freq_file)) {
    result$freq_raw <- utils::read.table(raw_freq_file)
    names(result$freq_raw) <- c("snp", "frequency")
  }

  # Summary statistics. freqdata.count.after.clean lists every SNP, those QC
  # dropped included; freqdata.count is the raw set.
  n_raw  <- if (!is.null(result$freq_raw)) nrow(result$freq_raw) else NULL
  n_pass <- if (!is.null(result$freq))
    sum(result$freq$exclusion_reason == "passed") else NULL

  result$n_snp_total <- if (!is.null(n_raw)) n_raw
    else if (!is.null(result$freq)) nrow(result$freq) else NA
  result$n_snp_passed <- if (!is.null(n_pass)) n_pass else NA
  result$n_snp_excluded <- if (!is.null(result$excluded_snp))
      nrow(result$excluded_snp)
    else if (!is.null(n_raw) && !is.null(n_pass)) n_raw - n_pass
    else 0L
  result$n_animals_excluded <- if (!is.null(result$excluded_animals))
    nrow(result$excluded_animals) else 0L

  return(result)
}

## Rewrite the pedigree codes in the lines of preGSf90's Gen_conflicts report
## with the ids lab gives them (element k = id of code k). These are the
## progeny and parent of each "Animal - Sire|Dam Conflict" line, and the second
## column (Renf90_Id) of the table after its header; the first column there is
## the row of the SNP file and is left alone, as is every line of another form.
## Each id is right-justified in the width its code took, with at least one
## blank before it.
translate_qc_conflicts <- function(lines, lab) {

  field <- function(blank, code) {
    id <- lab[as.integer(code)]
    width <- nchar(blank) + nchar(code)
    if (nchar(id) < width) formatC(id, width = width) else paste0(' ', id)
  }

  pair <- '^(\\s*Animal - (Sire|Dam) Conflict)(\\s+)([0-9]+)(\\s+)([0-9]+)(\\s.*)$'
  for (i in grep(pair, lines)) {
    g <- regmatches(lines[i], regexec(pair, lines[i]))[[1]]
    lines[i] <- paste0(g[2], field(g[4], g[5]), field(g[6], g[7]), g[8])
  }

  header <- grep('Renf90_Id', lines, fixed = TRUE)
  if (length(header)) {
    row <- '^(\\s*[0-9]+)(\\s+)([0-9]+)((\\s+[0-9]+){6}\\s*)$'
    after <- seq_along(lines)[-seq_len(header[1])]
    for (i in after[grepl(row, lines[after])]) {
      g <- regmatches(lines[i], regexec(row, lines[i]))[[1]]
      lines[i] <- paste0(g[2], field(g[3], g[4]), g[5])
    }
  }

  lines
}


#' Format and write genotype data for BLUPF90
#'
#' Converts a genotype matrix from R into the fixed-width format required
#' by BLUPF90 programs (PREGSF90, BLUPF90+, RENUMF90). The format has two
#' fields per line: a right-justified animal ID and a concatenated genotype
#' string, with the genotype string starting at the same column on every line.
#'
#' Supports both integer genotypes (0/1/2 with 5 = missing) and fractional
#' genotypes from imputation (e.g., 0.50, 1.12). Fractional genotypes are
#' formatted with two decimal places and no separators (e.g., "0.501.120.25").
#'
#' @param geno numeric matrix. Rows = animals, columns = SNPs.
#'   For integer genotypes: values 0, 1, 2, or 5 (missing).
#'   For fractional genotypes: real values, typically from imputation.
#' @param ids character or integer vector. Animal IDs matching the pedigree.
#'   Must have the same length as \code{nrow(geno)}.
#' @param file character. Output file path.
#' @param fractional logical. If TRUE, write genotypes as real values with
#'   two decimal places (e.g., "1.000.502.00"). If FALSE (default), write
#'   as single digits (e.g., "10520").
#' @param missing_value integer. Code for missing genotypes (default 5).
#'   Only used when \code{fractional = FALSE}.
#'
#' @details
#' BLUPF90 requires that:
#' \enumerate{
#'   \item Fields are separated by at least one space
#'   \item The genotype string starts at the same column on every line
#'   \item For integer genotypes: single digits 0, 1, 2, 5 concatenated
#'   \item For fractional genotypes: values with exactly 2 decimal places,
#'     concatenated without separators
#' }
#'
#' @examples
#' \dontrun{
#' # Integer genotypes (SNP chip data)
#' geno <- matrix(c(0,1,2,1,0,2), nrow = 2)
#' write_snp_file(geno, ids = c("animal1", "animal2"), file = "snp.txt")
#' # Produces:
#' # animal1 012
#' # animal2 102
#'
#' # Fractional genotypes (imputed data)
#' geno_imp <- matrix(c(0.5, 1.12, 0.25, 1.5, 2.0, 0.0), nrow = 2)
#' write_snp_file(geno_imp, c("A1", "A2"), "snp_imp.txt", fractional = TRUE)
#' # Produces:
#' # A1 0.501.120.25
#' # A2 1.502.000.00
#' }
#' @export
write_snp_file <- function(geno, ids, file,
                            fractional = FALSE,
                            missing_value = 5L) {

  if (!is.matrix(geno)) geno <- as.matrix(geno)
  if (nrow(geno) != length(ids))
    stop("Number of rows in 'geno' (", nrow(geno),
         ") must match length of 'ids' (", length(ids), ").",
         call. = FALSE)

  ids_char <- as.character(ids)
  if (is.double(ids)) {
    # A whole-number double prints in scientific notation when that is
    # shorter (100000 -> "1e+05"), and write_xref_from_pedigree() then
    # cannot match it against the pedigree integer labels. Same quirk #43
    # fixed for pedigree codes (R/pedigree.R). Leave non-whole numbers and
    # ids beyond the integer range untouched rather than truncating or
    # NA-ing them silently.
    whole <- is.finite(ids) & ids == trunc(ids) & abs(ids) <= .Machine$integer.max
    ids_char[whole] <- as.character(as.integer(ids[whole]))
  }

  if (fractional) {
    # Fractional format: each value as X.XX (exactly 4 chars), no separators
    # e.g., 0.501.120.252.001.00
    # The reader parses this as fixed 4-char fields, so anything that does not
    # format to 4 characters (NA -> "NA", negatives, values >= 10) would corrupt
    # the layout silently. Reject those inputs rather than write an unparseable
    # file. (A dedicated missing-value convention is pending binary verification.)
    if (anyNA(geno))
      stop("Fractional SNP format does not support missing (NA) genotypes.",
           call. = FALSE)
    geno_strings <- apply(geno, 1, function(row) {
      tok <- sprintf("%.2f", row)
      bad <- which(nchar(tok) != 4L)
      if (length(bad))
        stop("Fractional genotype values must format to exactly 4 characters ",
             "(0.00-9.99); got '", tok[bad[1]], "'.", call. = FALSE)
      paste(tok, collapse = "")
    })
  } else {
    # Integer format: single digit per SNP, concatenated
    # Replace NA with missing_value
    geno[is.na(geno)] <- missing_value
    geno_int <- matrix(as.integer(geno), nrow = nrow(geno))
    # Validate values
    valid <- c(0L, 1L, 2L, as.integer(missing_value))
    if (!all(geno_int %in% valid))
      warning("Genotype matrix contains values other than 0, 1, 2, ",
              missing_value, ". These will be written as-is.", call. = FALSE)
    geno_strings <- apply(geno_int, 1, paste, collapse = "")
  }

  # Right-justify IDs so genotypes start at a fixed column.
  # The ID field width is max(ID length) + 1 to ensure at least one
  # leading space even for the longest ID.
  id_width <- max(nchar(ids_char)) + 1L
  lines <- sprintf(paste0("%", id_width, "s %s"), ids_char, geno_strings)

  writeLines(lines, con = file)
  invisible(file)
}


#' Read a BLUPF90-format genotype file into R
#'
#' Reads a genotype file in BLUPF90 fixed-width format and returns the
#' IDs and genotype matrix as R objects.
#'
#' @param file character. Path to the genotype file.
#' @param fractional logical. If TRUE, parse genotypes as real values
#'   (4 chars each: X.XX). If FALSE (default), parse as single-digit integers.
#' @return A list with:
#'   \describe{
#'     \item{ids}{character vector of animal IDs}
#'     \item{geno}{numeric matrix of genotypes (rows = animals, cols = SNPs)}
#'   }
#' @export
read_snp_file <- function(file, fractional = FALSE) {
  raw <- readLines(file)
  raw <- raw[nchar(trimws(raw)) > 0]  # skip empty lines

  ids <- character(length(raw))
  geno_strings <- character(length(raw))

  for (i in seq_along(raw)) {
    parts <- strsplit(trimws(raw[i]), "\\s+", perl = TRUE)[[1]]
    ids[i] <- parts[1]
    geno_strings[i] <- paste(parts[-1], collapse = "")
  }

  # All genotype rows must share the same length, otherwise the fixed-width
  # parsing below would silently return a mis-shaped matrix.
  widths <- nchar(geno_strings)
  if (length(unique(widths)) != 1L)
    stop("Genotype rows have inconsistent lengths (", min(widths), "-",
         max(widths), " chars); cannot parse SNP file.", call. = FALSE)

  if (fractional) {
    # Each value is 4 chars (X.XX)
    if (widths[1] %% 4L != 0L)
      stop("Fractional SNP line length (", widths[1],
           ") is not a multiple of 4.", call. = FALSE)
    n_snp <- widths[1] / 4L
    geno <- matrix(NA_real_, nrow = length(ids), ncol = n_snp)
    for (i in seq_along(geno_strings)) {
      chars <- geno_strings[i]
      vals <- vapply(seq_len(n_snp), function(j) {
        as.numeric(substr(chars, (j - 1) * 4 + 1, j * 4))
      }, numeric(1))
      geno[i, ] <- vals
    }
  } else {
    # Each value is 1 char (single digit)
    n_snp <- nchar(geno_strings[1])
    geno <- matrix(NA_integer_, nrow = length(ids), ncol = n_snp)
    for (i in seq_along(geno_strings)) {
      geno[i, ] <- as.integer(strsplit(geno_strings[i], "")[[1]])
    }
  }

  return(list(ids = ids, geno = geno))
}


#' Write cross-reference ID file for PREGSF90
#'
#' Creates the XrefID file that maps renumbered pedigree IDs to original IDs.
#'
#' @param renumbered_ids integer vector. Renumbered IDs (from build_pedigree).
#' @param original_ids character or integer vector. Original animal IDs.
#' @param snp_file character. Path to the SNP genotype file. The XrefID file
#'   will be named \code{<snp_file>_XrefID}.
write_xref_file <- function(renumbered_ids, original_ids, snp_file) {
  xref <- data.frame(renumbered = renumbered_ids, original = original_ids)
  utils::write.table(xref, file = paste0(snp_file, "_XrefID"),
                      row.names = FALSE, col.names = FALSE, quote = FALSE)
}


## Derive the preGSf90 XrefID from breedR's pedigree renumbering and write it
## into the working directory next to the copied SNP file. Each SNP-file row's
## (original) animal id is mapped to its renumbered code (its position in the
## pedigree). A recoded pedigree's labels are the new codes, so they are
## translated back to the original ones through attr(pedigree, 'map') first.
## Errors if a genotyped animal is absent from the pedigree.
write_xref_from_pedigree <- function(snp_file, pedigree, tmpdir) {
  snp_ids <- snp_file_ids(snp_file)
  renum <- xref_codes(snp_ids, pedigree)

  utils::write.table(
    data.frame(renum, snp_ids),
    file = file.path(tmpdir, paste0(basename(snp_file), "_XrefID")),
    row.names = FALSE, col.names = FALSE, quote = FALSE)
}

## The animal id of each non-blank SNP-file row (its first field), as text and
## in file order.
snp_file_ids <- function(snp_file) {
  raw <- readLines(snp_file)
  raw <- raw[nchar(trimws(raw)) > 0]
  vapply(strsplit(trimws(raw), "[[:space:]]+"), `[`, "", 1L)
}

## The code breedR writes in the pedigree and data files for each of the
## (original) ids `snp_ids`: its position in the pedigree. Errors if an id is
## absent from the pedigree.
xref_codes <- function(snp_ids, pedigree) {
  labels <- as.character(pedigree@label)
  if (!is.null(map <- attr(pedigree, 'map')))
    labels <- as.character(match(as.integer(pedigree@label), map))
  renum <- match(snp_ids, labels)
  if (anyNA(renum))
    stop("Genotyped animals not found in the pedigree: ",
         paste(utils::head(snp_ids[is.na(renum)], 10L), collapse = ", "),
         if (sum(is.na(renum)) > 10L) ", ..." else "", call. = FALSE)
  renum
}

## Check a user-supplied XrefID before it is handed to preGSf90, which pairs
## its row i with SNP-file row i and takes the animal's code from column 1
## without reading column 2. Each non-blank row must name the animal of the
## same SNP-file row in column 2. When the pedigree is known and the SNP ids
## are its ids, column 1 must be breedR's code for that animal -- i.e. the
## file must be what write_xref_from_pedigree() writes. When none of the SNP
## ids is a pedigree id (lab or sample ids), only the XrefID says which animal
## each row is, so its codes need only be codes of the pedigree. When some are
## and some are not, which animal a row is cannot be told, and the file is
## refused. Without a pedigree the codes cannot be checked. Stops at the first
## row that disagrees.
check_xref_file <- function(xref_file, snp_file, pedigree = NULL) {
  nm <- basename(xref_file)
  snp_ids <- snp_file_ids(snp_file)
  in_ped <- if (is.null(pedigree)) logical(0) else
    snp_ids %in% pedigree_labels(pedigree)
  ## Lab ids that all happen to be pedigree ids look like pedigree ids, and
  ## deleting the XrefID would then put their genotypes on those animals.
  rename <- " If it uses other ids, rename them so that none is also a pedigree id."
  hint <- if (length(in_ped) && all(in_ped))
    paste0(" If the genotype file names animals by their pedigree ids, delete '",
           nm, "' to let breedR derive it.", rename) else ""
  raw <- readLines(xref_file)
  raw <- raw[nchar(trimws(raw)) > 0]

  if (length(raw) != length(snp_ids))
    stop("'", nm, "' has ", length(raw), " rows and the genotype file ",
         length(snp_ids), ": preGSf90 pairs their rows by position.", hint,
         call. = FALSE)

  fields <- strsplit(trimws(raw), "[[:space:]]+")
  if (length(bad <- which(lengths(fields) < 2L)))
    stop("Row ", bad[1], " of '", nm, "' has fewer than two fields.", hint,
         call. = FALSE)

  col1 <- vapply(fields, `[`, "", 1L)
  col2 <- vapply(fields, `[`, "", 2L)
  if (length(bad <- which(col2 != snp_ids)))
    stop("Row ", bad[1], " of '", nm, "' is for animal '", col2[bad[1]],
         "', but row ", bad[1], " of the genotype file is animal '",
         snp_ids[bad[1]], "': preGSf90 pairs their rows by position.", hint,
         call. = FALSE)

  if (is.null(pedigree)) return(invisible(TRUE))

  ## codes are whole numbers; as.integer() alone would take "3.7" as 3
  got <- suppressWarnings(as.integer(ifelse(grepl("^[0-9]+$", col1), col1, NA)))
  if (all(in_ped)) {
    code <- xref_codes(snp_ids, pedigree)
    if (length(bad <- which(is.na(got) | got != code)))
      stop("Row ", bad[1], " of '", nm, "' codes animal '", snp_ids[bad[1]],
           "' as ", col1[bad[1]], ", but breedR codes it ", code[bad[1]],
           " in the pedigree.", hint, call. = FALSE)
  } else if (any(in_ped)) {
    out <- which(!in_ped)[1]
    ped <- which(in_ped)[1]
    stop("In the genotype file, animal '", snp_ids[out], "' in row ", out,
         " is not in the pedigree but animal '", snp_ids[ped], "' in row ",
         ped, " is, so breedR cannot tell whether it names animals by their ",
         "pedigree ids. If it does, add the missing animals to the pedigree.",
         rename, call. = FALSE)
  } else {
    n <- length(pedigree@label)
    if (length(bad <- which(is.na(got) | got < 1L | got > n)))
      stop("Row ", bad[1], " of '", nm, "' codes animal '", snp_ids[bad[1]],
           "' as ", col1[bad[1]], ", but the pedigree codes its animals 1 to ",
           n, ".", call. = FALSE)
  }
  invisible(TRUE)
}


### PostGSF90 — Genome-wide association study ###

#' Run PostGSF90 for GWAS analysis
#'
#' Back-solves the genomic breeding values into SNP effects and runs a
#' genome-wide association analysis on a fitted single-step model. Must be
#' called in the same R session as the \code{\link{remlf90}} call that produced
#' the model, since it reads that fit's working directory
#' (\code{model$reml$dir}), which lives under \code{tempdir()}. A model loaded
#' from a saved file has no such directory and must be refitted first; it is an
#' error rather than a search of the session's temporary files.
#'
#' The model must have been fitted with \code{save_ginverse = TRUE} in its
#' \code{genomic} list; postGSf90 reads the saved genomic G-inverse. For
#' chromosome/position information in the Manhattan output, supply a
#' \code{map_file} at fit time.
#'
#' @param model a fitted \code{remlf90} object fitted with
#'   \code{genomic = list(..., save_ginverse = TRUE)}.
#' @param windows_variance integer. Number of adjacent SNPs per window for
#'   computing variance explained. If NULL (default), not computed.
#' @param windows_variance_mbp numeric. Window size in megabases. If NULL
#'   (default), not computed.
#' @param windows_variance_type integer. 1 = moving windows (default),
#'   2 = exclusive (non-overlapping) windows.
#' @param which_weight integer or character. SNP weighting method for
#'   weighted ssGBLUP: 1 = y^2*2p(1-p), 2 = y^2, 4 or "nonlinearA" =
#'   VanRaden (2009). If NULL (default), not computed.
#' @param manhattan_plot logical. Generate Manhattan plot data (default TRUE).
#' @param snp_p_value logical. Compute p-values (default FALSE). See Details.
#' @param postgs_trt_eff integer vector of length 2, c(trait, effect), numbered
#'   as in the fit's parameter file: restrict the SNP effects to that trait and
#'   effect. Only the genetic effect has SNP effects (for a competition model,
#'   its direct and its competition effect), for every trait; any other pair is
#'   an error. If NULL (default), all of them.
#' @param extra_options character vector. Additional OPTION lines passed
#'   directly to PostGSF90.
#' @param snp_var logical. Write the prediction error (co)variances of the SNP
#'   effects, which \code{\link{predf90}} needs to compute reliabilities with
#'   \code{acc = TRUE} (default FALSE). See Details.
#'
#' @details
#' P-values (\code{snp_p_value}) and SNP prediction error variances
#' (\code{snp_var}) are computed from the inverse of the mixed model
#' equations. BLUPF90+ computes it only when solving at fixed variances, not
#' while estimating them, so for either option \code{postgsf90()} first re-solves
#' the model with BLUPF90+ at the REML estimates of \code{model} (OPTION method
#' BLUP with OPTION snp_p_value). This inverts the full mixed model equations,
#' which takes a lot of memory and time for large models. The same applies when
#' \code{snp_p_value} or \code{snp_var} is given through
#' \code{extra_options}. Do not put \code{snp_p_value} in the
#' \code{progsf90.options} of \code{\link{remlf90}}: BLUPF90+ refuses it in a
#' REML fit.
#'
#' The fit must have converged, and the options are not available for a
#' model with heterogeneous residual variances (\code{\link{hetres_options}}).
#' The SNP effects themselves do not depend on the variances and are the same
#' with or without these options.
#'
#' @return A list with components:
#'   \describe{
#'     \item{snp_sol}{data.frame of SNP solutions, weights, and variance: a row
#'       per SNP, for each trait and effect, in the order of the SNP columns of
#'       the genotype file. Its last two columns name the SNP: \code{snp_col},
#'       its column in the genotype file (the SNP that \code{model$genomic$freq}
#'       and \code{excluded_snp} call \code{snp}), and \code{snp_id}, its SNP_ID
#'       in the map postGSf90 read (the fit's \code{map_file}, or one given in
#'       \code{extra_options}), as \code{windows} names SNPs; NA without a map.
#'       \code{snp} is postGSf90's number for the SNP: its place in the map
#'       sorted by chromosome, position and SNP_ID, which is the genotype column
#'       only for a map in that order. Join tables on \code{snp_col}.}
#'     \item{manhattan}{data.frame of Manhattan plot data (trait, effect,
#'       snp_effect, snp, chr, pos, snp_col, snp_id), named as in snp_sol}
#'     \item{pvalues}{data.frame of p-values (trait, effect, neg_log10_pval,
#'       snp, chr, pos, snp_col, snp_id), if snp_p_value = TRUE}
#'     \item{windows}{data.frame of variance explained by windows (if
#'       windows_variance or windows_variance_mbp is set). Its start_snp and
#'       end_snp name the first and last SNP of a window by the map's SNP_ID
#'       (snp_id), and by number without a map.}
#'     \item{window_segments}{data.frame of the windows used (label,
#'       window_size, start_snp, end_snp, window_id, start_pos, end_pos), if
#'       windows_variance or windows_variance_mbp is set. start_snp and
#'       end_snp number SNPs as snp_sol$snp does: the window holds the SNPs
#'       whose snp is from start_snp to end_snp, and snp_sol gives their
#'       snp_col.}
#'     \item{snp_variance}{data.frame of per-SNP variance by chromosome
#'       (trait, effect, variance, snp, chr, pos, snp_col, snp_id), if
#'       windows_variance or windows_variance_mbp is set}
#'     \item{output}{character vector of PostGSF90 stdout}
#'     \item{dir}{the working directory the SNP effects were written to. Pass
#'       it to \code{\link{predf90}} as its \code{dir}.}
#'   }
#' @export
postgsf90 <- function(model,
                      windows_variance = NULL,
                      windows_variance_mbp = NULL,
                      windows_variance_type = 1L,
                      which_weight = NULL,
                      manhattan_plot = TRUE,
                      snp_p_value = FALSE,
                      postgs_trt_eff = NULL,
                      extra_options = NULL,
                      snp_var = FALSE) {

  if (!inherits(model, 'remlf90'))
    stop("'model' must be a fitted remlf90 object.", call. = FALSE)
  if (is.null(model$genomic))
    stop("'model' must have been fitted with genomic = list(...).",
         call. = FALSE)

  # postGSf90 back-solves SNP effects from the plain genomic G-inverse, which is
  # only written when the fit was run with save_ginverse = TRUE. Without it the
  # working directory has no G-inverse to read.
  if (!isTRUE(model$genomic$save_ginverse))
    stop("This model was not fitted for GWAS. Refit with ",
         "genomic = list(..., save_ginverse = TRUE) before calling postgsf90().",
         call. = FALSE)

  ## P-values and SNP prediction error variances need the inverse of the
  ## mixed model equations at the REML estimates (see Details). Refuse the
  ## models that have none to fix the variances at before looking any further.
  snp_pec <- isTRUE(snp_p_value) || isTRUE(snp_var) ||
    any(grepl("^\\s*(OPTION\\s+)?snp_(p_value|var)\\b", extra_options,
              ignore.case = TRUE))
  if (snp_pec) check_snp_pec_model(model)

  ## Read the working directory of *this* model rather than the session's.
  ## Falling back to tempdir() was the old behaviour and could only mislead:
  ## bare tempdir() holds no solutions of anyone's, so the fit would be
  ## reported missing from a directory it was never in.
  ##
  ## The two ways this can go wrong are worth keeping apart, because they are
  ## not the same mistake. A local fit always records the directory, so a
  ## missing one means the object never had it: an older version of the
  ## package, or a job recovered through breedR.qget(), which rebuilds the
  ## object by calling parse_results() directly and so never passes through
  ## the assignment in remlf90(). Saving and reloading an object, by contrast,
  ## *keeps* the field -- what it loses is the directory it names, so a reload
  ## falls to the check below and is told which path went missing.
  tmpdir <- model$reml$dir
  if (is.null(tmpdir))
    stop("This model has no recorded working directory. It was fitted by an ",
         "earlier version of breedR, or recovered from a submitted job.\n",
         "  Refit it in this session before calling postgsf90().",
         call. = FALSE)

  if (!file.exists(file.path(tmpdir, "solutions")))
    stop("Solutions file not found in ", tmpdir, ". ",
         "That directory belonged to the session the model was fitted in, ",
         "and went away with it.\n",
         "  postgsf90() must be run in the same R session as remlf90().",
         call. = FALSE)

  ## A pair that names no trait and effect with SNP effects is refused before
  ## anything runs or is removed: postGSf90 would write an empty snp_sol, and a
  ## snp_pred from which predf90 gives every animal a DGV of 0 (#274).
  if (!is.null(postgs_trt_eff))
    check_postgs_trt_eff(postgs_trt_eff,
                         readLines(file.path(tmpdir, "parameters")))

  # Build PostGSF90 OPTION lines
  postgs_opts <- build_postgsf90_options(
    windows_variance, windows_variance_mbp, windows_variance_type,
    which_weight, manhattan_plot, snp_p_value, postgs_trt_eff,
    extra_options, snp_var
  )

  bin_path <- breedR.getOption('breedR.bin')
  if (!check_genomic_programs(bin_path, quiet = TRUE))
    stop("Genomic program binaries (postGSf90) not installed. ",
         "See ?install_genomic_programs", call. = FALSE)

  ## Outputs of an earlier call on this model. parse_postgsf90() reads every
  ## output file that exists after the run, predf90() reads snp_pred and
  ## snp_var_*, and a stale xx_ija would hide a BLUP pass that failed, so all of
  ## them go before the run and what is returned can only be this run's.
  ## postGSf90 can stop without an "ERROR:" line and without writing anything
  ## (which_weight = 99, a chrinfo file that does not exist); the snp_sol check
  ## after the run then catches it rather than returning an earlier call's
  ## results (#237). A function, because the snp_var_* files are listed again
  ## when a run that wrote no SNP solutions is refused below (#274).
  postgs_outputs <- function()
    c(file.path(tmpdir, c("snp_sol", "chrsnp", "snp_pred", "chrsnp_pval",
                          "xx_ija", "windows_variance", "windows_segments",
                          "chrsnpvar")),
      list.files(tmpdir, "^snp_var_", full.names = TRUE))
  unlink(postgs_outputs())

  par_lines <- readLines(file.path(tmpdir, "parameters"))

  ## The fit's parameter file holds the starting variances. The SNP effects do
  ## not depend on them, but the p-values and prediction error variances do, so
  ## both the BLUP pass and postGSf90 get the REML estimates.
  if (snp_pec) {
    par_lines <- set_parfile_variances(
      par_lines, reml_final_variances(model$reml$output))
    run_snp_pec_pass(tmpdir, par_lines)
  }

  new_par <- postgs_parameters(par_lines, postgs_opts)
  ## Write it beside the fit's parameter file rather than over it. That file is
  ## part of what the model object now advertises through res$reml$dir, and
  ## rewriting it in place both destroyed it and made a second postgsf90() on
  ## the same model wrong -- the options dropped by postgs_parameters() do not
  ## include readGInverse or the GWAS options, so they accumulated on every
  ## call.
  postgs_par <- "parameters_postgs"
  writeLines(new_par, file.path(tmpdir, postgs_par))

  # postGSf90 reads external inbreeding coefficients (renf90.inb) when a
  # pedigree is present. breedR's ssGBLUP fit does not track inbreeding (A22 is
  # built with F = 0 via readGimA22i), so write a matching zero-inbreeding file
  # for the pedigree animals; otherwise postGSf90 aborts ("inbreeding file not
  # found").
  ped_file <- file.path(tmpdir, "pedigree_genetic")
  if (file.exists(ped_file)) {
    n_anim <- length(readLines(ped_file))
    utils::write.table(
      data.frame(id = seq_len(n_anim), f = 0),
      file.path(tmpdir, "renf90.inb"),
      row.names = FALSE, col.names = FALSE, quote = FALSE)
  }

  # Run PostGSF90
  postgs_out <- run_postgsf90(tmpdir, bin_path, par_name = postgs_par)
  writeLines(postgs_out, file.path(tmpdir, "postgsf90.out"))

  # postGSf90 can exit 0 (or write a stub snp_sol) while its log reports an
  # error, so verify the run actually succeeded rather than returning a
  # garbled/empty result.
  # "ERROR:" matches the Fortran fatal-error convention without false-matching
  # benign output like "number of errors = 0" or "standard error".
  snp_sol_file <- file.path(tmpdir, "snp_sol")
  if (any(grepl("ERROR:", postgs_out)) ||
      !file.exists(snp_sol_file) ||
      file.info(snp_sol_file)$size == 0)
    stop("postGSf90 failed to produce valid SNP solutions. Check the log:\n",
         file.path(tmpdir, "postgsf90.out"), call. = FALSE)

  ## postGSf90 1.89 writes the header of snp_sol and no SNP, and exits
  ## cleanly, when OPTION postgs_trt_eff names no trait and effect with SNP
  ## effects -- as one in extra_options can (#274). Its snp_pred then holds no
  ## SNP effects, and predf90 would give every animal a DGV of 0, so this
  ## run's outputs go.
  if (sum(nzchar(trimws(readLines(snp_sol_file)))) < 2L) {
    unlink(postgs_outputs())
    stop("postGSf90 wrote no SNP solutions. A postgs_trt_eff that names no ",
         "trait and genetic effect of the model does this. Check the log:\n",
         file.path(tmpdir, "postgsf90.out"), call. = FALSE)
  }

  # Parse output files
  result <- parse_postgsf90(tmpdir, postgs_map_file(new_par, tmpdir))
  result$output <- postgs_out
  ## Where the SNP effects landed, so predf90() can be pointed at them without
  ## guessing at the session's tempdir().
  result$dir <- tmpdir

  return(result)
}


## Rebuild the fit's parameter lines for GWAS. postGSf90 reads the plain
## G-inverse (readGInverse) that the fit saved via saveGInverse; it does NOT use
## the blupf90+ ssGBLUP option readGimA22i (that is the G-inverse minus
## A22-inverse correction, a different matrix). Keep SNP_file and map_file (the
## key postGSf90 1.89 reads the map from; without a map_file it refuses the
## deprecated chrinfo and stops), drop the REML-solver options and readGimA22i,
## then add the G-inverse read option and the GWAS options (`postgs_opts`,
## without the OPTION prefix).
##
## A map_file among `postgs_opts` replaces the fit's: postGSf90 reads the first
## OPTION map_file and ignores later ones, and the fit's would come first. A
## chrinfo there replaces it too, so that postGSf90 never places the SNPs by a
## map other than the one the user named (1.89 refuses chrinfo and stops).
##
## 'missing' goes too: postGSf90 rejects the key, and progsf90() adds it to any
## fit whose response spans 0 (#121). postGSf90 never uses the observations,
## so it does not need to know which ones are missing. The BLUP pass, which
## does, keeps it (blup_snp_parameters()).
postgs_parameters <- function(par, postgs_opts) {
  drop <- paste0("^OPTION (sol se|method|EM-REML|se_covar_function|",
                 "maxrounds|conv_crit|tol|set_eig|use_yams|readGimA22i|missing)\\b")
  kept <- par[!grepl(drop, par)]
  if (any(grepl("^\\s*(map_file|chrinfo)\\b", postgs_opts)))
    kept <- kept[!grepl("^OPTION map_file\\b", kept)]
  c(kept, "OPTION readGInverse", paste("OPTION", postgs_opts))
}


## The trait and effect pairs postGSf90 writes SNP effects for, as the
## "trait effect" text of OPTION postgs_trt_eff: every trait of the fit, and
## each effect of its add_animal random group -- the effect postGSf90 builds H
## for, and for a competition model both the direct and the competition effect
## (#274). Read from the fit's parameter file, as write.progsf90() writes it
## (RANDOM_GROUP, its effects, RANDOM_TYPE, its type) and as
## postgs_parameters() hands it on to postGSf90.
postgs_trait_effects <- function(par) {
  nt <- suppressWarnings(as.integer(par[match("NUMBER_OF_TRAITS", par) + 1L]))
  grp <- which(par == "RANDOM_GROUP")
  grp <- grp[par[grp + 2L] %in% "RANDOM_TYPE" &
               trimws(par[grp + 3L]) %in% "add_animal"]
  eff <- suppressWarnings(as.integer(
    unlist(strsplit(trimws(par[grp + 1L]), "[[:space:]]+"))))
  if (is.na(nt) || !length(eff) || anyNA(eff)) return(character(0))
  as.vector(outer(seq_len(nt), eff, paste))
}

## Refuse a postgs_trt_eff that names no trait and effect with SNP effects.
## Compared as the text build_postgsf90_options() writes, so that what passes
## is what postGSf90 reads.
check_postgs_trt_eff <- function(postgs_trt_eff, par) {
  valid <- postgs_trait_effects(par)
  given <- paste(postgs_trt_eff, collapse = " ")
  if (length(postgs_trt_eff) == 2L && !anyNA(postgs_trt_eff) &&
      given %in% valid)
    return(invisible(TRUE))
  as_c <- function(x) paste0("c(", gsub(" ", ", ", x), ")")
  stop("'postgs_trt_eff' = ", as_c(given), " names no trait and effect with ",
       "SNP effects in this model. ",
       if (length(valid))
         paste0("They are those of its genetic effect, as c(trait, effect): ",
                paste(as_c(valid), collapse = ", "), ".")
       else "The parameter file of the fit names no genetic effect.",
       call. = FALSE)
}


## Build OPTION lines for PostGSF90
build_postgsf90_options <- function(windows_variance, windows_variance_mbp,
                                     windows_variance_type, which_weight,
                                     manhattan_plot, snp_p_value,
                                     postgs_trt_eff, extra_options,
                                     snp_var = FALSE) {
  opts <- character(0)

  if (!is.null(windows_variance))
    opts <- c(opts, paste("windows_variance", windows_variance))
  if (!is.null(windows_variance_mbp))
    opts <- c(opts, paste("windows_variance_mbp", windows_variance_mbp))
  if (!is.null(windows_variance) || !is.null(windows_variance_mbp))
    opts <- c(opts, paste("windows_variance_type", windows_variance_type))
  if (!is.null(which_weight))
    opts <- c(opts, paste("which_weight", which_weight))
  if (isTRUE(manhattan_plot))
    opts <- c(opts, "Manhattan_plot_R")
  if (isTRUE(snp_p_value))
    opts <- c(opts, "snp_p_value")
  if (isTRUE(snp_var))
    opts <- c(opts, "snp_var")
  if (!is.null(postgs_trt_eff)) {
    stopifnot(length(postgs_trt_eff) == 2)
    opts <- c(opts, paste("postgs_trt_eff",
                           postgs_trt_eff[1], postgs_trt_eff[2]))
  }
  if (!is.null(extra_options))
    opts <- c(opts, extra_options)

  return(opts)
}


## -- SNP p-values and prediction error variances (#119) --
##
## postGSf90 computes both from the inverse of the mixed model equations
## (xx_ija), which BLUPF90+ writes under OPTION snp_p_value -- but only in a
## BLUP run: it refuses the option under 'method VCE', which every breedR fit
## uses. So these take a second BLUPF90+ run, at the REML estimates. The fit's
## parameter file holds the starting variances, and postGSf90 reads its
## variances from its own parameter file too, so both runs need the estimates
## written in.

## Refuse the models whose variances cannot be fixed at their REML estimates.
check_snp_pec_model <- function(model) {
  reml_out <- model$reml$output
  ## Detected from the output, as parse_results() does.
  if (any(grepl(hetres_coef_re, reml_out)))
    stop("SNP p-values and prediction error variances are not available for ",
         "a model with heterogeneous residual variances.", call. = FALSE)
  if (reml_stopped_at_cap(reml_out, model$reml$rounds,
                          model$reml$convergence))
    stop("The REML fit did not converge, so it has no variance estimates to ",
         "compute SNP p-values or prediction error variances at.",
         call. = FALSE)
  check_snp_pec_variances(reml_final_variances(reml_out))
  invisible(TRUE)
}

## Final REML (co)variance estimates of a fit, from its output: one matrix per
## random group in the order of the parameter file, then the residual. The same
## blocks parse_results() reads the estimates from.
reml_final_variances <- function(reml_out) {
  at <- grep("Genetic variance|Residual variance", reml_out) + 1L
  lapply(at, function(i) unname(parse.txtmat(extract_block(i, reml_out))))
}

## The estimates are only as precise as BLUPF90+ prints them (about five
## significant digits), and no more precise copy is kept. Near the boundary of
## the parameter space -- a genetic correlation printed as 1.0000, say -- the
## rounded matrix can be indefinite, and the BLUP pass would invert something
## other than the fitted model. Refuse those. Coordinates whose variance is
## exactly zero (responses a restricted random effect is absent from) are not
## part of the block.
check_snp_pec_variances <- function(est) {
  for (m in est) {
    act <- diag(m) != 0
    if (any(act) &&
        !all(eigen(m[act, act, drop = FALSE], symmetric = TRUE,
                   only.values = TRUE)$values > 0))
      stop("The variance estimates of the fit are not positive definite at ",
           "the precision BLUPF90+ prints them with, so SNP p-values and ",
           "prediction error variances cannot be computed from them.",
           call. = FALSE)
  }
  invisible(TRUE)
}

## Write the (co)variance matrices `est` (random groups in order, residual
## last, as reml_final_variances() returns them) over the starting values in
## the lines of a parameter file written by write.progsf90(). Everything else
## is left as it is.
set_parfile_variances <- function(par, est) {
  mismatch <- function()
    stop("The variance estimates of the fit do not match its parameter file.",
         call. = FALSE)

  res_at <- which(par == "RANDOM_RESIDUAL VALUES")
  grp_at <- which(par == "(CO)VARIANCES")
  if (length(res_at) != 1L || length(grp_at) != length(est) - 1L) mismatch()

  ## A row of a matrix in the file: numbers only.
  num_row <- function(x) {
    v <- suppressWarnings(as.numeric(strsplit(trimws(x), "[[:space:]]+")[[1]]))
    if (length(v) && !anyNA(v)) length(v) else 0L
  }

  heads <- c(grp_at, res_at)
  for (j in seq_along(heads)) {
    m <- as.matrix(est[[j]])
    rows <- heads[j] + seq_len(nrow(m))
    ## The block it replaces must have the same dimensions: as many rows of
    ## as many numbers, and no further row.
    nxt <- max(rows) + 1L
    if (nrow(m) != ncol(m) || max(rows) > length(par) ||
        !all(vapply(par[rows], num_row, 1L) == ncol(m)) ||
        (nxt <= length(par) && num_row(par[nxt]) > 0L))
      mismatch()
    par[rows] <- apply(m, 1, paste, collapse = " ")
  }
  par
}

## The parameter lines of the BLUP pass: the model at fixed variances.
blup_snp_parameters <- function(par) {
  drop <- "^OPTION (method|EM-REML|se_covar_function|maxrounds|conv_crit)\\b"
  c(par[!grepl(drop, par)], "OPTION method BLUP", "OPTION snp_p_value")
}

## Run the BLUP pass in the fit's directory, leaving xx_ija for postGSf90.
## `par_lines` must already hold the REML estimates. The fit's own solutions
## are put back afterwards: the pass rewrites them, at variances rounded to
## the printed precision.
run_snp_pec_pass <- function(dir, par_lines) {
  writeLines(blup_snp_parameters(par_lines), file.path(dir, "parameters_blup"))

  sol <- file.path(dir, "solutions")
  bak <- file.path(dir, "solutions_reml")
  if (!file.copy(sol, bak, overwrite = TRUE))
    stop("Could not back up the solutions in ", dir, call. = FALSE)
  ## The backup goes only once the solutions are back intact. Otherwise it
  ## stays, and the call stops rather than going on with a partial file.
  restore <- function() {
    if (!file.copy(bak, sol, overwrite = TRUE) ||
        tools::md5sum(sol) != tools::md5sum(bak))
      stop("Could not restore the solutions of the fit in ", dir,
           ". They are kept in ", bak, ".", call. = FALSE)
    unlink(bak)
  }

  out <- tryCatch(
    run_blupf90_in_dir(dir, breedR.getOption('breedR.bin'),
                       progsf90_files(breedR.os.type()),
                       par_name = "parameters_blup"),
    error = function(e) {
      restore()
      stop(e)
    })
  restore()

  ## BLUPF90+ can stop with a message and a clean exit. "ERROR:" as in
  ## postgsf90(): the Fortran fatal-error convention.
  if (!file.exists(file.path(dir, "xx_ija")) || any(grepl("ERROR:", out)))
    stop("BLUPF90+ did not compute the inverse of the mixed model equations ",
         "for the SNP p-values or prediction error variances.\nOutput:\n",
         paste(utils::tail(out, 15), collapse = "\n"), call. = FALSE)
  invisible(out)
}


#' Run PostGSF90 binary
#'
#' Executes the postGSf90 program in the specified directory.
#'
#' @param dir working directory containing parameter file, solutions,
#'   genotype file, and map file.
#' @param bin_path directory containing the postGSf90 binary.
#' @param par_name name of the parameter file to feed the program, relative to
#'   \code{dir}. Defaults to the GWAS parameter file postgsf90() writes, which
#'   is kept separate from the fit's own \code{parameters}.
#' @return Character vector of program stdout.
run_postgsf90 <- function(dir, bin_path, par_name = 'parameters_postgs') {

  postgs_name <- genomic_program_files(breedR.os.type())[2]
  postgs_src <- file.path(bin_path, postgs_name)

  if (!file.exists(postgs_src))
    stop("postGSf90 binary not found at: ", postgs_src,
         "\nInstall with install_genomic_programs().", call. = FALSE)

  # Copy binary to working directory (DLL isolation)
  postgs_bin <- file.path(dir, postgs_name)
  file.copy(postgs_src, postgs_bin, overwrite = TRUE)

  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(postgs_bin)
  })

  out <- system2(file.path(".", postgs_name), input = par_name,
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status'))) {
    writeLines(out, file.path(dir, "postgsf90.out"))
    stop("postGSf90 failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 30), collapse = "\n"),
         call. = FALSE)
  }

  return(out)
}


#' Parse PostGSF90 output files
#'
#' Reads the GWAS results produced by PostGSF90 and returns them as
#' structured R data.frames.
#'
#' @param dir directory containing PostGSF90 output files.
#' @param map_file path of the map postGSf90 read (see
#'   \code{postgs_map_file()}), or NULL if it read none.
#' @return A list with components: snp_sol, manhattan, pvalues, windows,
#'   window_segments, snp_variance. snp_sol, manhattan, pvalues and
#'   snp_variance end in snp_col, the SNP's genotype column, and snp_id, its
#'   SNP_ID in the map (NA without a map).
parse_postgsf90 <- function(dir, map_file = NULL) {

  result <- list()

  # SNP solutions — always produced. postGSf90 writes a header row
  # (trait effect snp chr pos snp_effect weight variance_explained var_a_hat).
  snp_sol_file <- file.path(dir, "snp_sol")
  if (file.exists(snp_sol_file) && file.info(snp_sol_file)$size > 0) {
    sol <- utils::read.table(snp_sol_file, header = TRUE)
    base_names <- c("trait", "effect", "snp", "chr", "pos",
                    "solution", "weight")
    if (ncol(sol) >= 8) base_names <- c(base_names, "variance")
    if (ncol(sol) >= 9) base_names <- c(base_names, "var_solution")
    names(sol) <- base_names[seq_len(ncol(sol))]
    sol$snp_col <- snp_sol_columns(sol)
    result$snp_sol <- sol
  }
  ## The genotype column of each row of the other SNP files, by their SNP
  ## number, from snp_sol's pairing of the two (#277).
  snp_col_of <- function(x) {
    if (is.null(result$snp_sol)) return(x)
    sol <- result$snp_sol
    k <- match(paste(x$trait, x$effect, x$snp),
               paste(sol$trait, sol$effect, sol$snp))
    if (anyNA(k))
      stop("postGSf90 numbered SNPs in ", dir, " that snp_sol does not have, ",
           "so their genotype column is unknown.", call. = FALSE)
    x$snp_col <- sol$snp_col[k]
    x
  }

  # Manhattan plot data
  chrsnp_file <- file.path(dir, "chrsnp")
  if (file.exists(chrsnp_file) && file.info(chrsnp_file)$size > 0) {
    mh <- utils::read.table(chrsnp_file)
    names(mh) <- c("trait", "effect", "snp_effect",
                    "snp", "chr", "pos")[seq_len(ncol(mh))]
    result$manhattan <- snp_col_of(mh)
  }

  # P-values
  pval_file <- file.path(dir, "chrsnp_pval")
  if (file.exists(pval_file) && file.info(pval_file)$size > 0) {
    pv <- utils::read.table(pval_file)
    names(pv) <- c("trait", "effect", "neg_log10_pval",
                    "snp", "chr", "pos")[seq_len(ncol(pv))]
    result$pvalues <- snp_col_of(pv)
  }

  # Variance by windows (non-overlapping, sums to 100%)
  winvar_file <- file.path(dir, "windows_variance")
  if (file.exists(winvar_file) && file.info(winvar_file)$size > 0) {
    wv <- utils::read.table(winvar_file, fill = TRUE)
    wv_names <- c("trait", "effect", "start_snp", "end_snp",
                   "window_size", "start_pos", "end_pos",
                   "window_id", "variance")
    names(wv) <- wv_names[seq_len(ncol(wv))]
    result$windows <- wv
  }

  # Window segment definitions
  winseg_file <- file.path(dir, "windows_segments")
  if (file.exists(winseg_file) && file.info(winseg_file)$size > 0) {
    ws <- utils::read.table(winseg_file, fill = TRUE)
    ws_names <- c("label", "window_size", "start_snp", "end_snp",
                   "window_id", "start_pos", "end_pos")
    names(ws) <- ws_names[seq_len(ncol(ws))]
    result$window_segments <- ws
  }

  # Per-SNP variance by chromosome (for plotting)
  chrsnpvar_file <- file.path(dir, "chrsnpvar")
  if (file.exists(chrsnpvar_file) && file.info(chrsnpvar_file)$size > 0) {
    cv <- utils::read.table(chrsnpvar_file)
    names(cv) <- c("trait", "effect", "variance",
                    "snp", "chr", "pos")[seq_len(ncol(cv))]
    result$snp_variance <- snp_col_of(cv)
  }

  ## The map's SNP_ID of each row, by its genotype column (#277).
  if (!is.null(result$snp_sol)) {
    ids <- snp_map_ids(map_file, result$snp_sol)
    for (tab in c("snp_sol", "manhattan", "pvalues", "snp_variance"))
      if (!is.null(result[[tab]]))
        result[[tab]]$snp_id <- ids[result[[tab]]$snp_col]
  }

  # SNP predictions (allele freq + effects)
  snp_pred_file <- file.path(dir, "snp_pred")
  if (file.exists(snp_pred_file) && file.info(snp_pred_file)$size > 0) {
    result$snp_pred <- readLines(snp_pred_file)
  }

  return(result)
}


## postGSf90 writes the rows of snp_sol in the order of the SNP columns of the
## genotype file -- row k of each trait and effect is column k, the SNP that
## $genomic$freq calls snp k -- and numbers each SNP (its snp) by its place in
## the map sorted by chromosome, position and SNP_ID. The two differ for a map
## not in that order (#277). The genotype column of each row, after checking
## that the numbers of each trait and effect name each SNP once.
snp_sol_columns <- function(sol) {
  blocks <- split(sol$snp, list(sol$trait, sol$effect), drop = TRUE)
  if (!all(vapply(blocks, function(b) identical(sort(as.integer(b)),
                                                seq_along(b)), NA)))
    stop("postGSf90 did not number the SNPs of snp_sol once each, so their ",
         "genotype column is unknown.", call. = FALSE)
  as.integer(stats::ave(seq_len(nrow(sol)), sol$trait, sol$effect,
                        FUN = seq_along))
}

## The map postGSf90 read, from the parameter file it was handed: the first
## OPTION map_file (postGSf90 1.89 reads the first and ignores later ones; one
## in extra_options has replaced the fit's, see postgs_parameters()), relative
## to `dir`, where postGSf90 runs. NULL without one. A chrinfo is no map:
## postGSf90 1.89 refuses it and stops, and its file has no SNP_ID.
postgs_map_file <- function(par, dir) {
  m <- regmatches(par, regexec("^OPTION\\s+map_file\\s+(\\S+)", par))
  m <- Filter(length, m)
  if (!length(m)) return(NULL)
  f <- m[[1]][2]
  if (grepl("^([A-Za-z]:)?[/\\\\]", f)) f else file.path(dir, f)
}

## A map as postGSf90 1.89 reads it: a header naming SNP_ID, CHR and POS in any
## order and case (other columns allowed), then one row per genotype column, in
## the order of the columns. Lines starting with '#' are skipped, and a '#'
## ends the fields of a row. Fields are separated by spaces (postGSf90 does
## not read a map separated by tabs). All columns as text.
read_snp_map <- function(file) {
  if (!file.exists(file))
    stop("Map file not found: ", file, call. = FALSE)
  lines <- readLines(file, warn = FALSE)
  lines <- sub("#.*", "", lines[!grepl("^#", lines)])
  fields <- strsplit(trimws(lines), "[[:space:]]+")
  col <- if (length(fields))
    match(c("SNP_ID", "CHR", "POS"), toupper(fields[[1]])) else NA
  if (anyNA(col))
    stop("The map ", file, " has no header naming SNP_ID, CHR and POS.",
         call. = FALSE)
  field <- function(j) vapply(fields[-1], function(f) f[j], "")
  data.frame(SNP_ID = field(col[1]), CHR = field(col[2]),
             POS = field(col[3]), stringsAsFactors = FALSE)
}

## The SNP_ID of the SNP in each genotype column, from the map postGSf90 read
## (map row k is column k), after checking that the map places every row of
## snp_sol where postGSf90 did: an ID read from a map other than postGSf90's,
## or read otherwise than postGSf90 read it, would name another SNP (as would
## one postGSf90 itself misplaced: 1.89 gives a SNP whose SNP_ID holds a '#'
## the chromosome and position of the row before). Without a map, NA: the
## genotype file names no SNP.
snp_map_ids <- function(map_file, sol) {
  n <- max(0L, sol$snp_col)
  if (is.null(map_file)) return(rep(NA_character_, n))
  if (!n) return(character(0))
  map <- read_snp_map(map_file)
  at <- sol$snp_col
  num <- function(x) suppressWarnings(as.numeric(x))
  if (nrow(map) != n ||
      !isTRUE(all(num(map$CHR[at]) == sol$chr & num(map$POS[at]) == sol$pos)))
    stop("The map ", map_file, " and postGSf90's snp_sol disagree: the map ",
         "does not place the SNPs where snp_sol does, so their SNP_ID is ",
         "unknown.", call. = FALSE)
  map$SNP_ID
}

### PREDF90 — Predict DGV for new genotyped animals ###

#' Predict direct genomic values for new animals
#'
#' Uses SNP effects from \code{\link{postgsf90}} to predict direct genomic
#' values (DGV) for animals not in the original evaluation. This enables
#' genomic prediction for young/new animals based only on their genotypes.
#'
#' The prediction is: DGV = mu_hat + Z * a_hat, where a_hat are SNP effects
#' from PostGSF90 and Z is the centered genotype matrix.
#'
#' PREDF90 must be run in the same directory where PostGSF90 was run, since
#' it reads the \code{snp_pred} file produced by PostGSF90.
#'
#' @param snp_file character. Path to genotype file for animals to predict,
#'   in BLUPF90 format (see \code{\link{write_snp_file}}).
#' @param use_mu_hat logical. Add the base (mu_hat) to DGV so values are
#'   comparable to GEBV (default TRUE).
#' @param acc logical. Compute reliability of predictions (default FALSE).
#'   Requires the prediction error variances of the SNP effects, which
#'   \code{postgsf90(..., snp_var = TRUE)} writes in \code{dir} (files
#'   \code{snp_var_<correlated effect>_<trait>}). predf90 computes
#'   reliabilities with a fixed blending weight alpha = 0.95, which matches
#'   the default \code{AlphaBeta} of \code{\link{remlf90}}'s \code{genomic}
#'   list but not other values.
#' @param acc_type numeric. 1.0 for dairy cattle (reliability) or 0.5 for
#'   beef cattle (BIF accuracy). Default 1.0.
#' @param use_diagG_acc logical. Use inbreeding from G in the reliability
#'   denominator (default FALSE).
#' @param pedfile character or NULL. Pedigree file enabling reliability of
#'   prediction from the pedigree (RPG). When NULL (default), predf90 is run
#'   with \code{--no_rpg} and only genomic DGV are produced; predf90 aborts
#'   without writing predictions if neither a pedigree nor \code{--no_rpg} is
#'   supplied.
#' @param outfile character. Name of the output file (default
#'   "SNP_predictions").
#' @param dir character. The directory holding the \code{snp_pred} file that
#'   PostGSF90 wrote. Pass the \code{dir} element of the
#'   \code{\link{postgsf90}} result. Required: each fit works in its own
#'   subdirectory of \code{tempdir()}, so there is no directory that can be
#'   guessed here -- the value has to come from the run that produced the SNP
#'   effects.
#' @return A data.frame with columns: id, call_rate, dgv, and optionally
#'   reliability.
#' @export
predf90 <- function(snp_file,
                    use_mu_hat = TRUE,
                    acc = FALSE,
                    acc_type = 1.0,
                    use_diagG_acc = FALSE,
                    pedfile = NULL,
                    outfile = "SNP_predictions",
                    dir) {

  if (!file.exists(snp_file))
    stop("SNP file not found: ", snp_file, call. = FALSE)

  # Check snp_pred file exists (from PostGSF90)
  if (!file.exists(file.path(dir, "snp_pred")))
    stop("snp_pred file not found in ", dir, ". ",
         "Run postgsf90() first.", call. = FALSE)

  bin_path <- breedR.getOption('breedR.bin')
  predf90_name <- "predf90"
  if (breedR.os.type() == 'windows') predf90_name <- "predf90.exe"

  predf90_src <- file.path(bin_path, predf90_name)
  if (!file.exists(predf90_src))
    stop("predf90 binary not found. Run install_genomic_programs().",
         call. = FALSE)

  # Make the SNP file reachable under its own name from the working directory.
  # `dir` is a fit's directory, whose staged inputs are hard links into the
  # session cache, so this has to go through stage_input(): copying over the
  # destination writes through the link. Predicting for a validation set whose
  # file happens to share a basename with the training set is enough to hit it.
  snp_basename <- basename(snp_file)
  stage_input(snp_file, dir)

  # Copy binary to working directory (DLL isolation)
  predf90_bin <- file.path(dir, predf90_name)
  file.copy(predf90_src, predf90_bin, overwrite = TRUE)

  # Build command-line arguments
  args <- c("--snpfile", snp_basename)
  if (isTRUE(use_mu_hat)) args <- c(args, "--use_mu_hat")
  if (isTRUE(acc)) {
    args <- c(args, "--acc")
    args <- c(args, "--acc_type", as.character(acc_type))
  }
  if (isTRUE(use_diagG_acc)) args <- c(args, "--use_diagG_acc")

  # predf90 needs either a pedigree file (for reliability from the pedigree,
  # RPG) or --no_rpg; without one it computes DGV but exits without writing the
  # output file. This wrapper predicts genomic DGV, so default to --no_rpg.
  if (!is.null(pedfile)) {
    if (!file.exists(pedfile))
      stop("Pedigree file not found: ", pedfile, call. = FALSE)
    stage_input(pedfile, dir)
    args <- c(args, "--pedfile", basename(pedfile))
  } else {
    args <- c(args, "--no_rpg")
  }

  if (!is.null(outfile)) args <- c(args, "--outfile", outfile)

  ## An earlier call in this directory left its predictions under the same
  ## name, and predf90 can exit 0 without writing any (a SNP file with another
  ## number of SNPs than the fit's). The check after the run then read the
  ## earlier call's file as this one's, attached to the earlier call's animals
  ## (#273).
  unlink(file.path(dir, outfile))

  # Execute
  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(predf90_bin)
  })

  out <- run_predf90(predf90_name, args)

  if (!is.null(attr(out, 'status'))) {
    writeLines(out, file.path(dir, "predf90.out"))
    stop("predf90 failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 20), collapse = "\n"),
         call. = FALSE)
  }

  writeLines(out, file.path(dir, "predf90.out"))

  if (any(grepl("ERROR:", out)))
    stop("predf90 reported an error despite a clean exit. Check the log:\n",
         file.path(dir, "predf90.out"), call. = FALSE)

  # Parse output
  out_path <- file.path(dir, outfile)
  if (!file.exists(out_path))
    stop("predf90 did not produce output file '", outfile,
         "' despite a clean exit. Last lines of its output:\n",
         paste(utils::tail(out, 8), collapse = "\n"),
         "\nFull log: ", file.path(dir, "predf90.out"), call. = FALSE)

  predictions <- utils::read.table(out_path, header = FALSE)
  col_names <- c("id", "call_rate", "dgv")
  if (ncol(predictions) >= 4) col_names <- c(col_names, "reliability")
  names(predictions) <- col_names[seq_len(ncol(predictions))]

  return(predictions)
}

## The one call to the predf90 binary, run from predf90()'s working directory
## (the fit's directory, where predf90() copied the binary).
run_predf90 <- function(predf90_name, args)
  system2(file.path(".", predf90_name), args = args,
          stdout = TRUE, stderr = TRUE)
