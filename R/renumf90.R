### RENUMF90 — Data preparation wrapper ###


#' Run RENUMF90 data preparation
#'
#' Runs the RENUMF90 program to renumber data, validate pedigrees, compute
#' inbreeding coefficients, and generate parameter files for BLUPF90+.
#'
#' RENUMF90 accepts alphanumeric IDs, handles unknown parent groups (UPGs),
#' computes inbreeding, and produces the \code{renf90.par} parameter file
#' that all downstream BLUPF90 programs consume.
#'
#' @param parfile path to a pre-written RENUMF90 parameter file. If provided,
#'   all other arguments except \code{dir} are ignored. Do not name it
#'   \file{renf90.par}, as the file that RENUMF90 writes: an earlier parameter
#'   file in \code{dir} is then overwritten, and the result it belongs to can no
#'   longer be fitted.
#' @param datafile path to the raw data file (space-separated, no header
#'   unless \code{skip_header} is used). The columns of traits, weights
#'   and covariates must hold numbers, such as \code{12.5} or \code{1e5}: the
#'   call stops at any other value, such as \code{abc}, \code{12,5} or
#'   \code{Inf}, and names the record. \code{NA} or \code{NaN} in a trait is a
#'   missing value: it is written to \file{renf90.dat} as the code of
#'   \code{options = 'missing <code>'}, or as 0 without that option, which is
#'   how the programs know a missing trait. A trait value equal to the code is
#'   missing too. Give the option here and not to the fit, which stops if its own
#'   code would make observations of the \code{NA}. The data file itself is not
#'   changed. In a weight or a covariate, \code{NA} stops the call.
#' @param traits integer vector. Column positions of trait(s) in the data file.
#' @param residual_variance numeric matrix. Residual (co)variance matrix
#'   (n_traits x n_traits).
#' @param effects list of effect specifications. Each element is a list with:
#'   \describe{
#'     \item{pos}{integer vector of column positions (one per trait, 0 = missing)}
#'     \item{type}{character: "cross" or "cov"}
#'     \item{form}{character: "alpha" or "numer" (for cross-classified only)}
#'     \item{random}{character: "animal", "diagonal", or NULL for fixed}
#'     \item{optional}{character vector: "pe", "mat", "mpe" (animal effects only)}
#'     \item{file}{character: pedigree filename (animal/sire effects only)}
#'     \item{file_pos}{integer vector: animal, sire, dam, altdam, yob positions
#'       in pedigree file (default c(1,2,3,0,0))}
#'     \item{covariances}{numeric matrix: (co)variances for this random effect}
#'     \item{covariances_pe}{numeric matrix: PE (co)variances (if "pe" in optional)}
#'     \item{covariances_mpe}{numeric matrix: MPE (co)variances (if "mpe" in optional)}
#'     \item{nested}{list with pos and form for nested covariates}
#'   }
#' @param fields_passed integer vector. Columns passed through without
#'   renumbering (or NULL).
#' @param weights integer vector. Column position(s) for weights (or NULL).
#' @param snp_file character. Path to SNP genotype file (optional).
#' @param ped_depth integer. Pedigree search depth (0 = all, default 3).
#' @param inbreeding character. Inbreeding method: "pedigree" (default),
#'   "no-inbreeding", or "file <filename>".
#' @param upg_type character. Unknown parent group type: NULL (none), "yob",
#'   "in_pedigrees", "group", "group_unisex".
#' @param gen_int numeric vector of length 3: min, avg, max generation interval.
#' @param skip_header integer. Number of header lines to skip in data file.
#' @param options character vector. Additional OPTION lines for RENUMF90.
#' @param dir character. Working directory for input/output files. By default a
#'   new folder under \code{tempdir()} for each call. Input files given
#'   without their full path, here or in \code{parfile}, are looked for in
#'   \code{dir}. The call stops if RENUMF90 writes no parameter file, as when it
#'   does not find an input file, or if it ends before finishing its run, as at a
#'   record that lacks a column it needs: the files it wrote in \code{dir} are
#'   then incomplete. An earlier result in \code{dir} can still be fitted after
#'   that, unless its files changed.
#' @return A list with paths to output files and parsed statistics. Its component
#'   \code{md5} holds the checksums of the data and pedigree files, and of the
#'   \file{_XrefID} file that RENUMF90 writes beside a SNP file, by which a later
#'   fit recognises them. It is \code{NA} for a file that did not exist, which is
#'   then not checked. If the data file had \code{NA} in a trait, \code{na_code} is the
#'   code written for it.
#' @export
renumf90 <- function(parfile = NULL,
                     datafile = NULL,
                     traits = NULL,
                     residual_variance = NULL,
                     effects = NULL,
                     fields_passed = NULL,
                     weights = NULL,
                     snp_file = NULL,
                     ped_depth = NULL,
                     inbreeding = NULL,
                     upg_type = NULL,
                     gen_int = NULL,
                     skip_header = NULL,
                     options = NULL,
                     dir = tempfile("breedR_renum_")) {

  bin_path <- breedR.getOption('breedR.bin')
  if (!check_renumf90(bin_path, quiet = TRUE))
    stop("renumf90 binary not installed. See ?install_renumf90", call. = FALSE)

  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  if (!is.null(parfile)) {
    # User provides pre-written parameter file
    if (!file.exists(parfile))
      stop("Parameter file not found: ", parfile, call. = FALSE)
    file.copy(parfile, file.path(dir, basename(parfile)), overwrite = TRUE)
    par_name <- basename(parfile)
  } else {
    # Build parameter file from R arguments
    if (is.null(datafile) || is.null(traits) || is.null(effects))
      stop("'datafile', 'traits', and 'effects' are required when ",
           "'parfile' is not provided.", call. = FALSE)

    par_name <- "renumf90.par"
    par_content <- build_renumf90_parfile(
      datafile = datafile, traits = traits,
      residual_variance = residual_variance, effects = effects,
      fields_passed = fields_passed, weights = weights,
      snp_file = snp_file, ped_depth = ped_depth,
      inbreeding = inbreeding, upg_type = upg_type,
      gen_int = gen_int, skip_header = skip_header,
      options = options
    )
    writeLines(par_content, file.path(dir, par_name))
  }

  # A parameter file left here by an earlier call must not pass for this call's.
  # It is set aside, and put back unless this call succeeds. Not unlink()
  # on these paths: it takes the [ ] of a folder name for a wildcard.
  par_file <- file.path(dir, "renf90.par")
  if (par_name != basename(par_file) && file.exists(par_file)) {
    earlier <- tempfile("breedR_earlier_renf90_par_", tmpdir = dir)
    succeeded <- FALSE
    on.exit(if (file.exists(earlier)) {
      if (succeeded) file.remove(earlier) else file.rename(earlier, par_file)
    })
    if (!file.rename(par_file, earlier))
      stop("Could not set aside the earlier parameter file '", par_file, "'.",
           call. = FALSE)
  }

  # Run RENUMF90
  renum_out <- run_renumf90(dir, bin_path, par_name)
  writeLines(renum_out, file.path(dir, "renumf90.out"))

  # RENUMF90 exits normally when it does not find an input file
  if (!file.exists(par_file))
    stop("RENUMF90 wrote no parameter file in '", dir, "'. If it did not find an ",
         "input file, give that file with its full path: a file name alone is ",
         "looked for in 'dir', by default a new folder.\nOutput:\n",
         paste(utils::tail(renum_out, 20), collapse = "\n"), call. = FALSE)
  check_renum_finished(renum_out, dir)
  na_code <- check_renum_numbers(dir)

  # Parse outputs
  result <- parse_renumf90(dir)
  succeeded <- TRUE
  result$output <- renum_out
  result$dir <- dir
  result$na_code <- na_code

  return(result)
}


#' Build RENUMF90 parameter file content
#'
#' @inheritParams renumf90
#' @return Character vector of parameter file lines.
build_renumf90_parfile <- function(datafile, traits, residual_variance,
                                    effects, fields_passed, weights,
                                    snp_file, ped_depth, inbreeding,
                                    upg_type, gen_int, skip_header,
                                    options) {
  lines <- character(0)

  # DATAFILE
  lines <- c(lines, "DATAFILE", datafile)

  # SKIP_HEADER (optional)
  if (!is.null(skip_header))
    lines <- c(lines, "SKIP_HEADER", as.character(skip_header))

  # TRAITS
  lines <- c(lines, "TRAITS", paste(traits, collapse = " "))

  # FIELDS_PASSED TO OUTPUT
  lines <- c(lines, "FIELDS_PASSED TO OUTPUT")
  if (!is.null(fields_passed))
    lines <- c(lines, paste(fields_passed, collapse = " "))
  else
    lines <- c(lines, "")

  # WEIGHT(S)
  lines <- c(lines, "WEIGHT(S)")
  if (!is.null(weights))
    lines <- c(lines, paste(weights, collapse = " "))
  else
    lines <- c(lines, "")

  # RESIDUAL_VARIANCE
  lines <- c(lines, "RESIDUAL_VARIANCE")
  if (!is.null(residual_variance)) {
    rmat <- as.matrix(residual_variance)
    for (i in seq_len(nrow(rmat)))
      lines <- c(lines, paste(rmat[i, ], collapse = " "))
  } else {
    # Default: n x n identity, one row per trait. RENUMF90 reads n_traits rows
    # here, so a single row would corrupt the parameter file for multi-trait
    # models (the next keyword line would be consumed as a variance row).
    n <- length(traits)
    idmat <- diag(1, n, n)
    for (i in seq_len(n))
      lines <- c(lines, paste(idmat[i, ], collapse = " "))
  }

  # EFFECTS
  for (eff in effects) {
    # Effect line: pos1 pos2 ... type [form]
    eff_line <- paste(c(eff$pos, eff$type), collapse = " ")
    if (eff$type == "cross" && !is.null(eff$form))
      eff_line <- paste(eff_line, eff$form)
    lines <- c(lines, "EFFECT", eff_line)

    # NESTED (optional, for covariates)
    if (!is.null(eff$nested)) {
      nest_line <- paste(c(eff$nested$pos, eff$nested$form), collapse = " ")
      lines <- c(lines, "NESTED", nest_line)
    }

    # RANDOM (if this effect is random)
    if (!is.null(eff$random)) {
      lines <- c(lines, "RANDOM", eff$random)

      # OPTIONAL (pe, mat, mpe — animal effects only)
      if (!is.null(eff$optional))
        lines <- c(lines, "OPTIONAL", paste(eff$optional, collapse = " "))

      # FILE (pedigree file for animal/sire)
      if (!is.null(eff$file))
        lines <- c(lines, "FILE", eff$file)

      # FILE_POS (pedigree column positions)
      if (!is.null(eff$file_pos))
        lines <- c(lines, "FILE_POS",
                    paste(eff$file_pos, collapse = " "))

      # SNP_FILE
      if (!is.null(snp_file) && eff$random == "animal")
        lines <- c(lines, "SNP_FILE", snp_file)

      # PED_DEPTH
      if (!is.null(ped_depth) && eff$random == "animal")
        lines <- c(lines, "PED_DEPTH", as.character(ped_depth))

      # GEN_INT
      if (!is.null(gen_int) && eff$random == "animal")
        lines <- c(lines, "GEN_INT", paste(gen_int, collapse = " "))

      # UPG_TYPE
      if (!is.null(upg_type) && eff$random == "animal")
        lines <- c(lines, "UPG_TYPE", upg_type)

      # INBREEDING
      if (!is.null(inbreeding) && eff$random == "animal")
        lines <- c(lines, "INBREEDING", inbreeding)

      # (CO)VARIANCES
      if (!is.null(eff$covariances)) {
        lines <- c(lines, "(CO)VARIANCES")
        cmat <- as.matrix(eff$covariances)
        for (i in seq_len(nrow(cmat)))
          lines <- c(lines, paste(cmat[i, ], collapse = " "))
      }

      # (CO)VARIANCES_PE
      if (!is.null(eff$covariances_pe)) {
        lines <- c(lines, "(CO)VARIANCES_PE")
        cmat <- as.matrix(eff$covariances_pe)
        for (i in seq_len(nrow(cmat)))
          lines <- c(lines, paste(cmat[i, ], collapse = " "))
      }

      # (CO)VARIANCES_MPE
      if (!is.null(eff$covariances_mpe)) {
        lines <- c(lines, "(CO)VARIANCES_MPE")
        cmat <- as.matrix(eff$covariances_mpe)
        for (i in seq_len(nrow(cmat)))
          lines <- c(lines, paste(cmat[i, ], collapse = " "))
      }
    }
  }

  # OPTION lines
  if (!is.null(options)) {
    for (opt in options)
      lines <- c(lines, paste("OPTION", opt))
  }

  return(lines)
}


## Execute renumf90 binary
run_renumf90 <- function(dir, bin_path, par_name = "renumf90.par") {

  renum_name <- renumf90_file(breedR.os.type())
  renum_src <- file.path(bin_path, renum_name)

  if (!file.exists(renum_src))
    stop("renumf90 binary not found at: ", renum_src,
         "\nInstall with install_renumf90().", call. = FALSE)

  # Copy binary to working directory (DLL isolation)
  renum_bin <- file.path(dir, renum_name)
  file.copy(renum_src, renum_bin, overwrite = TRUE)

  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(renum_bin)
  })

  out <- system2(file.path(".", renum_name), input = par_name,
                 stdout = TRUE, stderr = TRUE)

  if (!is.null(attr(out, 'status'))) {
    writeLines(out, file.path(dir, "renumf90.out"))
    stop("renumf90 failed with exit code ",
         attr(out, 'status'), ".\nOutput:\n",
         paste(utils::tail(out, 30), collapse = "\n"),
         call. = FALSE)
  }

  return(out)
}


## RENUMF90 also exits 0 when it stops while it writes the data, at a record
## without one of the columns asked for: renf90.par is there by then, and
## renf90.dat is empty, cut short or, in a folder used before, an earlier call's.
## Either of two lines tells a finished run (#329): the one at its end, which the
## documented output of older versions (1.86 to 1.157) does not show, and the one
## that follows the last record, which it does. They are matched by bytes, since
## the program echoes records of the data in any encoding. Echoed lines count too:
## if one of the first three lines of the data or pedigree file, or a skipped
## header line, itself begins with either text, an unfinished run passes.
check_renum_finished <- function(out, dir) {
  finished <- paste0("^\\s*(\\*\\s*END\\s+job\\b|",
                     "Wrote\\s+renumbered\\s+data\\s+\"renf90\\.dat\")")
  if (any(grepl(finished, out, useBytes = TRUE))) return(invisible(NULL))

  # The reason is followed by the fields of the record, one per line, and can be
  # far from the end. By position, as fields with the same value are all shown.
  reason <- grep("^\\s*Error", out, useBytes = TRUE)
  shown <- sort(union(reason, utils::tail(seq_along(out), 20)))
  stop("RENUMF90 stopped before the end of its run, as it does at a record that ",
       "lacks a column it needs, so there is no result: the files it wrote in '",
       dir, "' are incomplete. Correct the input and run the call again. An ",
       "earlier renumf90() result in the same 'dir', or with the same SNP file, ",
       "is refused if this call changed its files.\nOutput:\n",
       paste(out[shown], collapse = "\n"), call. = FALSE)
}


## RENUMF90 copies the values of a trait, a weight or a covariate to renf90.dat as
## they are written, also those that are no number. BLUPF90+ takes such a value for
## the end of the data, and fits the records before it with no error; one with a
## comma or a slash inside, as 12,5, it reads as other values, also for the fields
## after it (#334). So the columns that hold numbers, as renf90.par gives them, are
## checked before the result is returned. The numbers are those that both programs
## read: with an exponent letter E or D, within single precision, and with a comma
## after them, as in a file whose fields are separated by a comma and a blank.
## NA in a trait, as write.table() writes a missing value, is missing, as in the
## data frame given to remlf90(). Returns the code written for it, NULL without NA.
check_renum_numbers <- function(dir) {
  par <- readLines(file.path(dir, "renf90.par"))
  fields <- function(l) strsplit(trimws(l), "\\s+")[[1]]
  after <- function(key) {
    l <- grep(paste0("^", key), par, useBytes = TRUE)
    if (length(l)) as.integer(fields(par[l[1] + 1L])) else integer(0)
  }
  traits <- after("OBSERVATION")
  weights <- after("WEIGHT")
  effects <- par[grep("^EFFECTS:", par, useBytes = TRUE) +
                   seq_len(max(0L, after("NUMBER_OF_EFFECTS")))]
  ## the positions, one per trait, 0 where the effect is absent; levels; type
  covariates <- lapply(effects, function(e) {
    e <- fields(e)
    if (identical(e[length(traits) + 2L], "cov")) unique(as.integer(e[seq_along(traits)]))
  })
  columns <- data.frame(
    pos = c(traits, weights, unlist(covariates)),
    what = c(sprintf("trait %d", seq_along(traits)), rep("weight", length(weights)),
             sprintf("covariate, effect %d", rep(seq_along(covariates), lengths(covariates)))))
  columns <- columns[columns$pos > 0, ]
  if (nrow(columns) == 0) return(NULL)

  ## By bytes, as other columns can hold text in any encoding
  dat <- file.path(dir, "renf90.dat")
  lines <- readLines(dat, warn = FALSE)
  rows <- renum_fields(lines)
  any_na <- FALSE
  bad <- lapply(seq_len(nrow(columns)), function(j) {
    x <- vapply(rows, `[`, "", columns$pos[j])
    ok <- grepl(renum_number_re, x, useBytes = TRUE)
    big <- which(ok & (nchar(x, "bytes") > 38L | grepl("[EeDd]", x, useBytes = TRUE)))
    ok[big] <- abs(renum_number(x[big])) < 3.4e38
    if (columns$pos[j] %in% traits) {
      missing <- x %in% c("NA", "NaN")
      any_na <<- any_na || any(missing)
      ok <- ok | missing
    }
    i <- which(!ok)
    x <- x[i]
    Encoding(x) <- "unknown"
    x <- iconv(x, "UTF-8", "UTF-8", sub = "byte")
    data.frame(record = i, text = sprintf("record %d: '%s' (%s)", i, x, columns$what[j]))
  })
  bad <- do.call(rbind, bad)
  if (nrow(bad) > 0) {
    bad <- bad[order(bad$record), ]
    stop("The data file has values that are no number in a column of a trait, a weight ",
         "or a covariate:\n  ", paste(utils::head(bad$text, 10L), collapse = "\n  "),
         if (nrow(bad) > 10L) paste0("\n  ... and ", nrow(bad) - 10L, " more"),
         "\nRecords are counted without header lines, blank lines and those that ",
         "RENUMF90 removed. ",
         "BLUPF90+ would fit only the records before the first of them, or read ",
         "it as another number. Only NA or NaN in a trait is taken as missing.", call. = FALSE)
  }
  if (!any_na) return(NULL)

  code <- renum_missing_code(par)
  if (is.null(code)) code <- 0
  if (is.na(code))
    stop("The data file has NA in a trait, and the code of the option 'missing' ",
         "cannot be read as a whole number.", call. = FALSE)
  write_missing_traits(dat, lines, traits, format(code, scientific = FALSE))
  code
}

## The fields of each line of a data file of RENUMF90, split by bytes, as other
## columns can hold text in any encoding
renum_fields <- function(lines)
  strsplit(sub("^[ \t]+", "", lines, useBytes = TRUE), "[ \t]+", useBytes = TRUE)

## A number as RENUMF90 copies it from the data file: a comma can follow it, and
## its exponent can have the letter D
renum_number_re <- "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([EeDd][-+]?[0-9]+)?,?$"

## The value of such a number
renum_number <- function(x) as.numeric(sub("[Dd]", "e", sub(",", "", x)))

## Write `code` in the place of NA and NaN in the columns `traits` of the file
## `dat`, whose lines are given. Everything else stays as it is, also the blanks
## and the line ends.
write_missing_traits <- function(dat, lines, traits, code) {
  for (j in traits)
    lines <- sub(sprintf("^([ \t]*(?:[^ \t]+[ \t]+){%d})(?:NA|NaN)(?=[ \t]|$)", j - 1L),
                 paste0("\\1", code), lines, perl = TRUE, useBytes = TRUE)
  first <- readBin(dat, "raw", nchar(readLines(dat, 1L), "bytes") + 1L)
  eol <- if (utils::tail(first, 1L) == as.raw(13L)) "\r\n" else "\n"
  con <- file(dat, "wb")
  on.exit(close(con))
  writeLines(lines, con, sep = eol, useBytes = TRUE)
}

## The code of the option 'missing' in the lines of a parameter file, as
## user_missing_code() gives it
renum_missing_code <- function(par)
  user_missing_code(sub("^ *OPTION +", "", grep("^ *OPTION +missing", par, value = TRUE,
                                                useBytes = TRUE)))


## The variance of each trait in the data file, without the values equal to the code
## for missing that the lines `par` of the parameter file give, 0 by default. NULL
## where it cannot be found: a field of a trait that is no number, a code that
## cannot be read, or no data. The fit also runs on files that breedR did not
## write, so nothing here stops it or warns (#344).
renum_trait_variances <- function(par, dir) {
  tryCatch(suppressWarnings({
    code <- renum_missing_code(par)
    if (is.null(code)) code <- 0
    stopifnot(!is.na(code))
    at <- grep("^OBSERVATION", par, useBytes = TRUE)[1L] + 1L
    pos <- as.integer(strsplit(trimws(par[at]), "\\s+")[[1]])
    ## The data file that the parameter file names
    dat <- trimws(par[grep("^DATAFILE", par, useBytes = TRUE)[1L] + 1L])
    if (!grepl("^([A-Za-z]:|[/\\\\])", dat)) dat <- file.path(dir, dat)
    rows <- renum_fields(readLines(dat, warn = FALSE))
    rows <- rows[lengths(rows) > 0L]
    vapply(pos, function(j) {
      x <- vapply(rows, `[`, "", j)
      stopifnot(grepl(renum_number_re, x, useBytes = TRUE))
      stats::var(na_if_coded(renum_number(x), code), na.rm = TRUE)
    }, 0)
  }), error = function(e) NULL)
}


#' Parse RENUMF90 output files
#'
#' Reads the files produced by RENUMF90 and returns them as a structured list.
#'
#' @param dir directory containing RENUMF90 output files.
#' @return A list with components: par_file, md5, data_file, ped_files, tables,
#'   inbreeding, xref_files.
parse_renumf90 <- function(dir) {

  result <- list()

  # Parameter file for BLUPF90
  par_file <- file.path(dir, "renf90.par")
  if (file.exists(par_file)) {
    result$par_file <- par_file
    result$par_content <- readLines(par_file)
    result$md5 <- renum_md5(result$par_content, dir)
  }

  # Renumbered data
  data_file <- file.path(dir, "renf90.dat")
  if (file.exists(data_file)) {
    result$data_file <- data_file
  }

  # Pedigree files (renaddXX.ped where XX is the effect number)
  ped_files <- list.files(dir, pattern = "^renadd.*\\.ped$", full.names = TRUE)
  if (length(ped_files) > 0) {
    result$ped_files <- ped_files
    # Parse the first (usually only) pedigree file
    result$pedigree <- utils::read.table(ped_files[1])
    ped_names <- c("animal", "parent1", "parent2", "inb_upg_code",
                    "yob", "known_parents", "n_records",
                    "n_progeny_p1", "n_progeny_p2", "original_id")
    if (ncol(result$pedigree) >= 10)
      names(result$pedigree) <- ped_names[seq_len(ncol(result$pedigree))]
  }

  # Renumbering tables
  tables_file <- file.path(dir, "renf90.tables")
  if (file.exists(tables_file)) {
    result$tables_file <- tables_file
    result$tables_content <- readLines(tables_file)
  }

  # Field descriptions
  fields_file <- file.path(dir, "renf90.fields")
  if (file.exists(fields_file)) {
    result$fields_file <- fields_file
  }

  # Inbreeding coefficients
  inb_file <- file.path(dir, "renf90.inb")
  if (file.exists(inb_file) && file.info(inb_file)$size > 0) {
    result$inbreeding <- utils::read.table(inb_file)
    names(result$inbreeding) <- c("original_id", "inbreeding")[
      seq_len(ncol(result$inbreeding))]
  }

  # XrefID files (for genomic analyses)
  xref_files <- list.files(dir, pattern = "_XrefID$", full.names = TRUE)
  if (length(xref_files) > 0) {
    result$xref_files <- xref_files
  }

  return(result)
}


## The lines of renf90.par as RENUMF90 wrote them. The *_from_renum() functions
## and validationf90() rewrite that file in place with options at the end, so
## the file on disk also holds those of an earlier call, and the programs take
## the first of two conflicting options (#313). Any other difference means that
## the folder no longer holds the files of this result: another renumf90() call
## wrote there, or the file was edited. Blank lines at the end are no difference:
## the programs skip them, and an option that ends in a newline leaves one.
## Another call can write the same lines, so the files they name are compared too,
## by checksum: other data can have the same size (#326).
renum_parameters <- function(renum) {
  par_lines <- renum$par_content
  on_disk <- readLines(renum$par_file)
  own <- seq_along(par_lines)
  added <- on_disk[-own]
  if (!identical(on_disk[own], par_lines) ||
      !all(grepl("^\\s*(OPTION(\\s.*)?)?$", added)))
    stop("'", renum$par_file, "' is not the parameter file of this renumf90() ",
         "result any more: it was edited, or another renumf90() call wrote in ",
         "the same 'dir'. Run renumf90() again, with a 'dir' of its own.",
         call. = FALSE)

  if (is.null(renum$md5)) {
    warning("This renumf90() result has no checksums (it was saved by an earlier ",
            "version of breedR, or made by hand), so it cannot be checked that the ",
            "data and pedigree files in '", renum$dir, "' are still its own. Run ",
            "renumf90() again if another call may have written there.",
            call. = FALSE)
    return(par_lines)
  }
  now <- renum_md5(par_lines, renum$dir)
  own <- renum$md5[names(now)]
  ## NA: no such file. One that was not there when renumf90() ran is the user's,
  ## as the _XrefID file of a SNP file named in an OPTION line, and is not checked
  changed <- names(now)[!is.na(own) & (is.na(now) | now != own)]
  if (length(changed) > 0)
    stop("The renumf90() result in '", renum$dir, "' does not have its own files ",
         "any more: ", toString(paste0("'", changed, "'")), " was edited or ",
         "removed, or another renumf90() call wrote in the same 'dir' or used the ",
         "same SNP file. Run renumf90() again, with a 'dir' (and a copy of the SNP ",
         "file) of its own.", call. = FALSE)
  par_lines
}


## Checksums of the files that a fit reads besides renf90.par, under the names
## they have there: the data, the pedigrees and, for a SNP file, the _XrefID file
## that RENUMF90 writes beside it, which can be outside `dir`. The SNP file
## itself is not RENUMF90's.
renum_md5 <- function(par_lines, dir) {
  after <- function(key)
    trimws(par_lines[grep(paste0("^\\s*", key, "\\s*$"), par_lines) + 1L])
  snp <- "^\\s*OPTION\\s+SNP_file\\s+(\\S+).*$"
  snp_files <- sub(snp, "\\1", grep(snp, par_lines, value = TRUE))
  files <- c(after("DATAFILE"), after("FILE"),
             if (length(snp_files) > 0) paste0(snp_files, "_XrefID"))
  ## FILE is followed by an empty line in a random effect without a pedigree
  files <- unique(files[!is.na(files) & nzchar(files)])
  full <- grepl("^([A-Za-z]:|[/\\\\])", files)
  paths <- ifelse(full, files, file.path(dir, files))
  sums <- tools::md5sum(paths)
  ## md5sum() gives NA for a missing file, but also for one that it cannot read,
  ## which must not be taken for missing: a missing one is not checked later
  unread <- paths[is.na(sums) & file.exists(paths)]
  if (length(unread) > 0)
    stop("The checksum of ", toString(paste0("'", unread, "'")), " could not be ",
         "taken: the file exists but could not be read, for instance because ",
         "another program has it open. Run the call again.", call. = FALSE)
  stats::setNames(sums, files)
}


## The NA of a data file were written with the code that renf90.par gives, or 0. A
## fit that brings an option 'missing' of its own would take them for observations,
## unless renf90.par has one: the programs follow the first (#334). A result saved
## by an earlier version has no `na_code`: its data were not written so.
##
## Zeros that renumf90_from_data() left out of its default starting variances become
## observations in the same way. That is no reason to refuse the fit, whatever the
## name of this function: it is right unless the start is too far off, so it gets a
## warning (#349). An earlier version counted the zeros and recorded none.
refuse_late_missing <- function(renum, opts) {
  if (is.null(renum$na_code) && is.null(renum$zeros_left_out)) return(invisible(NULL))
  late <- user_missing_code(opts)
  if (is.null(late) || !is.null(renum_missing_code(renum$par_content)))
    return(invisible(NULL))
  if (!is.null(renum$na_code) && !identical(late, renum$na_code))
    stop("The NA in the data file were written as ", renum$na_code, " by renumf90(), and ",
         "the option 'missing' of this fit would make them observations. Give the ",
         "option to renumf90(), in 'options'.", call. = FALSE)
  if (!is.null(renum$zeros_left_out) && !identical(late, 0))
    warning("The default starting variances of renumf90_from_data() leave out the zeros ",
            "of ", toString(renum$zeros_left_out), ", and the option 'missing' of this ",
            "fit makes them observations: the fit can end at wrong variances. Give the ",
            "option to renumf90_from_data(), in 'options'.", call. = FALSE)
}


## BLUPF90+ ends its reading of the data at a record that it cannot read, with no
## error, and fits the records before it; or stops, also with exit status 0, before
## it has read them all. It prints how many it read ('Read 116 records in', and
## gibbsf90+ 'read 116 records in'; what follows differs between versions). A number
## other than the n of the data file is no fit of the data (#334).
check_records_read <- function(out, n, dir) {
  read <- grep("^\\s*read\\s+[0-9]+\\s+records\\s+in\\b", out, ignore.case = TRUE,
               value = TRUE, useBytes = TRUE)
  read <- as.numeric(sub("^\\D*([0-9]+).*$", "\\1", read[1L], useBytes = TRUE))
  if (is.na(read))
    stop("The program did not print how many records it read, as when it stops at ",
         "a record that it cannot use; its files are in ", dir, ".\nOutput:\n",
         paste(utils::tail(out, 20), collapse = "\n"), call. = FALSE)
  if (read != n)
    stop("The program read ", read, " of the ", n, " records of the data, so there is ",
         "no fit of the data: see record ", read + 1, " of 'renf90.dat' in '", dir, "'. ",
         "A value that is no number, such as NA, in a column that the program uses ",
         "ends its reading.", call. = FALSE)
}

## The records of a data file, as the programs count them: they skip blank lines
count_records <- function(file)
  sum(grepl("[^[:space:]]", readLines(file, warn = FALSE), useBytes = TRUE))


#' Fit a model using RENUMF90 output
#'
#' Takes the output of \code{\link{renumf90}} and runs BLUPF90+ on the
#' renumbered data and parameter file. This bridges RENUMF90 data preparation
#' with BLUPF90+ model fitting.
#'
#' This function is particularly useful for multi-trait models with different
#' fixed effects per trait. Use \code{\link{renumf90}} to set up per-trait
#' effect positions, then fit with this function. For different random-effect
#' groups per trait and common fixed effects, \code{\link{remlf90}} supports
#' a named \code{traits} list and returns the usual fitted-model object.
#'
#' Each call runs under the options given to \code{\link{renumf90}} and its own
#' only. It rewrites \file{renf90.par} in the folder of \code{renum}, and does
#' not use \code{OPTION} lines added to that file: give them in
#' \code{progsf90.options}. The call stops if the file differs from the lines
#' RENUMF90 wrote in anything but \code{OPTION} or blank lines at its end.
#'
#' The call also stops if the data or pedigree files, or the \file{_XrefID} file
#' beside a SNP file, are not those that RENUMF90 wrote for \code{renum}: they
#' were edited or removed, or another \code{renumf90()} call in the same
#' \code{dir}, or with the same SNP file, replaced them. The SNP file itself is
#' not checked, nor is a file that did not exist when \code{renumf90()} ran, such
#' as the \file{_XrefID} file that a user writes afterwards for a SNP file named
#' in an \code{OPTION} line: a later replacement of it is not noticed. A
#' \code{renum} without checksums (component \code{md5}), saved by an earlier
#' version of breedR or made by hand, is fitted with a warning.
#'
#' For a response in small or large units, the call passes the options
#' \code{conv_crit}, \code{tol} and \code{set_eig}, or warns, as
#' \code{\link{remlf90}} does: see its help on variance components for what
#' that covers. The variances are those of the traits in \file{renf90.dat}.
#'
#' @param renum output from \code{\link{renumf90}}.
#' @param method either 'ai' or 'em'.
#' @param progsf90.options character vector. Additional OPTIONS for BLUPF90+.
#'   Use \code{\link{var_functions}}, \code{\link{h2_formula}}, or
#'   \code{\link{rg_formula}} to compute genetic parameters with SEs.
#' @param debug logical.
#' @return A plain list with raw model results (solutions and backend output)
#'   and a \code{renum} component containing the RENUMF90 outputs. It is not
#'   a \code{remlf90} object and does not provide its fitted-model methods.
#'
#' @examples
#' \dontrun{
#' ## Multi-trait model: height and diameter with different fixed effects
#' ## Data file columns: 1=id, 2=herd, 3=age, 4=site, 5=height, 6=diameter
#'
#' renum <- renumf90(
#'   datafile = "data.txt",
#'   traits = c(5, 6),
#'   residual_variance = matrix(c(10, 3, 3, 5), 2, 2),
#'   effects = list(
#'     # Herd: both traits (column 2)
#'     list(pos = c(2, 2), type = "cross", form = "alpha"),
#'     # Age: height only (column 3, 0 = absent for diameter)
#'     list(pos = c(3, 0), type = "cov"),
#'     # Site: diameter only (0 = absent for height, column 4)
#'     list(pos = c(0, 4), type = "cross", form = "alpha"),
#'     # Genetic effect: both traits
#'     list(pos = c(1, 1), type = "cross", form = "alpha",
#'          random = "animal", file = "pedigree.txt",
#'          covariances = matrix(c(5, 2, 2, 3), 2, 2))
#'   )
#' )
#'
#' ## Fit with heritabilities and genetic correlation
#' res <- remlf90_from_renum(renum, method = 'ai',
#'   progsf90.options = c(
#'     h2_formula(genetic_effect = 4, trait = 1),
#'     h2_formula(genetic_effect = 4, trait = 2),
#'     rg_formula(trait1 = 1, trait2 = 2, effect = 4)
#'   )
#' )
#' }
#' @export
remlf90_from_renum <- function(renum,
                                method = c('ai', 'em'),
                                progsf90.options = NULL,
                                debug = FALSE) {

  method <- match.arg(method)

  if (is.null(renum$par_file) || !file.exists(renum$par_file))
    stop("RENUMF90 parameter file not found. Run renumf90() first.",
         call. = FALSE)

  # RENUMF90 copies the OPTION lines it is given into the parameter file, so
  # they are checked along with progsf90.options. par_content is what RENUMF90
  # wrote, not what is on disk now: every fit from a renum object rewrites
  # renf90.par in place with its own appended options, so the file also holds
  # whatever a previous gibbsf90_from_renum() asked for, which is not this
  # call's to refuse.
  refuse_hetres_int(c(renum$par_content, progsf90.options))
  refuse_late_missing(renum, progsf90.options)

  dir <- renum$dir
  bin_path <- breedR.getOption('breedR.bin')

  if (!check_progsf90(bin_path, quiet = TRUE))
    stop("BLUPF90+ binary not installed. See ?install_progsf90",
         call. = FALSE)

  # The parameter file as RENUMF90 wrote it, without an earlier call's options
  par_lines <- renum_parameters(renum)

  # Add method-specific options, and those for the scale of the response (#344)
  method_opts <- 'method VCE'
  if (method == 'em') method_opts <- c(method_opts, 'EM-REML')
  trait_var <- renum_trait_variances(
    c(par_lines, paste("OPTION", progsf90.options)), dir)
  scale_warned <- warn_response_scale(trait_var, method)
  method_opts <- c(method_opts, reml_scale_options(
    trait_var, method,
    c(sub("^ *OPTION +", "", par_lines, useBytes = TRUE), progsf90.options)))
  par_lines <- c(par_lines,
                  paste("OPTION", c("sol se", method_opts)),
                  if (!is.null(progsf90.options))
                    paste("OPTION", progsf90.options))

  # Write the updated parameter file
  writeLines(par_lines, file.path(dir, "renf90.par"))

  # Execute BLUPF90+
  blupf90_name <- progsf90_files(breedR.os.type())
  blupf90_src <- file.path(bin_path, blupf90_name)

  # Copy binary to working directory (DLL isolation)
  blupf90_bin <- file.path(dir, blupf90_name)
  file.copy(blupf90_src, blupf90_bin, overwrite = TRUE)

  cdir <- setwd(dir)
  on.exit({
    setwd(cdir)
    unlink(blupf90_bin)
  })

  if (!debug) {
    reml.out <- system2(file.path(".", blupf90_name),
                        input = 'renf90.par',
                        stdout = TRUE, stderr = TRUE)
  } else {
    cat("Parameter file:\n")
    cat(par_lines, sep = "\n")
    return(invisible(NULL))
  }

  if (!is.null(attr(reml.out, 'status'))) {
    stop("BLUPF90+ failed with exit code ",
         attr(reml.out, 'status'), ".\nOutput:\n",
         paste(utils::tail(reml.out, 20), collapse = "\n"),
         call. = FALSE)
  }

  writeLines(reml.out, file.path(dir, "blupf90.out"))
  check_records_read(reml.out, count_records("renf90.dat"), dir)
  if (!scale_warned) warn_component_scale(reml.out, trait_var, method)

  # Parse solutions
  sol_file <- file.path(dir, "solutions")
  result <- list()

  if (file.exists(sol_file)) {
    sol <- utils::read.table(sol_file, header = TRUE, row.names = NULL)
    names(sol) <- c("trait", "effect", "level", "solution",
                     if (ncol(sol) >= 5) "se")[seq_len(ncol(sol))]
    result$solutions <- sol
  }

  result$output <- reml.out
  result$method <- method
  result$renum <- renum

  return(result)
}
