### Functions to download and install BLUPF90 binary dependencies ###

## UGA platform directory names for download URLs
uga_platform_dir <- function(platform = breedR.os.type()) {
  switch(platform,
         windows = "Windows",
         linux = "Linux",
         mac = "Mac_OSX",
         stop("Unsupported platform: ", platform))
}

#' Default repository for BLUPF90 binaries
#'
#' Returns the UGA download URL. Can be overridden with the
#' PROGSF90_URL environment variable.
breedr_progsf90_repo <- function() {
  url <- Sys.getenv("PROGSF90_URL")
  if (!nchar(url))
    return("https://nce.ads.uga.edu/html/projects/programs")

  ## A user-supplied origin feeds straight into download-then-execute, so make
  ## insecure or unexpected transports explicit. https and local paths (bare
  ## path or file://) are allowed; http is warned about; any other remote
  ## scheme is rejected.
  if (grepl("^https://", url, ignore.case = TRUE) ||
      grepl("^file://", url, ignore.case = TRUE) ||
      !grepl("^[a-z][a-z0-9+.-]*://", url, ignore.case = TRUE)) {
    ## https, file://, or a local path: accepted
  } else if (grepl("^http://", url, ignore.case = TRUE)) {
    warning("PROGSF90_URL uses insecure http://; BLUPF90 binaries will be ",
            "downloaded over an unauthenticated channel.", call. = FALSE)
  } else {
    stop("PROGSF90_URL must use https:// or a local path; got: ", url,
         call. = FALSE)
  }
  return(url)
}


## Sanity check that a downloaded file is a native executable for the target
## platform, not an HTML error page or a truncated download. Authenticity cannot
## be verified without published checksums, but a magic-byte + minimum-size check
## catches the common failure of saving a non-binary and then making it
## executable and running it.
looks_like_executable <- function(path, platform = breedR.os.type()) {
  if (!file.exists(path) || file.info(path)$size < 1024)
    return(FALSE)
  magic <- readBin(path, what = "raw", n = 4L)
  if (length(magic) < 4L)
    return(FALSE)
  m <- as.integer(magic)
  switch(platform,
         windows = all(m[1:2] == c(0x4D, 0x5A)),           # "MZ" (PE)
         linux   = all(m      == c(0x7F, 0x45, 0x4C, 0x46)), # ELF
         mac     = any(vapply(
           list(c(0xFE, 0xED, 0xFA, 0xCE), c(0xFE, 0xED, 0xFA, 0xCF),
                c(0xCF, 0xFA, 0xED, 0xFE), c(0xCE, 0xFA, 0xED, 0xFE),
                c(0xCA, 0xFE, 0xBA, 0xBE)),  # Mach-O / universal
           function(sig) all(m == sig), logical(1))),
         TRUE)  # unknown platform: do not block
}


## Return the expected filename of the BLUPF90+ binary by platform.
## BLUPF90+ replaces the standalone remlf90 and airemlf90 programs.
progsf90_files <- function(os = breedR.os.type(),
                           compressed = FALSE) {
  if (compressed) return(character(0))  # no longer using archives
  ans <- "blupf90+"
  if (os == 'windows') ans <- paste0(ans, ".exe")
  return(ans)
}


#' Checks installation of BLUPF90+ binary
#'
#' Checks whether the BLUPF90+ binary is installed in the right directory.
#' If not, allows calling the installer.
#'
#' @param path directory to check for the presence of binaries. Default is
#'   defined in the package options, and it depends on the platform.
#' @param platform Either "linux", "windows" or "mac". Default is
#'   current platform.
#' @param quiet if TRUE, it won't ask whether to install missing binaries.
#' @export
check_progsf90 <- function(path = breedR.getOption('breedR.bin'),
                           platform = breedR.os.type(),
                           quiet = !interactive() ) {

  bin.list <- progsf90_files(platform, compressed = FALSE)

  check <- FALSE
  if (file.exists(path)) {
    check <- all(bin.list %in% list.files(path))
  }

  if (!check && !quiet) {
    message('Binary dependencies missing.',
            '\nWould you like to install them?\t')
    if (utils::menu(c("Yes", "No")) == 1) {
      install_progsf90(dest = path, platform = platform)
      check <- check_progsf90(path, platform, quiet)
    }
  }

  return(invisible(check))
}

#' Install BLUPF90+ binary
#'
#' Downloads the BLUPF90+ unified binary from the UGA BLUPF90 distribution.
#'
#' On Linux, most of the binaries additionally require the Intel MKL and
#' OpenMP runtime libraries (\code{libmkl_intel_lp64.so.2},
#' \code{libmkl_intel_thread.so.2}, \code{libmkl_core.so.2},
#' \code{libiomp5.so}), which this function does not install. See
#' \url{https://github.com/blaiseratcliffe/breedR/blob/main/docs/linux.md}
#' for how to obtain them (e.g. from Intel's PyPI wheels) and put them on
#' \code{LD_LIBRARY_PATH}. The UGA server does not send the intermediate
#' certificate of its chain, so on Linux the download fails with an SSL
#' certificate error. breedR then retries it once with that intermediate
#' added, if the system's CA bundle already contains the root that signed it
#' (SSL.com TLS RSA Root CA 2022). The retry changes neither the system's
#' trust store nor \code{CURL_CA_BUNDLE}. If the download still fails, for
#' example because UGA has changed certificate authority, the same page shows
#' how to add the intermediate by hand
#' (\url{https://github.com/blaiseratcliffe/breedR/issues/116}).
#'
#' @param url base URL for the BLUPF90 program repository.
#' @param dest destination directory for the binary. Default is 'bin' under
#'   the current installation dir.
#' @param platform what version of the binary to install. Default is
#'   current platform.
#' @param arch Either "32" or "64". Coerced to string if necessary.
#' @param quiet logical. Whether not to display messages.
#' @export
install_progsf90 <- function(
  url      = breedr_progsf90_repo(),
  dest     = breedR.getOption('breedR.bin'),
  platform = breedR.os.type(),
  arch     = breedR.os.32or64bit(),
  quiet    = !interactive()
) {
  execs <- progsf90_files(platform, compressed = FALSE)
  f.url <- file.path(url, uga_platform_dir(platform), paste0(arch, "bit"))

  res <- vapply(execs, function(f) {
    retrieve_bin_direct(f, url = f.url, dest = dest, platform = platform)
  }, logical(1))

  return(res)
}


### Auxiliary program binary management ###

## Return expected filenames for auxiliary programs by platform.
## Includes genomic programs (preGSf90, postGSf90) and data
## preparation (renumf90).
genomic_program_files <- function(os = breedR.os.type()) {
  progs <- c("preGSf90", "postGSf90", "predf90",
             "validationf90", "predictf90", "seekparentf90",
             "gibbsf90+", "postgibbsf90", "qcf90")
  if (os == 'windows') progs <- paste0(progs, ".exe")
  return(progs)
}

## Return expected filename for renumf90 by platform
renumf90_file <- function(os = breedR.os.type()) {
  f <- "renumf90"
  if (os == 'windows') f <- paste0(f, ".exe")
  return(f)
}

#' Check installation of renumf90 binary
#'
#' @param path directory to check for the binary.
#' @param platform Either "linux", "windows" or "mac".
#' @param quiet if TRUE, won't prompt to install.
#' @return Logical (invisible).
#' @export
check_renumf90 <- function(
  path = breedR.getOption('breedR.bin'),
  platform = breedR.os.type(),
  quiet = !interactive()
) {
  bin <- renumf90_file(platform)
  check <- file.exists(path) && bin %in% list.files(path)

  if (!check && !quiet) {
    message('renumf90 binary missing.\nWould you like to install it?\t')
    if (utils::menu(c("Yes", "No")) == 1) {
      install_renumf90(dest = path, platform = platform)
      check <- check_renumf90(path, platform, quiet = TRUE)
    }
  }
  return(invisible(check))
}

#' Install renumf90 binary
#'
#' Downloads renumf90 from the UGA BLUPF90 distribution.
#'
#' @param url base URL for the BLUPF90 program repository.
#' @param dest destination directory.
#' @param platform Either "linux", "windows", or "mac".
#' @param arch Either "32" or "64".
#' @param quiet logical.
#' @return Logical indicating success.
#' @export
install_renumf90 <- function(
  url      = breedr_progsf90_repo(),
  dest     = breedR.getOption('breedR.bin'),
  platform = breedR.os.type(),
  arch     = breedR.os.32or64bit(),
  quiet    = !interactive()
) {
  f <- renumf90_file(platform)
  f.url <- file.path(url, uga_platform_dir(platform), paste0(arch, "bit"))
  retrieve_bin_direct(f, url = f.url, dest = dest, platform = platform)
}

#' Check installation of genomic program binaries
#'
#' Checks whether preGSf90 and postGSf90 are installed. If not, allows
#' calling the installer. These programs are optional and only needed for
#' genomic selection (ssGBLUP) and genome-wide association (ssGWAS).
#'
#' @param path directory to check for the presence of binaries. Default is
#'   defined in the package options.
#' @param platform Either "linux", "windows" or "mac". Default is
#'   current platform.
#' @param quiet if TRUE, it won't ask whether to install missing binaries.
#' @return Logical (invisible) indicating whether binaries are present.
#' @export
check_genomic_programs <- function(
  path = breedR.getOption('breedR.bin'),
  platform = breedR.os.type(),
  quiet = !interactive()
) {
  bin.list <- genomic_program_files(platform)

  check <- FALSE
  if (file.exists(path)) {
    check <- all(bin.list %in% list.files(path))
  }

  if (!check && !quiet) {
    message('Genomic program binaries (preGSf90, postGSf90) missing.',
            '\nWould you like to install them?\t')
    if (utils::menu(c("Yes", "No")) == 1) {
      install_genomic_programs(dest = path, platform = platform)
      check <- check_genomic_programs(path, platform, quiet = TRUE)
    }
  }

  return(invisible(check))
}

#' Install genomic program binaries
#'
#' Downloads preGSf90 and postGSf90 from the UGA BLUPF90 distribution.
#'
#' @param url base URL for the BLUPF90 program repository.
#' @param dest destination directory for the binaries.
#' @param platform Either "linux", "windows", or "mac". Default is
#'   current platform.
#' @param arch Either "32" or "64".
#' @param quiet logical. Whether not to display messages.
#' @return Named logical vector indicating success for each program.
#' @export
install_genomic_programs <- function(
  url      = breedr_progsf90_repo(),
  dest     = breedR.getOption('breedR.bin'),
  platform = breedR.os.type(),
  arch     = breedR.os.32or64bit(),
  quiet    = !interactive()
) {
  execs <- genomic_program_files(platform)
  f.url <- file.path(url, uga_platform_dir(platform), paste0(arch, "bit"))

  res <- vapply(execs, function(f) {
    retrieve_bin_direct(f, url = f.url, dest = dest, platform = platform)
  }, logical(1))

  return(res)
}


### The UGA server's missing intermediate certificate (issue #116) ###

## nce.ads.uga.edu sends only its own certificate, not the intermediate that
## links it to a trusted root. Browsers and Windows fetch a missing
## intermediate themselves; OpenSSL-based libcurl on Linux does not, so
## download.file() fails with a certificate error. retrieve_bin_direct() then
## retries once with the system's CA bundle plus this intermediate, but only
## when that bundle already contains the root that signed it (uga_root_b64):
## the retry trusts nothing the system does not already trust.
##
## These two constants live here, not in inst/, because src/install.libs.R
## sources this file on its own before inst/ is installed.
##
## Updating: the intermediate must chain to a root in Mozilla's CA bundle.
## Check with `openssl verify -CAfile root.pem intermediate.pem` (it must
## print OK) and update both constants together.

## Subject:  C=US, O=SSL Corporation, CN=SSL.com TLS Issuing RSA CA R1
## Issuer:   C=US, O=SSL Corporation, CN=SSL.com TLS RSA Root CA 2022
## Validity: 2022-10-21 to 2032-10-18
## Serial:   26B9FFE4596FA61E1AF21C63D672748A
## SHA-256:  BF:BC:39:E9:FA:2B:84:C9:A9:23:37:E2:34:4E:E2:38:
##           1D:8D:3D:3A:E8:EA:75:EF:4E:48:E5:80:7E:D8:0C:69
## Source:   http://cert.ssl.com/SSL.com-TLS-I-RSA-R1.cer
uga_intermediate_pem <- c(
  "-----BEGIN CERTIFICATE-----",
  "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",
  "iTZinEPk",
  "-----END CERTIFICATE-----")

## The base64 body (no header, footer or whitespace) of the root that signed
## the intermediate, as in Mozilla's CA bundle of 2026-12-03.
## Subject:  C=US, O=SSL Corporation, CN=SSL.com TLS RSA Root CA 2022
## Validity: 2022-08-25 to 2046-08-19
## Serial:   6FBEDAAD73BD0840E28B4DBED4F75B91
## SHA-256:  8F:AF:7D:2E:2C:B4:70:9B:B8:E0:B3:36:66:BF:75:A5:
##           DD:45:B5:DE:48:0F:8E:A8:D4:BF:E6:BE:BC:17:F2:ED
uga_root_b64 <- paste0(
  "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",
  "98OwoX6EyneSMSy4kLGCenROmxMmtNVQZlR4rmA=")

## One download.file() call with retrieve_bin_direct()'s arguments. Its
## warnings are collected (and muffled) rather than raised, so that the
## caller can tell a certificate failure apart and raise the warnings of the
## attempt it keeps. Returns the error (NULL on success) and the warnings.
download_bin_once <- function(url, destf) {
  ws <- list()
  out <- tryCatch(
    withCallingHandlers(
      utils::download.file(
        url = url,
        destfile = destf,
        mode = 'wb',
        cacheOK = FALSE,
        quiet = TRUE
      ),
      warning = function(w) {
        ws[[length(ws) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    ),
    error = identity
  )
  list(error = if (inherits(out, 'error')) out, warnings = ws)
}

## Whether download.file()'s warnings report that the server's certificate
## could not be verified: libcurl's text for its error 60, from 7.62 on and
## before it.
is_certificate_failure <- function(warnings) {
  msgs <- vapply(warnings, conditionMessage, character(1))
  any(grepl("SSL peer certificate|Peer certificate cannot be authenticated",
            msgs))
}

## Usual locations of the system CA bundle: Debian/Ubuntu, Fedora/RHEL,
## openSUSE, and Alpine/Arch/macOS.
system_ca_bundles <- function() {
  c("/etc/ssl/certs/ca-certificates.crt", "/etc/pki/tls/certs/ca-bundle.crt",
    "/etc/ssl/ca-bundle.pem", "/etc/ssl/cert.pem")
}

## The CA bundle that a retry may extend: the user's CURL_CA_BUNDLE if it
## names a file, otherwise the first system bundle found. NA unless that
## bundle contains the root that signed uga_intermediate_pem.
trusted_ca_bundle <- function() {
  user <- Sys.getenv("CURL_CA_BUNDLE")
  candidates <- if (nzchar(user) && utils::file_test("-f", user)) user
                else system_ca_bundles()
  base <- candidates[utils::file_test("-f", candidates)][1]
  if (is.na(base))
    return(NA_character_)
  txt <- tryCatch(readLines(base, warn = FALSE), error = function(e) "")
  if (grepl(uga_root_b64, gsub("[[:space:]]", "", paste(txt, collapse = "")),
            fixed = TRUE))
    base
  else
    NA_character_
}

## Evaluates expr with CURL_CA_BUNDLE naming a temporary copy of the bundle
## `base` with uga_intermediate_pem appended. The variable and the file are
## restored and removed on exit.
with_uga_ca_bundle <- function(base, expr) {
  bundle <- tempfile("breedR-ca-", fileext = ".pem")
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  on.exit({
    if (is.na(old)) Sys.unsetenv("CURL_CA_BUNDLE")
    else Sys.setenv(CURL_CA_BUNDLE = old)
    unlink(bundle)
  })
  writeLines(c(readLines(base, warn = FALSE), uga_intermediate_pem), bundle)
  Sys.setenv(CURL_CA_BUNDLE = bundle)
  expr
}


## Download a raw executable (no decompression needed).
## Sets execute permissions on Unix platforms.
retrieve_bin_direct <- function(f, url, dest, platform = breedR.os.type()) {
  destf <- file.path(dest, f)
  if (!file.exists(dest))
    dir.create(dest, recursive = TRUE)

  # The UGA server is slow enough that R's default 60s download.file()
  # timeout truncates the larger binaries (issue #69). Raise it for the
  # duration of this download only, never lowering a user's own higher
  # setting (R's own download.file docs recommend this exact pattern).
  op <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(op))

  res <- download_bin_once(file.path(url, f), destf)

  # The UGA server leaves out the intermediate certificate of its chain
  # (issue #116). After a certificate failure, retry once with it added, if
  # the system already trusts the root that signed it. Not on Windows, where
  # the system fetches missing intermediates itself. If the retry's bundle
  # cannot be built (the bundle became unreadable, or tempdir() is not
  # writable), keep the first attempt's failure.
  if (!is.null(res$error) && is_certificate_failure(res$warnings) &&
      !breedR.os("windows")) {
    base <- trusted_ca_bundle()
    if (!is.na(base))
      res <- tryCatch(
        suppressWarnings(
          with_uga_ca_bundle(base, download_bin_once(file.path(url, f), destf))),
        error = function(e) res)
  }

  # Raise the warnings of the attempt kept, as download.file() would have.
  for (w in res$warnings) warning(w)

  if (!is.null(res$error)) {
    msg <- conditionMessage(res$error)
    if (is_certificate_failure(res$warnings))
      msg <- paste0(msg, ". The server's certificate could not be verified; ",
                    "see https://github.com/blaiseratcliffe/breedR/blob/main/docs/linux.md")
    warning("Download of ", f, " failed: ", msg)
    unlink(destf)
    return(FALSE)
  }

  # Verify the download is a native executable before trusting/executing it.
  # Catches HTML error pages and truncated files saved with a 200 status.
  if (!looks_like_executable(destf, platform)) {
    warning("Downloaded file ", f, " is not a valid ", platform,
            " executable (possibly an error page); discarding.")
    unlink(destf)
    return(FALSE)
  }

  # Set execute permissions on Unix
  if (.Platform$OS.type == "unix") {
    Sys.chmod(destf, mode = "0755")
  }

  return(file.exists(destf) && file.info(destf)$size > 0)
}
