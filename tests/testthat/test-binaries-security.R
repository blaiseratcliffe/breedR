### Tests for download-integrity hardening in binaries.R ###

context("Binary download integrity")

test_that("looks_like_executable accepts a valid PE header and rejects junk", {
  # A fake but structurally-valid Windows executable: "MZ" + padding > 1 KiB
  win <- tempfile(fileext = ".exe")
  writeBin(c(as.raw(c(0x4D, 0x5A)), as.raw(rep(0L, 2048))), win)
  expect_true(looks_like_executable(win, "windows"))
  expect_false(looks_like_executable(win, "linux"))   # wrong magic for ELF

  # A valid ELF header
  elf <- tempfile()
  writeBin(c(as.raw(c(0x7F, 0x45, 0x4C, 0x46)), as.raw(rep(0L, 2048))), elf)
  expect_true(looks_like_executable(elf, "linux"))

  # An HTML error page must be rejected
  html <- tempfile(fileext = ".exe")
  writeLines(rep("<html>404</html>", 100), html)
  expect_false(looks_like_executable(html, "windows"))

  # A file below the size floor is rejected even with the right magic
  tiny <- tempfile()
  writeBin(as.raw(c(0x4D, 0x5A)), tiny)
  expect_false(looks_like_executable(tiny, "windows"))
})

test_that("breedr_progsf90_repo validates the PROGSF90_URL scheme", {
  old <- Sys.getenv("PROGSF90_URL", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("PROGSF90_URL")
          else Sys.setenv(PROGSF90_URL = old))

  Sys.setenv(PROGSF90_URL = "https://example.org/x")
  expect_equal(breedr_progsf90_repo(), "https://example.org/x")

  Sys.setenv(PROGSF90_URL = "/local/mirror")
  expect_equal(breedr_progsf90_repo(), "/local/mirror")

  Sys.setenv(PROGSF90_URL = "http://insecure.example/x")
  expect_warning(breedr_progsf90_repo(), "insecure")

  Sys.setenv(PROGSF90_URL = "ftp://evil.example/x")
  expect_error(breedr_progsf90_repo(), "https")

  Sys.unsetenv("PROGSF90_URL")
  expect_match(breedr_progsf90_repo(), "^https://")
})

test_that("install_progsf90() defaults to the breedR.bin option, not an empty system.file() lookup", {
  ## Simulate the post-BREEDR_SKIP_INSTALL_BINARIES state by pointing the
  ## breedR.bin option at a directory that does not exist yet, without
  ## mocking system.file() itself (a mock that only resolves under
  ## pkgload::load_all() would leave the installed package unguarded; see
  ## check_progsf90()/install_renumf90() for the same option-based idiom).
  fresh_bin <- file.path(tempdir(), paste0("breedr_bin_", Sys.getpid()))
  old_bin <- breedR.getOption("breedR.bin")
  breedR.setOption("breedR.bin", fresh_bin)
  on.exit(breedR.setOption("breedR.bin", old_bin), add = TRUE)

  captured <- NULL
  local_mocked_bindings(
    retrieve_bin_direct = function(f, url, dest, platform = breedR.os.type()) {
      captured <<- dest
      TRUE
    },
    .package = "breedR"
  )

  install_progsf90()

  expect_false(identical(captured, ""))
  expect_equal(captured, fresh_bin)
})

test_that("retrieve_bin_direct raises the download timeout without lowering a higher setting", {
  old_opt <- options(timeout = 900)  # simulate a user who already raised it
  on.exit(options(old_opt))

  observed_timeout <- NULL
  local_mocked_bindings(
    download.file = function(url, destfile, ...) {
      observed_timeout <<- getOption("timeout")
      # write a minimal valid ELF header so looks_like_executable() accepts it
      writeBin(c(as.raw(c(0x7F, 0x45, 0x4C, 0x46)), as.raw(rep(0L, 2048))),
               destfile)
      0L
    },
    .package = "utils"
  )

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- retrieve_bin_direct("blupf90+", url = "https://example.org",
                              dest = dest, platform = "linux")

  expect_true(res)
  expect_gte(observed_timeout, 900)          # never lowered below the user's 900
  expect_equal(getOption("timeout"), 900)    # restored on exit
})

test_that("retrieve_bin_direct raises the default timeout to at least 600s", {
  old_opt <- options(timeout = 60)  # R's own default
  on.exit(options(old_opt))

  observed_timeout <- NULL
  local_mocked_bindings(
    download.file = function(url, destfile, ...) {
      observed_timeout <<- getOption("timeout")
      writeBin(c(as.raw(c(0x7F, 0x45, 0x4C, 0x46)), as.raw(rep(0L, 2048))),
               destfile)
      0L
    },
    .package = "utils"
  )

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  retrieve_bin_direct("blupf90+", url = "https://example.org",
                       dest = dest, platform = "linux")

  expect_gte(observed_timeout, 600)
  expect_equal(getOption("timeout"), 60)     # restored on exit
})


### Retry with the UGA server's missing intermediate certificate (#116) ###

## The first line of the body of the shipped intermediate (SSL.com TLS Issuing
## RSA CA R1), to recognise a bundle that contains it without relying on the
## constant under test.
r1_line <- "MIIGAjCCA+qgAwIBAgIQJrn/5Flvph4a8hxj1nJ0ijANBgkqhkiG9w0BAQsFADBO"

cert_status <- "SSL peer certificate or SSH remote key was not OK"

## A PEM block with a base64 body wrapped at 64 characters, as in system
## bundles.
pem_block <- function(b64)
  c("-----BEGIN CERTIFICATE-----",
    regmatches(b64, gregexpr(".{1,64}", b64))[[1]],
    "-----END CERTIFICATE-----")

## A CA bundle with an unrelated certificate (identified by `marker`) and,
## optionally, SSL.com's root.
fake_ca_bundle <- function(with_root, marker = "SYSTEM") {
  path <- tempfile(fileext = ".pem")
  writeLines(c(pem_block(paste0("MIIB", marker, "AAAA")),
               if (with_root) pem_block(uga_root_b64)), path)
  path
}

bundle_has <- function(path, text)
  nzchar(path) && file.exists(path) &&
  any(grepl(text, readLines(path, warn = FALSE), fixed = TRUE))

## Mocks utils::download.file as libcurl behaves against the UGA server: a
## certificate failure (a warning with the status, then "cannot open URL")
## unless CURL_CA_BUNDLE names a file that contains the intermediate. On
## success it writes a minimal ELF header. `state` records each call and the
## bundle it saw.
fake_curl <- function(state,
                      accept = function(bundle) bundle_has(bundle, r1_line),
                      status = function(n) cert_status) {
  state$n <- 0L
  state$bundles <- character()
  function(url, destfile, ...) {
    state$n <- state$n + 1L
    bundle <- Sys.getenv("CURL_CA_BUNDLE")
    state$bundles <- c(state$bundles, bundle)
    state$bundle_text <- c(state$bundle_text,
                           list(if (nzchar(bundle) && file.exists(bundle))
                             readLines(bundle, warn = FALSE)))
    if (!accept(bundle)) {
      warning(sprintf("URL '%s': status was '%s'", url, status(state$n)))
      stop(sprintf("cannot open URL '%s'", url))
    }
    writeBin(c(as.raw(c(0x7F, 0x45, 0x4C, 0x46)), as.raw(rep(0L, 2048))),
             destfile)
    0L
  }
}

## Evaluates expr, collecting (and muffling) its warnings.
collect_warnings <- function(expr) {
  ws <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    ws[[length(ws) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = ws,
       messages = vapply(ws, conditionMessage, character(1)))
}

restore_ca_bundle <- function(old)
  if (is.na(old)) Sys.unsetenv("CURL_CA_BUNDLE") else
    Sys.setenv(CURL_CA_BUNDLE = old)

test_that("a certificate failure is retried with the intermediate added (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_true(res$value)
  expect_equal(state$n, 2L)
  expect_length(res$warnings, 0)
  expect_true(is.na(Sys.getenv("CURL_CA_BUNDLE", unset = NA)))
  ## the retry bundle extends the system bundle, and is removed afterwards
  expect_equal(state$bundles[1], "")
  expect_true(any(grepl("MIIBSYSTEMAAAA", state$bundle_text[[2]], fixed = TRUE)))
  expect_false(file.exists(state$bundles[2]))
})

test_that("the retry extends a user's CURL_CA_BUNDLE and restores it (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  on.exit(restore_ca_bundle(old), add = TRUE)

  user_bundle <- fake_ca_bundle(with_root = TRUE, marker = "USER")
  system_bundle <- fake_ca_bundle(with_root = TRUE)
  Sys.setenv(CURL_CA_BUNDLE = user_bundle)

  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_true(res$value)
  expect_equal(state$n, 2L)
  expect_equal(state$bundles[1], user_bundle)
  retry <- state$bundle_text[[2]]
  expect_true(any(grepl("MIIBUSERAAAA", retry, fixed = TRUE)))
  expect_false(any(grepl("MIIBSYSTEMAAAA", retry, fixed = TRUE)))
  expect_true(any(grepl(r1_line, retry, fixed = TRUE)))
  expect_equal(Sys.getenv("CURL_CA_BUNDLE"), user_bundle)
})

test_that("a retry that also fails warns as today, with a pointer (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  ## libcurl before 7.62 words the certificate failure differently; use it on
  ## the second attempt to tell the two attempts' warnings apart.
  old_status <- "Peer certificate cannot be authenticated with given CA certificates"
  state <- new.env()
  local_mocked_bindings(
    download.file = fake_curl(state, accept = function(bundle) FALSE,
                              status = function(n) if (n == 1L) cert_status
                                                   else old_status),
    .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_false(res$value)
  expect_equal(state$n, 2L)
  expect_length(res$warnings, 2)
  expect_equal(res$messages[1],
               paste0("URL 'https://example.org/blupf90+': status was '",
                      old_status, "'"))
  expect_match(deparse(conditionCall(res$warnings[[1]]))[1], "download.file")
  expect_match(res$messages[2],
               "^Download of blupf90\\+ failed: cannot open URL 'https://example.org/blupf90\\+'")
  expect_match(res$messages[2], "docs/linux.md", fixed = TRUE)
  expect_true(is.na(Sys.getenv("CURL_CA_BUNDLE", unset = NA)))
  expect_false(file.exists(state$bundles[2]))
  expect_false(file.exists(file.path(dest, "blupf90+")))
})

test_that("no retry when the system bundle lacks SSL.com's root (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  system_bundle <- fake_ca_bundle(with_root = FALSE)
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_false(res$value)
  expect_equal(state$n, 1L)
  expect_length(res$warnings, 2)
  expect_equal(res$messages[1],
               paste0("URL 'https://example.org/blupf90+': status was '",
                      cert_status, "'"))
  expect_match(res$messages[2],
               "^Download of blupf90\\+ failed: cannot open URL 'https://example.org/blupf90\\+'")
  expect_match(res$messages[2], "docs/linux.md", fixed = TRUE)
})

test_that("a failure other than the certificate is not retried and warns as today (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  state <- new.env()
  local_mocked_bindings(
    download.file = fake_curl(state, accept = function(bundle) FALSE,
                              status = function(n) "Couldn't resolve host name"),
    .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_false(res$value)
  expect_equal(state$n, 1L)
  expect_equal(res$messages, c(
    "URL 'https://example.org/blupf90+': status was 'Couldn't resolve host name'",
    "Download of blupf90+ failed: cannot open URL 'https://example.org/blupf90+'"))
})

test_that("no retry when R runs on Windows (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "windows",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_false(res$value)
  expect_equal(state$n, 1L)
})

test_that("a warning from a successful download is still raised (#116)", {
  local_mocked_bindings(
    download.file = function(url, destfile, ...) {
      warning("downloaded length 2052 != reported length 4096")
      writeBin(c(as.raw(c(0x7F, 0x45, 0x4C, 0x46)), as.raw(rep(0L, 2048))),
               destfile)
      0L
    },
    .package = "utils")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_true(res$value)
  expect_equal(res$messages,
               "downloaded length 2052 != reported length 4096")
})

test_that("is_certificate_failure() recognises libcurl's certificate errors (#116)", {
  w <- function(status)
    list(simpleWarning(sprintf("URL 'https://x/y': status was '%s'", status)))
  expect_true(is_certificate_failure(w(cert_status)))
  expect_true(is_certificate_failure(
    w("Peer certificate cannot be authenticated with given CA certificates")))
  expect_false(is_certificate_failure(w("Couldn't resolve host name")))
  expect_false(is_certificate_failure(
    w("Problem with the SSL CA cert (path? access rights?)")))
  expect_false(is_certificate_failure(list()))
})

test_that("the shipped certificates are well formed (#116)", {
  expect_type(uga_intermediate_pem, "character")
  expect_equal(sum(grepl("BEGIN CERTIFICATE", uga_intermediate_pem)), 1L)
  expect_equal(sum(grepl("END CERTIFICATE", uga_intermediate_pem)), 1L)
  expect_equal(uga_intermediate_pem[1], "-----BEGIN CERTIFICATE-----")
  expect_equal(uga_intermediate_pem[length(uga_intermediate_pem)],
               "-----END CERTIFICATE-----")
  expect_equal(uga_intermediate_pem[2], r1_line)

  expect_type(uga_root_b64, "character")
  expect_length(uga_root_b64, 1L)
  expect_gt(nchar(uga_root_b64), 1000)
  expect_match(uga_root_b64, "^[A-Za-z0-9+/]+=*$")
})

test_that("a retry whose bundle cannot be built falls back to the first failure (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  Sys.unsetenv("CURL_CA_BUNDLE")
  on.exit(restore_ca_bundle(old), add = TRUE)

  ## The bundle chosen for the retry is gone by the time it is copied.
  gone <- tempfile(fileext = ".pem")
  temp_bundles <- function() list.files(tempdir(), "^breedR-ca-")
  before <- temp_bundles()
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        trusted_ca_bundle = function() gone,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_false(res$value)
  expect_equal(state$n, 1L)
  expect_length(res$warnings, 2)
  expect_equal(res$messages[1],
               paste0("URL 'https://example.org/blupf90+': status was '",
                      cert_status, "'"))
  expect_match(res$messages[2],
               "^Download of blupf90\\+ failed: cannot open URL 'https://example.org/blupf90\\+'")
  expect_match(res$messages[2], "docs/linux.md", fixed = TRUE)
  expect_true(is.na(Sys.getenv("CURL_CA_BUNDLE", unset = NA)))
  expect_equal(temp_bundles(), before)
})

test_that("an empty CURL_CA_BUNDLE is treated as unset, and kept as it was (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  on.exit(restore_ca_bundle(old), add = TRUE)

  ## On Windows, setting a variable to "" unsets it, so there the variable is
  ## unset before and after; elsewhere it is set but empty before and after.
  Sys.setenv(CURL_CA_BUNDLE = "")
  before <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_true(res$value)
  expect_equal(state$n, 2L)
  expect_true(any(grepl("MIIBSYSTEMAAAA", state$bundle_text[[2]], fixed = TRUE)))
  expect_identical(Sys.getenv("CURL_CA_BUNDLE", unset = NA), before)
  if (.Platform$OS.type != "windows")
    expect_identical(Sys.getenv("CURL_CA_BUNDLE", unset = NA), "")
})

test_that("a CURL_CA_BUNDLE naming a missing file falls back to the system bundle (#116)", {
  old <- Sys.getenv("CURL_CA_BUNDLE", unset = NA)
  on.exit(restore_ca_bundle(old), add = TRUE)

  missing_bundle <- tempfile(fileext = ".pem")
  Sys.setenv(CURL_CA_BUNDLE = missing_bundle)

  system_bundle <- fake_ca_bundle(with_root = TRUE)
  state <- new.env()
  local_mocked_bindings(download.file = fake_curl(state), .package = "utils")
  local_mocked_bindings(breedR.os = function(type) type == "linux",
                        system_ca_bundles = function() system_bundle,
                        .package = "breedR")

  dest <- tempfile()
  on.exit(unlink(dest, recursive = TRUE), add = TRUE)
  res <- collect_warnings(
    retrieve_bin_direct("blupf90+", url = "https://example.org",
                        dest = dest, platform = "linux"))

  expect_true(res$value)
  expect_equal(state$n, 2L)
  expect_true(any(grepl("MIIBSYSTEMAAAA", state$bundle_text[[2]], fixed = TRUE)))
  expect_equal(Sys.getenv("CURL_CA_BUNDLE"), missing_bundle)
})
