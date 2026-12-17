### Integration: postgsf90() returns the window segments postGSf90 writes (#233) ###

## postGSf90 1.89 writes the windows it used for windows_variance to a file
## named windows_segments. breedR read windows_segment, so $window_segments was
## never returned and the file was never cleaned up before a later call.

context("postgsf90() window segments (#233)")

set.seed(233)
ws_dat <- globulus[1:300, ]
ws_ids <- ws_dat$self[1:60]
ws_nsnp <- 200L
ws_snp <- file.path(tempdir(), "test_postgs_winseg_snp.txt")
write_snp_file(matrix(sample(0:2, 60 * ws_nsnp, replace = TRUE,
                             prob = c(.25, .5, .25)), 60),
               ids = ws_ids, file = ws_snp)
file.remove(list.files(dirname(ws_snp), pattern = "_XrefID$",
                       full.names = TRUE))

test_that("postgsf90() returns the windows_segments file and removes it before a later call (#233)", {
  res <- suppressMessages(
    remlf90(phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3], id = 'self'),
            genomic = list(snp_file = ws_snp, verify_parentage = 0L,
                           save_ginverse = TRUE),
            data = ws_dat))
  d <- res$reml$dir

  w <- postgsf90(res, windows_variance = 10)
  f <- file.path(d, "windows_segments")
  expect_true(file.exists(f))
  ## the file, read here field by field: one row per line, every field
  lines <- readLines(f)
  fields <- strsplit(trimws(lines), " +")
  expect_identical(NROW(w$window_segments), length(lines))
  expect_identical(do.call(paste, lapply(w$window_segments, as.character)),
                   vapply(fields, paste, "", collapse = " "))
  ## moving windows of 10: one starting at every SNP, shrinking at the end
  expect_identical(w$window_segments$start_snp, seq_len(ws_nsnp))
  expect_identical(w$window_segments$end_snp,
                   pmin(seq_len(ws_nsnp) + 9L, ws_nsnp))

  ## a later call without windows: postGSf90 writes no windows_segments, and
  ## the earlier call's is gone
  p <- postgsf90(res)
  expect_false(file.exists(f))
  expect_null(p$window_segments)
})
