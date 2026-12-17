### Integration: postgsf90() after an earlier call on the same model (#237) ###

## postGSf90 1.89 stops with exit status 0 and no "ERROR:" line, writing no
## SNP results, on which_weight = 99 ("Parser function error in custom SNP
## variance") and on a chrinfo file that does not exist. A call like that,
## after one that succeeded, returned the earlier call's snp_sol, chrsnp and
## snp_pred as its own.

context("postgsf90() after an earlier call (#237)")

set.seed(237)
st_dat <- globulus[1:300, ]
st_ids <- st_dat$self[1:60]
st_nsnp <- 200
st_snp <- file.path(tempdir(), "test_postgs_stale_snp.txt")
write_snp_file(matrix(sample(0:2, 60 * st_nsnp, replace = TRUE,
                             prob = c(.25, .5, .25)), 60),
               ids = st_ids, file = st_snp)
file.remove(list.files(dirname(st_snp), pattern = "_XrefID$",
                       full.names = TRUE))

test_that("a postGSf90 run that stops cleanly after a successful one is an error (#237)", {
  res <- suppressMessages(
    remlf90(phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3], id = 'self'),
            genomic = list(snp_file = st_snp, verify_parentage = 0L,
                           save_ginverse = TRUE),
            data = st_dat))
  d <- res$reml$dir

  first <- postgsf90(res, windows_variance = 10)
  expect_equal(nrow(first$snp_sol), st_nsnp)

  for (args in list(list(which_weight = 99),
                    list(extra_options = "chrinfo no_such_file"))) {
    expect_error(do.call(postgsf90, c(list(res), args)),
                 "postGSf90 failed to produce valid SNP solutions")
    ## nothing of the first call is left to be taken for this one's
    expect_false(any(file.exists(file.path(d, c("snp_sol", "chrsnp",
                                                "snp_pred")))))
  }

  ## and a later call that works returns what its own run wrote, the same SNP
  ## effects as the first call (they do not depend on the options)
  again <- postgsf90(res)
  sol <- utils::read.table(file.path(d, "snp_sol"), header = TRUE)
  expect_equal(again$snp_sol$solution, sol$snp_effect)
  expect_equal(again$snp_sol$solution, first$snp_sol$solution)
  expect_identical(again$snp_pred, readLines(file.path(d, "snp_pred")))
})
