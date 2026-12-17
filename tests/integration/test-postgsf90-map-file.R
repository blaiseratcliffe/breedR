### Integration: postgsf90() with the SNP map given at fit time (#222) ###

## The map given at fit time never reached postGSf90 1.89, which then gave
## every SNP chromosome 1, position 1 and made one window of all of them. A
## map that did reach it was renamed OPTION chrinfo, which 1.89 refuses: it
## writes no SNP results.
##
## Checked against the map file as this test reads it, not through breedR.
## postGSf90 1.89 pairs map row k with SNP column k of the genotype file (it
## does not use SNP_ID to pair them), keeps one snp_sol row per SNP column in
## that order, and numbers SNPs (snp_sol$snp, the start_snp and end_snp of
## window_segments) in the order of the map sorted by chromosome and position;
## the map here is sorted, so that number is also the SNP column. The
## windows_variance file names the first and last SNP of a window by SNP_ID.

context("postgsf90() with a map_file (#222)")

set.seed(222)
mf_dat <- globulus[1:300, ]
mf_ids <- mf_dat$self[1:60]
mf_nsnp <- 200L
mf_G <- matrix(sample(0:2, 60 * mf_nsnp, replace = TRUE,
                      prob = c(.25, .5, .25)), 60)
## monomorphic, so preGSf90's QC drops them
mf_G[, c(5L, 150L)] <- 0L
mf_snp <- file.path(tempdir(), "test_postgs_map_snp.txt")
write_snp_file(mf_G, ids = mf_ids, file = mf_snp)
file.remove(list.files(dirname(mf_snp), pattern = "_XrefID$",
                       full.names = TRUE))
## two chromosomes of 100 SNPs, 50 kb apart
mf_map <- file.path(tempdir(), "test_postgs_map_map.txt")
writeLines(c("SNP_ID CHR POS",
             sprintf("rs%03d %d %d", seq_len(mf_nsnp), rep(1:2, each = 100),
                     rep(seq(10000L, by = 50000L, length.out = 100), 2))),
           mf_map)
map <- utils::read.table(mf_map, header = TRUE)

mf_fit <- function(...)
  suppressMessages(
    remlf90(phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3], id = 'self'),
            genomic = list(snp_file = mf_snp, map_file = mf_map,
                           verify_parentage = 0L, save_ginverse = TRUE),
            data = mf_dat, ...))

chr_of <- function(x) sub("_.*", "", x)

test_that("postGSf90 places each SNP where the fit's map does (#222)", {
  res <- mf_fit()
  ## preGSf90 dropped the two monomorphic SNPs
  expect_identical(res$genomic$excluded_snp$snp, c(5L, 150L))

  gw <- postgsf90(res, windows_variance_mbp = 1, snp_p_value = TRUE)

  ## Before #222 postGSf90 was handed no map line ("Map file is not provided").
  par <- readLines(file.path(res$reml$dir, "parameters_postgs"))
  expect_identical(grep("^OPTION (map_file|chrinfo)\\b", par, value = TRUE),
                   paste("OPTION map_file", basename(mf_map)))

  ## one row per SNP column, each with that column's map row. Before #222 every
  ## chr and pos was 1.
  s <- gw$snp_sol
  expect_identical(nrow(s), mf_nsnp)
  expect_identical(s$chr, map$CHR)
  expect_identical(s$pos, map$POS)
  ## the SNPs QC dropped keep their place, with no effect
  expect_equal(s$solution[c(5L, 150L)], c(0, 0))
  ## the Manhattan and p-value files too, by SNP number
  expect_identical(gw$manhattan$chr, map$CHR[gw$manhattan$snp])
  expect_identical(gw$manhattan$pos, map$POS[gw$manhattan$snp])
  expect_identical(gw$pvalues$chr, map$CHR[gw$pvalues$snp])
  expect_identical(gw$pvalues$pos, map$POS[gw$pvalues$snp])

  ## Mb windows: before #222 one window, chromosome 1, from position 1
  w <- gw$windows
  expect_gt(nrow(w), 1L)
  expect_setequal(chr_of(w$start_pos), c("1", "2"))
  expect_identical(chr_of(w$start_pos), chr_of(w$end_pos))
  ## postGSf90 names the first and last SNP of a window by the map's SNP_ID
  ## (rs015), not by number; their chr_pos is the map's
  at <- paste(map$CHR, map$POS, sep = "_")
  expect_identical(w$start_pos, at[match(w$start_snp, map$SNP_ID)])
  expect_identical(w$end_pos, at[match(w$end_snp, map$SNP_ID)])
})

test_that("windows of n SNPs stop at the end of a chromosome (#222)", {
  res <- mf_fit()
  ws <- postgsf90(res, windows_variance = 10)$window_segments
  expect_identical(nrow(ws), mf_nsnp)
  ## Before #222 the windows starting at SNPs 92 to 100 ran on into chromosome 2.
  expect_identical(map$CHR[ws$start_snp], map$CHR[ws$end_snp])
  expect_identical(ws$end_snp,
                   pmin(ws$start_snp + 9L, ifelse(ws$start_snp <= 100L, 100L, 200L)))
})

test_that("a fit whose BLUPF90+ options name the map works with postGSf90 1.89 (#222)", {
  ## Before #222 this was renamed OPTION chrinfo, postGSf90 1.89 refused it as
  ## deprecated and wrote no snp_sol, and postgsf90() stopped.
  res <- mf_fit(progsf90.options = paste("map_file", basename(mf_map)))
  gw <- postgsf90(res)
  expect_false(any(grepl("chrinfo",
                         readLines(file.path(res$reml$dir, "parameters_postgs")))))
  expect_identical(gw$snp_sol$chr, map$CHR)
  expect_identical(gw$snp_sol$pos, map$POS)
})

## A map named in extra_options replaces the fit's for that call.
test_that("a map_file in extra_options is the one postGSf90 reads (#222)", {
  res <- mf_fit()
  writeLines(c("SNP_ID CHR POS",
               sprintf("rs%03d 7 %d", seq_len(mf_nsnp), seq_len(mf_nsnp) * 1000L)),
             file.path(res$reml$dir, "other_map.txt"))
  gw <- postgsf90(res, extra_options = "map_file other_map.txt")
  expect_identical(unique(gw$snp_sol$chr), 7L)
  expect_identical(gw$snp_sol$pos, seq_len(mf_nsnp) * 1000L)
})
