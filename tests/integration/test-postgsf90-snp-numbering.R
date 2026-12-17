### Integration: which SNP a row of postgsf90()'s results is (#277) ###

## postGSf90 1.89 writes the rows of snp_sol, chrsnp, chrsnp_pval and chrsnpvar
## in the order of the genotype columns (row k of each trait and effect is
## column k, the snp of $genomic$freq, and map row k), and numbers each SNP --
## their snp field, and the start_snp and end_snp of windows_segments -- by its
## place in the map sorted by chromosome, position and SNP_ID. For a map in
## another order the number is not the column: joined to $genomic$freq on snp,
## the results of one SNP were attached to another. snp_col is the column, and
## snp_id the SNP_ID of the map postGSf90 read, as $windows names SNPs.
##
## Checked against the genotype and map files as this test reads them, not
## through breedR, and against a fit of the same genotypes with a sorted map:
## the map does not change the SNP effects, so each column's must be the same.

context("postgsf90() names each SNP by its genotype column and SNP_ID (#277)")

set.seed(277)
sn_dat <- globulus[1:300, ]
sn_ids <- sn_dat$self[1:60]
sn_nsnp <- 200L
sn_G <- matrix(sample(0:2, 60 * sn_nsnp, replace = TRUE,
                      prob = c(.25, .5, .25)), 60)
## preGSf90's QC drops column 3 (monomorphic: MAF) and column 77 (a third of
## the animals not called: call rate)
sn_G[, 3L] <- 0L
sn_G[1:20, 77L] <- 5L
sn_snp <- file.path(tempdir(), "test_postgs_snpnum_snp.txt")
write_snp_file(sn_G, ids = sn_ids, file = sn_snp)
file.remove(list.files(dirname(sn_snp), pattern = "_XrefID$",
                       full.names = TRUE))
## the genotypes as this test reads the file: column k is SNP k
geno <- do.call(rbind, lapply(
  strsplit(sub("^\\s*\\S+\\s+", "", readLines(sn_snp)), ""), as.integer))

## Not sorted: genotype columns 1-100 on chromosome 2 and 101-200 on
## chromosome 1, positions shuffled within each, SNP_IDs shuffled against the
## columns, and columns 10 and 20 at one position. Sorted: the same SNPs in
## genotype column order, SNP_IDs in that order too.
grid <- seq(10000L, by = 50000L, length.out = 100)
unsorted <- data.frame(SNP_ID = sample(sprintf("rs%03d", seq_len(sn_nsnp))),
                       CHR = rep(2:1, each = 100),
                       POS = c(sample(grid), sample(grid)),
                       stringsAsFactors = FALSE)
unsorted$POS[20] <- unsorted$POS[10]
sorted <- data.frame(SNP_ID = sprintf("rs%03d", seq_len(sn_nsnp)),
                     CHR = rep(1:2, each = 100), POS = rep(grid, 2),
                     stringsAsFactors = FALSE)
## another map of the sorted SNPs, other SNP_IDs, for postgsf90()'s
## extra_options
chip <- sorted
chip$SNP_ID <- sprintf("chip_%03d", rev(seq_len(sn_nsnp)))
map_file <- function(map, name) {
  f <- file.path(tempdir(), name)
  writeLines(c("SNP_ID CHR POS", sprintf("%s %d %d", map$SNP_ID, map$CHR,
                                         map$POS)), f)
  f
}
sn_maps <- list(unsorted = map_file(unsorted, "test_postgs_snpnum_map_u.txt"),
                sorted = map_file(sorted, "test_postgs_snpnum_map_s.txt"),
                chip = map_file(chip, "test_postgs_snpnum_map_c.txt"))
## the maps as this test reads them
read_map <- function(f) utils::read.table(f, header = TRUE,
                                          colClasses = "character")

sn_fit <- function(map) {
  gl <- list(snp_file = sn_snp, verify_parentage = 0L, save_ginverse = TRUE)
  gl$map_file <- map
  suppressMessages(
    remlf90(phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3], id = 'self'),
            genomic = gl, data = sn_dat))
}
sn_gwas <- function(res, ...)
  postgsf90(res, windows_variance = 10, snp_p_value = TRUE, ...)

tables <- c("snp_sol", "manhattan", "pvalues", "snp_variance")
by_col <- function(x, v) x[[v]][order(x$snp_col)]
## each table's SNP columns against the map `map` read by this test
check_against_map <- function(gw, map) {
  for (tab in tables) {
    x <- gw[[tab]]
    ## On main there is no snp_col nor snp_id: NULL.
    expect_identical(x$snp_col, seq_len(sn_nsnp), info = tab)
    expect_identical(x$snp_id, map$SNP_ID[x$snp_col], info = tab)
    expect_identical(as.character(x$chr), map$CHR[x$snp_col], info = tab)
    expect_identical(as.character(x$pos), map$POS[x$snp_col], info = tab)
    expect_identical(utils::tail(names(x), 2L), c("snp_col", "snp_id"),
                     info = tab)
  }
}

test_that("with an unsorted map, snp_col and snp_id name each row's SNP (#277)", {
  res <- sn_fit(sn_maps$unsorted)
  gw <- sn_gwas(res)
  ref <- sn_gwas(sn_fit(sn_maps$sorted))
  map <- read_map(sn_maps$unsorted)
  s <- gw$snp_sol

  ## postGSf90's number is not the column with this map
  expect_false(identical(s$snp, seq_len(sn_nsnp)))
  check_against_map(gw, map)

  ## $genomic$freq numbers SNPs by genotype column: its frequencies are those
  ## of the columns of the file, and the SNPs it drops are the monomorphic
  ## column and the one with a low call rate, which have no effect in snp_sol
  fq <- res$genomic$freq
  called <- geno != 5L
  mono <- which(apply(geno, 2, function(g) length(unique(g[g != 5L])) == 1L))
  low_call <- which(colMeans(called) < 0.9)
  expect_identical(fq$snp[fq$exclusion_reason != "passed"],
                   sort(c(mono, low_call)))
  at <- match(s$snp_col, fq$snp)
  kept <- !s$snp_col %in% c(mono, low_call)
  expect_equal(fq$frequency[at][kept],
               (colSums(geno * called) / (2 * colSums(called)))[s$snp_col][kept],
               tolerance = 1e-5)
  out <- fq$exclusion_code[at] != 0
  expect_equal(s$solution[out], c(0, 0))
  expect_identical(s$snp_id[out], map$SNP_ID[sort(c(mono, low_call))])

  ## the map changes no SNP effect: by column, the same as with a sorted map
  expect_equal(by_col(s, "solution"), by_col(ref$snp_sol, "solution"),
               tolerance = 1e-6)
  expect_equal(by_col(gw$manhattan, "snp_effect"),
               by_col(ref$manhattan, "snp_effect"), tolerance = 1e-6)
  expect_equal(by_col(gw$pvalues, "neg_log10_pval"),
               by_col(ref$pvalues, "neg_log10_pval"), tolerance = 1e-6)

  ## $windows names SNPs by SNP_ID: joined on snp_id, a window starts at a SNP
  ## of snp_sol, at its position, and its variance is that row's
  ## variance_explained
  w <- gw$windows
  k <- match(w$start_snp, s$snp_id)
  expect_false(anyNA(k))
  expect_identical(paste(s$chr[k], s$pos[k], sep = "_"),
                   as.character(w$start_pos))
  expect_equal(s$variance[k], w$variance, tolerance = 1e-4)

  ## window_segments number SNPs as snp_sol$snp does; through snp_sol each
  ## window is window_size SNPs of one chromosome, from start_pos to end_pos
  ws <- gw$window_segments
  expect_identical(names(ws), c("label", "window_size", "start_snp",
                                "end_snp", "window_id", "start_pos",
                                "end_pos"))
  chr_pos <- paste(map$CHR, map$POS, sep = "_")
  for (j in seq_len(nrow(ws))) {
    in_w <- s$snp %in% seq(ws$start_snp[j], ws$end_snp[j])
    cols <- s$snp_col[in_w][order(s$snp[in_w])]
    expect_identical(length(cols), ws$window_size[j])
    expect_length(unique(map$CHR[cols]), 1L)
    expect_false(is.unsorted(as.integer(map$POS[cols])))
    expect_identical(chr_pos[cols[1]], as.character(ws$start_pos[j]))
    expect_identical(chr_pos[cols[length(cols)]],
                     as.character(ws$end_pos[j]))
  }

  ## a map_file in extra_options replaces the fit's for the call (#222): the
  ## SNP_IDs, chromosomes and positions are that map's
  gc <- postgsf90(res, extra_options = paste("map_file", sn_maps$chip))
  for (tab in c("snp_sol", "manhattan")) {
    x <- gc[[tab]]
    expect_identical(x$snp_col, seq_len(sn_nsnp), info = tab)
    expect_identical(x$snp_id, read_map(sn_maps$chip)$SNP_ID, info = tab)
    expect_identical(x$snp, seq_len(sn_nsnp), info = tab)
  }
})

test_that("with a sorted map, the columns are main's, then snp_col (snp) and snp_id (#277)", {
  gw <- sn_gwas(sn_fit(sn_maps$sorted))
  ## main's columns, as the files postGSf90 wrote read by this test
  d <- gw$dir
  main <- list(
    snp_sol = stats::setNames(
      utils::read.table(file.path(d, "snp_sol"), header = TRUE),
      c("trait", "effect", "snp", "chr", "pos", "solution", "weight",
        "variance", "var_solution")),
    manhattan = stats::setNames(
      utils::read.table(file.path(d, "chrsnp")),
      c("trait", "effect", "snp_effect", "snp", "chr", "pos")),
    pvalues = stats::setNames(
      utils::read.table(file.path(d, "chrsnp_pval")),
      c("trait", "effect", "neg_log10_pval", "snp", "chr", "pos")),
    snp_variance = stats::setNames(
      utils::read.table(file.path(d, "chrsnpvar")),
      c("trait", "effect", "variance", "snp", "chr", "pos")))
  for (tab in tables) {
    x <- gw[[tab]]
    expect_identical(names(x), c(names(main[[tab]]), "snp_col", "snp_id"),
                     info = tab)
    expect_identical(x[names(main[[tab]])], main[[tab]], info = tab)
    expect_identical(x$snp_col, x$snp, info = tab)
  }
  check_against_map(gw, read_map(sn_maps$sorted))
  expect_identical(names(gw$window_segments),
                   c("label", "window_size", "start_snp", "end_snp",
                     "window_id", "start_pos", "end_pos"))
})

## Without a map there is no SNP_ID: snp_id is an NA column.
test_that("without a map, snp_col is snp and snp_id is NA (#277)", {
  gw <- postgsf90(sn_fit(NULL), windows_variance = 10)
  for (tab in c("snp_sol", "manhattan", "snp_variance")) {
    x <- gw[[tab]]
    expect_identical(x$snp_col, seq_len(sn_nsnp), info = tab)
    expect_identical(x$snp_col, x$snp, info = tab)
    expect_identical(x$snp_id, rep(NA_character_, sn_nsnp), info = tab)
  }
  ## postGSf90 names the SNPs of $windows by number then: the column
  expect_type(gw$windows$start_snp, "integer")
})
