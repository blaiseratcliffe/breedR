### postgsf90(): which SNP a row of the SNP results is (#277) ###

context("postgsf90() names each SNP by its genotype column and SNP_ID (#277)")

## postGSf90 1.89 writes the rows of snp_sol, chrsnp (manhattan), chrsnp_pval
## (pvalues) and chrsnpvar (snp_variance) in the order of the SNP columns of the
## genotype file -- row k of each trait and effect is column k, the SNP that
## $genomic$freq calls snp k, and map row k -- but numbers each SNP (the field
## breedR names snp, and start_snp and end_snp of windows_segments) by its
## place in the map sorted by chromosome (as a number), then position, then
## SNP_ID (byte order). With a map in another order snp is not the column, and
## a join to $genomic$freq or to the genotypes on snp attached one SNP's
## results to another. postgsf90() now ends those four tables in snp_col, the
## genotype column, and snp_id, the SNP_ID of the map postGSf90 read, which
## names SNPs as windows_variance ($windows) does.
##
## The binary is mocked: it writes the files a test names, in postGSf90 1.89's
## layout, with SNPs numbered as postGSf90 1.89 numbers them. The map and the
## expected columns are read back here with utils::read.table(), not through
## breedR.

fake_fit <- function(wd)
  structure(list(genomic = list(save_ginverse = TRUE), reml = list(dir = wd)),
            class = c('breedR', 'remlf90'))

## A fit's directory whose parameter file ends in the OPTION lines `opts`.
fit_dir <- function(opts = character(0)) {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(c('DATAFILE', 'data', if (length(opts)) paste('OPTION', opts)),
             file.path(wd, 'parameters'))
  wd
}

## Eight SNPs; map row k is genotype column k. Not sorted: chromosome 2 before
## 1, then 10 (10 sorts after 2 as a number); positions out of order; columns
## 5 and 6 at one position, their SNP_IDs in the other byte order ('Z1' <
## 'rs9'); SNP_IDs in no relation to the column.
unsorted_map <- data.frame(
  SNP_ID = c('rs7', 'rs3', 'AX-9', 'rs10', 'rs9', 'Z1', '1:5000', 'rs1'),
  CHR = c(2L, 2L, 2L, 1L, 1L, 1L, 10L, 10L),
  POS = c(60000L, 10000L, 110000L, 10000L, 60000L, 60000L, 5000L, 1000L),
  stringsAsFactors = FALSE)
## sorted, SNP_IDs in column order: postGSf90's number is the column
sorted_map <- data.frame(SNP_ID = sprintf('rs%d', 1:8),
                         CHR = rep(1:2, each = 4L),
                         POS = rep(c(1000L, 5000L, 10000L, 60000L), 2L),
                         stringsAsFactors = FALSE)
## The SNPs preGSf90's QC drops, by genotype column: 3 for MAF, 7 for call
## rate. postGSf90 keeps their rows, with an effect of 0.
dropped <- c(3L, 7L)
effects <- c(0.0030, 0.0002, 0, 0.1310, 0.0163, -0.0410, 0, 0.0250)

## postGSf90 1.89's number for the SNP of each column
postgs_number <- function(map) {
  o <- order(map$CHR, map$POS, map$SNP_ID, method = 'radix')
  r <- integer(nrow(map)); r[o] <- seq_along(o); r
}

write_map <- function(map, path, header = 'SNP_ID CHR POS',
                      cols = c('SNP_ID', 'CHR', 'POS')) {
  writeLines(c(header, do.call(paste, unname(as.list(map[cols])))), path)
  path
}
## The map as this test reads it
read_map <- function(path) {
  m <- utils::read.table(path, header = TRUE, colClasses = 'character',
                         comment.char = '', quote = '')
  names(m) <- toupper(names(m))
  m
}

## The files postGSf90 1.89 writes for `map`, rows in genotype column order,
## for each of `traits`. `r` and `r_chr` are the numbers written in snp_sol and
## in the other files. Windows of two SNPs by number within a chromosome;
## windows_variance names them by SNP_ID (by number without a map), and the
## variance of a window is snp_sol's variance_explained on the row of its
## first SNP, as postGSf90 1.89 writes them.
postgs_files <- function(map, traits = 1L, r = postgs_number(map), r_chr = r,
                         ids = TRUE) {
  wvar <- 10 + seq_len(nrow(map))          # by column
  row <- function(t, x)
    sprintf('%10d%10d %17.10f %10d %10d %10d', t, 2L, x, r_chr, map$CHR,
            map$POS)
  sol <- unlist(lapply(traits, function(t)
    sprintf('%10d%10d%10d%10d%10d %14.7E %14.7E %10.6f %18.10E',
            t, 2L, r, map$CHR, map$POS, effects * t, abs(effects), wvar,
            0.002)))
  o <- order(r)
  at <- paste(map$CHR, map$POS, sep = '_')
  name <- if (ids) map$SNP_ID else as.character(seq_len(nrow(map)))
  win <- lapply(seq_along(o), function(k) {
    e <- if (k < length(o) && map$CHR[o[k + 1]] == map$CHR[o[k]]) k + 1L else k
    list(k = k, e = e, size = e - k + 1L, first = o[k], last = o[e])
  })
  seg <- vapply(win, function(w)
    sprintf('window %9d %9d %9d %s_0 %s %s', w$size, w$k, w$e,
            map$CHR[w$first], at[w$first], at[w$last]), '')
  wv <- unlist(lapply(traits, function(t) vapply(win, function(w)
    sprintf('%10d%10d %s %s %10d %s %s %s_0 %12.5f', t, 2L, name[w$first],
            name[w$last], w$size, at[w$first], at[w$last], map$CHR[w$first],
            wvar[w$first]), '')))
  list(
    snp_sol = c(paste('trait effect snp chr pos snp_effect weight',
                      'variance_explained var_a_hat'), sol),
    chrsnp = unlist(lapply(traits, function(t) row(t, abs(effects) * 10 * t))),
    chrsnp_pval = unlist(lapply(traits, function(t)
      row(t, abs(effects) * 5 * t))),
    chrsnpvar = unlist(lapply(traits, function(t) row(t, wvar))),
    windows_segments = seg,
    windows_variance = wv)
}

## postgsf90() on the fit directory `wd`, whose postGSf90 run writes `files`
## (and `map`, under `map_name`, into `wd`, as a fit stages its map there).
run_mocked <- function(wd, files, ...) {
  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = function(dir, bin_path, par_name) {
      for (f in names(files)) writeLines(files[[f]], file.path(dir, f))
      'postGSf90 ran'
    }, .package = 'breedR')
  postgsf90(fake_fit(wd), windows_variance = 2, ...)
}

## A fit with the map `map` given at fit time (staged in its directory as
## map.txt), and the result of postgsf90() on it.
fit_with_map <- function(map, files = postgs_files(map), ...) {
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file map.txt', 'readGimA22i'))
  write_map(map, file.path(wd, 'map.txt'))
  list(wd = wd, p = run_mocked(wd, files, ...))
}

tables <- c('snp_sol', 'manhattan', 'pvalues', 'snp_variance')


test_that("an unsorted map: snp_col is the genotype column, snp_id its SNP_ID (#277)", {
  f <- fit_with_map(unsorted_map)
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  p <- f$p
  map <- read_map(file.path(f$wd, 'map.txt'))

  ## postGSf90's own number is returned as it wrote it
  expect_identical(p$snp_sol$snp, c(5L, 4L, 6L, 1L, 3L, 2L, 8L, 7L))
  for (tab in tables) {
    x <- p[[tab]]
    ## On main there is no snp_col nor snp_id (NULL).
    expect_identical(x$snp_col, 1:8, info = tab)
    expect_identical(x$snp_id, map$SNP_ID[x$snp_col], info = tab)
    expect_type(x$snp_id, 'character')
    ## the two new columns are the last two, in that order
    expect_identical(utils::tail(names(x), 2L), c('snp_col', 'snp_id'),
                     info = tab)
    ## each row is the map row of its own SNP
    expect_identical(as.character(x$chr), map$CHR[x$snp_col], info = tab)
    expect_identical(as.character(x$pos), map$POS[x$snp_col], info = tab)
  }
  ## the tie: columns 5 and 6, numbered by SNP_ID
  expect_identical(p$snp_sol$snp_id[5:6], c('rs9', 'Z1'))
  expect_identical(p$snp_sol$snp[5:6], c(3L, 2L))
})

test_that("snp_col joins to $genomic$freq: the SNPs QC dropped have no effect (#277)", {
  f <- fit_with_map(unsorted_map)
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  s <- f$p$snp_sol
  ## $genomic$freq numbers SNPs by genotype column (#270)
  freq <- data.frame(snp = 1:8, exclusion_code = 0L)
  freq$exclusion_code[dropped] <- c(2L, 1L)
  out <- freq$exclusion_code[match(s$snp_col, freq$snp)] != 0
  expect_identical(s$snp_col[out], dropped)
  expect_equal(s$solution[out], c(0, 0))
  expect_identical(s$snp_id[out], read_map(file.path(f$wd, 'map.txt'))$SNP_ID[dropped])
  ## joined by snp, as before #277, the dropped SNPs were others
  by_snp <- freq$exclusion_code[s$snp] != 0
  expect_false(identical(s$snp_col[by_snp], dropped))
})

test_that("snp_id joins the SNP results to $windows (#277)", {
  f <- fit_with_map(unsorted_map)
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  p <- f$p
  w <- p$windows
  expect_type(w$start_snp, 'character')
  k <- match(w$start_snp, p$snp_sol$snp_id)
  ## every window starts at a SNP of snp_sol, found by its SNP_ID
  expect_false(anyNA(k))
  ## and the window's variance is that SNP's variance_explained
  expect_equal(p$snp_sol$variance[k], w$variance)
  expect_identical(paste(p$snp_sol$chr[k], p$snp_sol$pos[k], sep = '_'),
                   as.character(w$start_pos))
})

test_that("window_segments number SNPs as snp_sol$snp does, and get no new column (#277)", {
  f <- fit_with_map(unsorted_map)
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  p <- f$p
  ws <- p$window_segments
  ## as #233 left it
  expect_identical(names(ws), c('label', 'window_size', 'start_snp', 'end_snp',
                                'window_id', 'start_pos', 'end_pos'))
  map <- read_map(file.path(f$wd, 'map.txt'))
  at <- paste(map$CHR, map$POS, sep = '_')
  for (k in seq_len(nrow(ws))) {
    in_w <- p$snp_sol$snp %in% seq(ws$start_snp[k], ws$end_snp[k])
    cols <- p$snp_sol$snp_col[in_w][order(p$snp_sol$snp[in_w])]
    expect_identical(length(cols), ws$window_size[k])
    expect_identical(at[cols[1]], as.character(ws$start_pos[k]))
    expect_identical(at[cols[length(cols)]], as.character(ws$end_pos[k]))
  }
})

test_that("two traits: snp_col and snp_id count the columns again for each trait (#277)", {
  f <- fit_with_map(unsorted_map, postgs_files(unsorted_map, traits = 1:2))
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  for (tab in tables) {
    x <- f$p[[tab]]
    expect_identical(x$trait, rep(1:2, each = 8L), info = tab)
    expect_identical(x$snp_col, rep(1:8, 2L), info = tab)
    expect_identical(x$snp_id, rep(unsorted_map$SNP_ID, 2L), info = tab)
  }
})

test_that("a sorted map: main's columns, then snp_col (equal to snp) and snp_id (#277)", {
  files <- postgs_files(sorted_map)
  f <- fit_with_map(sorted_map, files)
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  p <- f$p
  expect_identical(p$snp_sol$snp, 1:8)
  ## every other column as before #277, read from the lines independently
  read <- function(lines, header = FALSE) {
    utils::read.table(text = lines, header = header)
  }
  main <- list(
    snp_sol = stats::setNames(read(files$snp_sol, TRUE),
                              c('trait', 'effect', 'snp', 'chr', 'pos',
                                'solution', 'weight', 'variance',
                                'var_solution')),
    manhattan = stats::setNames(read(files$chrsnp),
                                c('trait', 'effect', 'snp_effect', 'snp',
                                  'chr', 'pos')),
    pvalues = stats::setNames(read(files$chrsnp_pval),
                              c('trait', 'effect', 'neg_log10_pval', 'snp',
                                'chr', 'pos')),
    snp_variance = stats::setNames(read(files$chrsnpvar),
                                   c('trait', 'effect', 'variance', 'snp',
                                     'chr', 'pos')))
  for (tab in tables) {
    x <- p[[tab]]
    expect_identical(names(x), c(names(main[[tab]]), 'snp_col', 'snp_id'),
                     info = tab)
    expect_identical(x[names(main[[tab]])], main[[tab]], info = tab)
    expect_identical(x$snp_col, x$snp, info = tab)
    expect_identical(x$snp_id, sorted_map$SNP_ID, info = tab)
  }
})

test_that("snp_id comes from the map postGSf90 read: a map_file in extra_options replaces the fit's (#277)", {
  ## the fit's map is unsorted_map; the call names another: same SNPs at the
  ## same places, other SNP_IDs, in another directory, by absolute path
  other <- unsorted_map
  other$SNP_ID <- sprintf('chip_%02d', 8:1)
  src <- breedR_workdir()
  on.exit(unlink(src, recursive = TRUE), add = TRUE)
  path <- write_map(other, file.path(src, 'other_map.txt'))
  f <- fit_with_map(unsorted_map, postgs_files(other),
                    extra_options = paste('map_file', path))
  on.exit(unlink(f$wd, recursive = TRUE), add = TRUE)
  for (tab in tables)
    expect_identical(f$p[[tab]]$snp_id, read_map(path)$SNP_ID, info = tab)

  ## a relative path is read where postGSf90 runs, the fit's directory; the
  ## first of two map_file lines is the one postGSf90 reads
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file map.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_map(unsorted_map, file.path(wd, 'map.txt'))
  write_map(other, file.path(wd, 'chip.txt'))
  p <- run_mocked(wd, postgs_files(other),
                  extra_options = c('map_file chip.txt', 'map_file map.txt'))
  expect_identical(p$snp_sol$snp_id, other$SNP_ID)
})

test_that("the map is read as postGSf90 reads it: columns in any order and case, extra columns (#277)", {
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file map.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  m <- cbind(idx = 8:1, unsorted_map, extra = 'x')
  write_map(m, file.path(wd, 'map.txt'), header = 'idx pos Snp_Id chr extra',
            cols = c('idx', 'POS', 'SNP_ID', 'CHR', 'extra'))
  p <- run_mocked(wd, postgs_files(unsorted_map))
  expect_identical(p$snp_sol$snp_id, read_map(file.path(wd, 'map.txt'))$SNP_ID)
})

test_that("a map that does not place the SNPs where snp_sol does is an error, not wrong SNP_IDs (#277)", {
  ## The map postGSf90 was handed is gone, has another number of SNPs, or
  ## puts a SNP elsewhere than snp_sol does (as postGSf90 1.89 does to a SNP
  ## whose SNP_ID holds a '#': it keeps the chromosome and position of the row
  ## before). No SNP_ID can be named for the rows; one would name another SNP.
  bad <- list(
    gone = NULL,
    short = unsorted_map[-8, ],
    moved = within(unsorted_map, POS[4] <- 99L))
  for (b in names(bad)) {
    wd <- fit_dir(c('SNP_file geno.txt', 'map_file map.txt', 'readGimA22i'))
    on.exit(unlink(wd, recursive = TRUE), add = TRUE)
    if (!is.null(bad[[b]])) write_map(bad[[b]], file.path(wd, 'map.txt'))
    ## On main all three are returned without an error.
    expect_error(run_mocked(wd, postgs_files(unsorted_map)),
                 if (b == 'gone') 'Map file not found' else 'SNP_ID is unknown',
                 info = b)
  }
})

test_that("SNP numbers that do not name one column each are an error (#277)", {
  ## A number given to two SNPs of one trait and effect in snp_sol, and a
  ## chrsnp row whose number snp_sol does not have: no column can be named for
  ## them, and guessing one would attach results to another SNP.
  r <- postgs_number(unsorted_map)
  twice <- r; twice[2] <- r[1]
  stray <- r; stray[3] <- 99L
  bad <- list(twice = postgs_files(unsorted_map, r = twice, r_chr = twice),
              stray = postgs_files(unsorted_map, r_chr = stray))
  for (files in bad) {
    wd <- fit_dir()
    on.exit(unlink(wd, recursive = TRUE), add = TRUE)
    ## On main both are returned without an error.
    expect_error(run_mocked(wd, files), 'genotype column')
  }
})

## Without a map there is no SNP_ID: snp_id is an NA column, so the tables have
## the same columns with or without a map, and snp_col is the key that joins
## them.
test_that("without a map, snp_col is snp and snp_id is NA (#277)", {
  ## postGSf90 1.89 gives every SNP chromosome 1, position 1, and numbers the
  ## SNPs in genotype column order; windows_variance names them by number.
  nomap <- data.frame(SNP_ID = NA, CHR = 1L, POS = 1L)[rep(1L, 8L), ]
  cases <- list(
    ## a fit without a map
    none = list(fit = c('SNP_file geno.txt', 'readGimA22i'), xo = NULL),
    ## a chrinfo in extra_options replaces the fit's map_file (#222) and is no
    ## map: postGSf90 1.89 refuses it and stops, so this run is a mock only
    chrinfo = list(fit = c('SNP_file geno.txt', 'map_file map.txt',
                           'readGimA22i'), xo = 'chrinfo map.txt'))
  for (cs in cases) {
    wd <- fit_dir(cs$fit)
    on.exit(unlink(wd, recursive = TRUE), add = TRUE)
    write_map(unsorted_map, file.path(wd, 'map.txt'))
    p <- run_mocked(wd, postgs_files(nomap, r = 1:8, ids = FALSE),
                    extra_options = cs$xo)
    for (tab in tables) {
      x <- p[[tab]]
      expect_identical(x$snp_col, 1:8, info = tab)
      expect_identical(x$snp_col, x$snp, info = tab)
      expect_identical(x$snp_id, rep(NA_character_, 8L), info = tab)
      expect_identical(utils::tail(names(x), 2L), c('snp_col', 'snp_id'),
                       info = tab)
    }
  }
})

test_that("a snp_sol without SNPs gets empty snp_col and snp_id (#277)", {
  wd <- fit_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLines(paste('trait effect snp chr pos snp_effect weight',
                   'variance_explained var_a_hat'), file.path(wd, 'snp_sol'))
  p <- parse_postgsf90(wd)
  expect_identical(nrow(p$snp_sol), 0L)
  ## On main: NULL
  expect_identical(p$snp_sol$snp_col, integer(0))
  expect_identical(p$snp_sol$snp_id, character(0))
})
