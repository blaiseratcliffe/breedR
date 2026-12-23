### A renumf90() result is fitted to its own files or not at all (#326) ###
context("A renumf90() result is fitted to the files its own call wrote (#326)")

## No program is run: base::system2() is mocked. The stand-in for RENUMF90
## writes a renf90.par that, as the real one, does not tell one trait, record or
## pedigree from another, and none when an input file is not found. With OPTION
## exit_47 it fails with half a file written, and with OPTION r_error R itself
## stops. The stand-in for the fitting programs keeps the lines it would read.
fake_renumf90 <- function(par) {
  after <- function(key) par[which(par == key) + 1L]
  ped <- after('FILE')
  snp <- after('SNP_FILE')
  for (f in c(after('DATAFILE'), ped, snp))
    if (!file.exists(f)) return(c(' RENUMF90 stand-in', paste0(' File is not found. file=', f)))
  if ('OPTION r_error' %in% par) stop('stopped inside the run')
  if ('OPTION exit_47' %in% par) {
    writeLines('DATAFILE', 'renf90.par')
    return(structure(' half way', status = 47L))
  }
  out <- sprintf('renadd%02d.ped', seq_along(ped))
  d <- read.table(after('DATAFILE'))
  writeLines(c(
    'DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', '           1', 'NUMBER_OF_EFFECTS',
    '           1', 'OBSERVATION(S)', '    1', 'WEIGHT(S)', ' ',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
    ' 2         3 cross ', 'RANDOM_RESIDUAL VALUES', '   10.000    ',
    rbind(' RANDOM_GROUP', '     1', ' RANDOM_TYPE', ' add_an_upginb', ' FILE',
          paste0(out, '      '), '(CO)VARIANCES', '   5.0000    '),
    if (length(snp)) paste('OPTION SNP_file', snp),
    grep('^OPTION', par, value = TRUE)), 'renf90.par')
  writeLines(paste('', d[[as.integer(after('TRAITS'))]], d[[1]]), 'renf90.dat')
  file.copy(ped, out, overwrite = TRUE)
  if (length(snp)) writeLines(paste(d[[1]], d[[1]]), paste0(snp, '_XrefID'))
  '* END  job'
}

## Evaluate `calls` with the stand-ins; the lines that each fit would read
fits_of <- function(calls) {
  bin <- breedR_workdir('bin_326_')
  renum <- renumf90_file(breedR.os.type())
  gibbs <- if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'
  fitters <- c(progsf90_files(breedR.os.type()), gibbs)
  file.create(file.path(bin, c(renum, fitters)))
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(bin, recursive = TRUE)
  })
  real_system2 <- base::system2
  seen <- list()
  local_mocked_bindings(
    system2 = function(command, args = character(), ..., input = NULL) {
      if (basename(command) == renum) return(fake_renumf90(readLines(input)))
      if (!basename(command) %in% fitters)
        return(real_system2(command, args, ..., input = input))
      seen[[length(seen) + 1L]] <<- list(dat = readLines('renf90.dat'),
                                         ped = readLines('renadd01.ped'))
      c(sprintf('Read %d records in .28 s,  9 nonzeroes', length(readLines('renf90.dat'))),
        ' *** End program *** 12-22-2026  08h 02m 25s 476')
    }, .package = 'base')
  force(calls)
  seen
}

dat <- data.frame(id = 1:3, y1 = c(1.5, 2.5, 3.5), y2 = c(9.5, 8.5, 7.5))
ped <- data.frame(id = 1:3, sire = 0, dam = 0)
## What a fit must read, written out
dat_y1 <- c(' 1.5 1', ' 2.5 2', ' 3.5 3')
dat_y2 <- c(' 9.5 1', ' 8.5 2', ' 7.5 3')
ped_0 <- c('1 0 0', '2 0 0', '3 0 0')
ped_1 <- c('1 0 0', '2 0 0', '3 1 0')

from_data <- function(trait, data = dat, pedigree = ped, ...)
  renumf90_from_data(data, traits = trait, pedigree = pedigree,
                     genetic_variance = 5, residual_variance = 10, ...)
reml <- function(rn) remlf90_from_renum(rn)
gibbs <- function(rn) gibbsf90_from_renum(rn, n_samples = 10L, thin = 1L)
validate <- function(rn) suppressMessages(validate_prediction(rn, 2L, effect = 1L))
fitters <- list(reml = reml, gibbs = gibbs, validate = validate)

new_dir <- function() breedR_workdir('renum_326_')
outcome <- function(expr) tryCatch({
  expr
  'no error'
}, error = conditionMessage)
## Every file under a folder, with its content
content <- function(d) {
  f <- list.files(d, recursive = TRUE)
  stats::setNames(lapply(file.path(d, f), readLines), f)
}
drop_dirs <- function(...) unlink(setdiff(c(...), tempdir()), recursive = TRUE)
dats <- function(seen) lapply(seen, `[[`, 'dat')

## Input files and a renumf90() call on them. Column 2 is y1, column 3 is y2.
inputs <- function(d) {
  writeLines(c('1 1.5 9.5', '2 2.5 8.5', '3 3.5 7.5'), file.path(d, 'd.txt'))
  writeLines(ped_0, file.path(d, 'p.txt'))
  writeLines(ped_1, file.path(d, 'q.txt'))
}
call_on <- function(trait, datafile, peds, ...)
  renumf90(datafile = datafile, traits = trait, residual_variance = 10,
           effects = lapply(peds, function(p)
             list(pos = 1, type = 'cross', form = 'alpha', random = 'animal',
                  file = p, covariances = 5)), ...)

test_that("two renumf90_from_data() calls without 'dir' are each fitted to their own data (#326)", {
  seen <- fits_of({
    r1 <- from_data('y1')
    r2 <- from_data('y2')
    reml(r1); reml(r2); gibbs(r1)
    outcome(validate(r1))       # stops after its first fit, which wrote no solutions
  })
  on.exit(drop_dirs(r1$dir, r2$dir))
  expect_identical(r1$par_content, r2$par_content)   # nothing there tells them apart
  expect_identical(dats(seen), list(dat_y1, dat_y2, dat_y1, dat_y1))
  for (r in list(r1, r2))
    expect_identical(normalizePath(dirname(r$dir)), normalizePath(tempdir()))
  expect_true(clean_workdir(r1))
  expect_false(dir.exists(r1$dir))
  expect_true(dir.exists(r2$dir))
})

test_that("two renumf90() calls without 'dir' are each fitted to their own data (#326)", {
  src <- new_dir()
  inputs(src)
  seen <- fits_of({
    r1 <- call_on(2, file.path(src, 'd.txt'), file.path(src, 'p.txt'))
    r2 <- call_on(3, file.path(src, 'd.txt'), file.path(src, 'p.txt'))
    reml(r1); reml(r2)
  })
  on.exit(drop_dirs(src, r1$dir, r2$dir))
  expect_identical(dats(seen), list(dat_y1, dat_y2))
})

test_that("a given 'dir' is used as it is, tempdir() included (#326)", {
  d <- new_dir()
  ours <- c('renf90.par', 'renf90.dat', 'renadd01.ped', 'renumf90.par', 'renumf90.out',
            'data_from_r.txt', 'pedigree_data.txt')
  on.exit(unlink(c(d, file.path(tempdir(), ours)), recursive = TRUE))
  fits_of({
    r1 <- from_data('y1', dir = d)
    r2 <- from_data('y2', dir = tempdir())
  })
  expect_identical(r1$dir, d)
  expect_identical(readLines(file.path(d, 'renf90.dat')), dat_y1)
  expect_identical(r2$dir, tempdir())
  expect_identical(readLines(file.path(tempdir(), 'renf90.dat')), dat_y2)
})

test_that("renumf90() stops when RENUMF90 writes no parameter file (#326)", {
  src <- new_dir(); used <- new_dir()
  on.exit(unlink(c(src, used), recursive = TRUE))
  inputs(src)
  parfile <- file.path(src, 'my.par')
  writeLines(c('DATAFILE', 'd.txt', 'TRAITS', '2'), parfile)
  p <- file.path(src, 'p.txt')
  bare <- list(
    d.txt = function() call_on(2, 'd.txt', p),
    p.txt = function() call_on(2, file.path(src, 'd.txt'), 'p.txt'),
    geno.txt = function() from_data('y1', snp_file = 'geno.txt'),
    d.txt = function() renumf90(parfile = parfile),
    ## a folder that still holds the renf90.par of an earlier call
    d.txt = function() {
      from_data('y1', dir = used)
      call_on(2, 'd.txt', p, dir = used)
    })
  for (i in seq_along(bare)) {
    msg <- NULL
    fits_of(msg <- outcome(bare[[i]]()))
    expect_match(msg, 'wrote no parameter file', fixed = TRUE, info = paste(i))
    expect_match(msg, 'full path', fixed = TRUE, info = paste(i))
    expect_match(msg, paste0('File is not found. file=', names(bare)[i]), fixed = TRUE, info = paste(i))
  }
})

test_that("a failed call in a used 'dir' leaves the earlier result usable (#326)", {
  src <- new_dir()
  on.exit(unlink(src, recursive = TRUE))
  inputs(src)
  d_txt <- file.path(src, 'd.txt')
  p_txt <- file.path(src, 'p.txt')
  fails <- list(
    'wrote no parameter file' = function(d) call_on(3, 'zz.txt', p_txt, dir = d),
    'failed with exit code 47' = function(d) call_on(3, d_txt, p_txt, options = 'exit_47', dir = d),
    'stopped inside the run' = function(d) call_on(3, d_txt, p_txt, options = 'r_error', dir = d))
  bytes <- function(f) readBin(f, 'raw', file.size(f))
  for (what in names(fails)) {
    d <- new_dir()
    par_file <- file.path(d, 'renf90.par')
    msg <- NULL
    seen <- fits_of({
      r1 <- call_on(2, d_txt, p_txt, dir = d)
      reml(r1)                       # its options stay in the file
      before <- bytes(par_file)
      files <- list.files(d, all.files = TRUE)
      msg <- outcome(fails[[what]](d))
      after <- if (file.exists(par_file)) bytes(par_file)
      left <- setdiff(list.files(d, all.files = TRUE), files)
      again <- outcome(reml(r1))
    })
    expect_match(msg, what, fixed = TRUE, info = what)
    expect_identical(after, before, info = what)
    expect_identical(left, character(0), info = what)      # nothing set aside
    expect_identical(again, 'no error', info = what)
    expect_identical(dats(seen), list(dat_y1, dat_y1), info = what)
    unlink(d, recursive = TRUE)
  }
})

test_that("a second call that succeeds leaves no earlier parameter file behind (#326)", {
  d <- new_dir()
  on.exit(unlink(d, recursive = TRUE))
  fits_of({
    from_data('y1', dir = d)
    files <- list.files(d, all.files = TRUE)
    r2 <- from_data('y2', options = 'maxrounds 3', dir = d)
  })
  expect_identical(list.files(d, all.files = TRUE), files)
  expect_identical(tail(readLines(file.path(d, 'renf90.par')), 1), 'OPTION maxrounds 3')
})

test_that("wildcard characters in the name of 'dir' do not reach other folders (#326)", {
  base <- new_dir()
  on.exit(unlink(base, recursive = TRUE))
  ## as patterns, these match the folders beside them
  beside <- c('run[1]' = 'run1', 'site [abc]' = 'site a')
  for (wild in names(beside)) {
    d <- file.path(base, wild)
    msg <- NULL
    seen <- fits_of({
      r1 <- from_data('y1', dir = file.path(base, beside[[wild]]))
      rw <- from_data('y2', dir = d)
      files <- list.files(d, 'par')
      again <- outcome(reml(r1))
      ## the file of the folder itself is not taken for that of a call that fails
      from_data('y1', dir = file.path(base, beside[[wild]]))
      msg <- outcome(call_on(2, 'zz.txt', character(0), dir = d))
      reml(rw)
    })
    expect_identical(again, 'no error', info = wild)
    expect_match(msg, 'wrote no parameter file', fixed = TRUE, info = wild)
    expect_identical(list.files(d, 'par'), files, info = wild)
    expect_identical(dats(seen), list(dat_y1, dat_y2), info = wild)
  }
})

test_that("a result whose data or pedigree another call in its 'dir' replaced is refused (#326)", {
  other <- list(
    data = function(d) from_data('y2', dir = d),
    ## the same values in another order: the same number of bytes
    records = function(d) from_data('y1', transform(dat, y1 = rev(y1)), dir = d),
    pedigree = function(d) from_data('y1', pedigree = transform(ped, sire = c(0, 0, 1)), dir = d),
    options = function(d) from_data('y2', options = 'maxrounds 3', dir = d))
  file_of <- c(data = 'renf90.dat', records = 'renf90.dat', pedigree = 'renadd01.ped',
               options = 'renf90.dat')
  dat_of <- list(data = dat_y2, records = c(' 3.5 1', ' 2.5 2', ' 1.5 3'),
                 pedigree = dat_y1, options = dat_y2)
  for (what in names(other)) for (how in names(fitters)) {
    info <- paste(what, how)
    d <- new_dir()
    msg <- NULL
    seen <- fits_of({
      r1 <- from_data('y1', dir = d)
      size <- file.size(file.path(d, 'renf90.dat'))
      r2 <- other[[what]](d)
      before <- content(d)
      msg <- outcome(fitters[[how]](r1))
    })
    if (what == 'records') expect_identical(file.size(file.path(d, 'renf90.dat')), size)
    expect_match(msg, paste0("'", file_of[[what]], "'"), fixed = TRUE, info = info)
    expect_match(msg, 'Run renumf90() again', fixed = TRUE, info = info)
    expect_length(seen, 0L)
    ## stopped before it wrote anything, so the second result is as it was
    expect_identical(content(d), before, info = info)
    seen <- fits_of(msg <- outcome(reml(r2)))
    expect_identical(msg, 'no error', info = info)
    expect_identical(dats(seen), list(dat_of[[what]]), info = info)
    unlink(d, recursive = TRUE)
  }
})

test_that("a data or pedigree file edited or removed after renumf90() is refused (#326)", {
  edits <- list(
    renf90.dat = function(f) writeLines(sub('2.5', '2.6', dat_y1, fixed = TRUE), f),
    renadd01.ped = function(f) writeLines(ped_1, f),
    renf90.dat = function(f) unlink(f))
  for (i in seq_along(edits)) for (how in names(fitters)) {
    d <- new_dir()
    msg <- NULL
    seen <- fits_of({
      r <- from_data('y1', dir = d)
      edits[[i]](file.path(d, names(edits)[i]))
      before <- content(d)
      msg <- outcome(fitters[[how]](r))
    })
    expect_match(msg, paste0("'", names(edits)[i], "'"), fixed = TRUE, info = paste(i, how))
    expect_length(seen, 0L)
    expect_identical(content(d), before, info = paste(i, how))
    unlink(d, recursive = TRUE)
  }
})

test_that("each of several pedigree files is checked (#326)", {
  src <- new_dir()
  inputs(src)
  at <- function(f) file.path(src, f)
  for (i in 1:2) {
    d <- new_dir()
    msg <- NULL
    seen <- fits_of({
      r <- call_on(2, at('d.txt'), at(c('p.txt', 'q.txt')), dir = d)
      reml(r)
      ## another call for the same data, with the i-th pedigree replaced
      call_on(2, at('d.txt'), at(list(c('q.txt', 'q.txt'), c('p.txt', 'p.txt'))[[i]]), dir = d)
      msg <- outcome(reml(r))
    })
    expect_match(msg, paste0("'renadd0", i, ".ped'"), fixed = TRUE, info = paste(i))
    expect_false(grepl(paste0('renadd0', 3 - i), msg), info = paste(i))
    expect_length(seen, 1L)
    unlink(d, recursive = TRUE)
  }
  unlink(src, recursive = TRUE)
})

test_that("repeated fits, the same call again and a reload are no change (#326)", {
  d <- new_dir()
  saved <- tempfile('renum_326_', fileext = '.rds')
  on.exit(unlink(c(d, saved), recursive = TRUE))
  expect_silent(seen <- fits_of({
    r <- from_data('y1', dir = d)
    from_data('y1', dir = d)
    saveRDS(r, saved)
    reml(r); gibbs(r); reml(readRDS(saved))
  }))
  expect_identical(dats(seen), list(dat_y1, dat_y1, dat_y1))
  ## the folder is rewritten between the sessions
  msg <- NULL
  seen <- fits_of({
    from_data('y2', dir = d)
    msg <- outcome(reml(readRDS(saved)))
  })
  expect_match(msg, "'renf90.dat'", fixed = TRUE)
  expect_length(seen, 0L)
})

test_that("a result whose _XrefID file another call replaced is refused (#326)", {
  ## RENUMF90 writes that file beside the SNP file, whatever 'dir' is
  src <- new_dir()
  on.exit(unlink(src, recursive = TRUE))
  snp <- file.path(src, 'geno.txt')
  xref <- paste0(snp, '_XrefID')
  writeLines(c('1 012', '2 120', '3 201'), snp)
  for (how in names(fitters)) {
    d1 <- new_dir(); d2 <- new_dir()
    msg <- NULL
    seen <- fits_of({
      r1 <- from_data('y1', snp_file = snp, dir = d1)
      reml(r1)
      expect_identical(readLines(xref), c('1 1', '2 2', '3 3'))
      r2 <- from_data('y1', dat[2:3, ], snp_file = snp, dir = d2)
      before <- content(d1)
      msg <- outcome(fitters[[how]](r1))
      reml(r2)
    })
    expect_match(msg, 'geno.txt_XrefID', fixed = TRUE, info = how)
    expect_false(grepl('renf90.dat', msg, fixed = TRUE), info = how)
    expect_identical(content(d1), before, info = how)
    expect_identical(readLines(xref), c('2 2', '3 3'))
    expect_identical(dats(seen), list(dat_y1, dat_y1[2:3]), info = how)
    unlink(c(d1, d2), recursive = TRUE)
  }
  ## a SNP file named relative to 'dir' has its _XrefID file there
  d <- new_dir()
  file.copy(snp, d)
  seen <- fits_of({
    r <- from_data('y1', snp_file = 'geno.txt', dir = d)
    reml(r)
    writeLines('3 3', file.path(d, 'geno.txt_XrefID'))
    msg <- outcome(reml(r))
  })
  expect_match(msg, "'geno.txt_XrefID'", fixed = TRUE)
  expect_length(seen, 1L)
  unlink(d, recursive = TRUE)
})

test_that("an _XrefID file written after renumf90() is not checked, nor its replacement noticed (#326)", {
  ## The SNP file is named in an OPTION line, so RENUMF90 writes no _XrefID file;
  ## the user does, from the renumbered codes
  src <- new_dir(); d <- new_dir()
  on.exit(unlink(c(src, d), recursive = TRUE))
  snp <- file.path(src, 'geno.txt')
  xref <- paste0(snp, '_XrefID')
  writeLines(c('1 012', '2 120', '3 201'), snp)
  msg <- list()
  expect_silent(seen <- fits_of({
    r <- from_data('y1', options = paste('SNP_file', snp), dir = d)
    expect_false(file.exists(xref))
    for (lines in list(c('1 1', '2 2', '3 3'), c('2 2', '3 3'))) {
      writeLines(lines, xref)
      for (f in list(reml, gibbs)) msg <- c(msg, outcome(f(r)))
    }
  }))
  expect_identical(msg, rep(list('no error'), 4L))
  expect_identical(dats(seen), rep(list(dat_y1), 4L))

  ## one that was there when renumf90() ran has a checksum, and must stay
  msg <- NULL
  seen <- fits_of({
    r <- from_data('y1', options = paste('SNP_file', snp), dir = d)
    unlink(xref)
    msg <- outcome(reml(r))
  })
  expect_match(msg, 'geno.txt_XrefID', fixed = TRUE)
  expect_length(seen, 0L)
})

## Evaluate `expr` while the file of this name, if it exists, cannot be read for
## its checksum: tools::md5sum() then gives NA, as for a file that is missing
unreadable <- function(name, expr) {
  real_md5sum <- tools::md5sum
  local_mocked_bindings(
    md5sum = function(files, ...) {
      out <- real_md5sum(files, ...)
      out[basename(files) == name] <- NA
      out
    }, .package = 'tools')
  force(expr)
}

test_that("renumf90() stops when it cannot read a file for its checksum (#326)", {
  src <- new_dir()
  on.exit(unlink(src, recursive = TRUE))
  snp <- file.path(src, 'geno.txt')
  writeLines(c('1 012', '2 120', '3 201'), snp)
  for (name in c('renf90.dat', 'renadd01.ped', 'geno.txt_XrefID')) {
    d <- new_dir()
    par_file <- file.path(d, 'renf90.par')
    msg <- NULL
    seen <- fits_of({
      r1 <- from_data('y1', snp_file = snp, dir = d)
      reml(r1)                       # its options stay in the file
      before <- readLines(par_file)
      files <- list.files(d, all.files = TRUE)
      msg <- outcome(unreadable(name, from_data('y2', snp_file = snp, dir = d)))
      again <- outcome(reml(r1))
    })
    expect_match(msg, paste0(name, "'"), fixed = TRUE, info = name)
    expect_match(msg, 'could not be read', fixed = TRUE, info = name)
    ## as after any call that fails: the earlier parameter file is back. The data
    ## are those of the new call, so the earlier result is refused
    expect_identical(readLines(par_file), before, info = name)
    expect_identical(list.files(d, all.files = TRUE), files, info = name)
    expect_match(again, "'renf90.dat'", fixed = TRUE, info = name)
    expect_identical(dats(seen), list(dat_y1), info = name)
    unlink(d, recursive = TRUE)
  }
})

test_that("a file that is missing when renumf90() runs is skipped, one that cannot be read is not (#326)", {
  src <- new_dir(); d <- new_dir()
  on.exit(unlink(c(src, d), recursive = TRUE))
  snp <- file.path(src, 'geno.txt')
  xref <- paste0(snp, '_XrefID')
  writeLines(c('1 012', '2 120', '3 201'), snp)
  call <- function() from_data('y1', options = paste('SNP_file', snp), dir = d)
  msg <- list()
  fits_of({
    msg$missing <- outcome(unreadable('geno.txt_XrefID', r <- call()))
    writeLines(c('1 1', '2 2', '3 3'), xref)
    msg$fit <- outcome(reml(r))
    msg$unreadable <- outcome(unreadable('geno.txt_XrefID', call()))
  })
  expect_identical(msg$missing, 'no error')
  expect_identical(msg$fit, 'no error')
  expect_match(msg$unreadable, "geno.txt_XrefID'", fixed = TRUE)
  expect_match(msg$unreadable, 'could not be read', fixed = TRUE)

  ## reading a folder without the data is no error either
  file.remove(file.path(d, 'renf90.dat'))
  expect_identical(parse_renumf90(d)$md5[['renf90.dat']], NA_character_)
})

test_that("a result without checksums is fitted with a warning at each fit (#326)", {
  d <- new_dir()
  on.exit(unlink(d, recursive = TRUE))
  seen <- fits_of({
    r <- from_data('y1', dir = d)
    r$md5 <- NULL
    for (f in list(reml, reml, gibbs, function(rn) outcome(validate(rn))))
      expect_warning(f(r), 'cannot be checked', fixed = TRUE)
  })
  expect_identical(dats(seen), rep(list(dat_y1), 4L))
})
