### postgsf90(): the SNP map given at fit time (#222) ###

context("postgsf90() gives postGSf90 the map given at fit time (#222)")

## postGSf90 1.89 takes the chromosome and position of each SNP from OPTION
## map_file. The map given at fit time (genomic = list(map_file = ...)) reached
## preGSf90 only: BLUPF90+'s parameter file, from which postgsf90() builds
## postGSf90's, never named it. postGSf90 then gave every SNP chromosome 1,
## position 1, and windows_variance_mbp made a single window. And
## postgs_parameters() renamed any OPTION map_file to OPTION chrinfo, which
## postGSf90 1.89 refuses as deprecated, writing no SNP results.
##
## preGSf90 and postGSf90 are mocked: what is checked is the parameter file
## postGSf90 is handed, read back from disk.

## A pedigree of the three genotyped animals, coded as given.
ped_1to3 <- function()
  suppressWarnings(
    build_pedigree(1:3, data = data.frame(self = 1:3, dad = c(0L, 0L, 1L),
                                          mum = c(0L, 0L, 2L))))

## The genotype file and the map, in two different directories, so that only
## the name the map is staged under can be right in a parameter file.
input_files <- function() {
  src <- breedR_workdir()
  dir.create(file.path(src, 'maps'))
  snp <- file.path(src, 'geno.txt')
  writeLines(c('1 0120', '2 1111', '3 2222'), snp)
  map <- file.path(src, 'maps', 'chip_map.txt')
  writeLines(c('SNP_ID CHR POS', 'a 1 100', 'b 1 200', 'c 2 100',
               'd 2 300'), map)
  list(dir = src, snp = snp, map = map)
}

## The genomic pipeline of a fit, preGSf90 mocked. Returns the options it
## leaves for BLUPF90+ (and so for the fit's parameter file) and the files in
## the fit's directory.
run_pipeline <- function(genomic) {
  wd <- breedR_workdir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  local_mocked_bindings(
    write.progsf90 = function(...) invisible(NULL),
    check_genomic_programs = function(...) TRUE,
    run_pregsf90 = function(dir, bin_path) {
      writeLines('', file.path(dir, 'GimA22i'))
      'preGSf90 ran'
    }, .package = 'breedR')
  out <- run_pregsf90_pipeline(genomic, character(0),
                               list(parameter = list(options = NULL)),
                               wd, wd, pedigree = ped_1to3())
  list(options = out$pf90$parameter$options, files = list.files(wd))
}

fake_fit <- function(wd)
  structure(list(genomic = list(save_ginverse = TRUE), reml = list(dir = wd)),
            class = c('breedR', 'remlf90'))

## A fit's directory whose parameter file ends in the OPTION lines `opts`, as
## write.progsf90() writes them.
fit_dir <- function(opts) {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(c('DATAFILE', 'data', 'OPTION sol se', 'OPTION method VCE',
               paste('OPTION', opts)), file.path(wd, 'parameters'))
  wd
}

## postgsf90() on that directory. Returns the parameter file postGSf90 was
## handed, as it was on disk when postGSf90 ran. The maps it names are not
## written, so the results are not read (#277 reads the SNP_IDs from the map).
postgs_parfile <- function(wd, ...) {
  seen <- NULL
  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    parse_postgsf90 = function(dir, ...) list(),
    run_postgsf90 = function(dir, bin_path, par_name) {
      seen <<- readLines(file.path(dir, par_name))
      writeLines(c(paste('trait effect snp chr pos snp_effect weight',
                         'variance_explained var_a_hat'),
                   '1 2 1 1 100 0.25 1.5 0 0'), file.path(dir, 'snp_sol'))
      'postGSf90 ran'
    }, .package = 'breedR')
  postgsf90(fake_fit(wd), ...)
  seen
}

map_lines <- function(par) grep('^OPTION (map_file|chrinfo)\\b', par,
                                value = TRUE)


test_that("the fit's parameter file names the map preGSf90 read (#222)", {
  f <- input_files()
  on.exit(unlink(f$dir, recursive = TRUE), add = TRUE)

  got <- run_pipeline(list(snp_file = f$snp, map_file = f$map))
  ## the map is staged in the fit's directory under its own name
  expect_true('chip_map.txt' %in% got$files)
  ## Before #222 the options were 'SNP_file geno.txt' and 'readGimA22i' only.
  expect_identical(grep('^map_file\\b', got$options, value = TRUE),
                   'map_file chip_map.txt')

  ## no map, no map line
  got <- run_pipeline(list(snp_file = f$snp))
  expect_false(any(grepl('^(map_file|chrinfo)\\b', got$options)))
})

test_that("postGSf90 is handed the fit's map as OPTION map_file (#222)", {
  f <- input_files()
  on.exit(unlink(f$dir, recursive = TRUE), add = TRUE)

  wd <- fit_dir(run_pipeline(list(snp_file = f$snp,
                                  map_file = f$map))$options)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  ## Before #222 postGSf90 was handed no map line at all.
  expect_identical(map_lines(postgs_parfile(wd, windows_variance_mbp = 1)),
                   'OPTION map_file chip_map.txt')
})

test_that("OPTION map_file is not renamed to chrinfo, which postGSf90 1.89 refuses (#222)", {
  par <- c('DATAFILE', 'data', 'OPTION sol se', 'OPTION SNP_file geno.txt',
           'OPTION map_file m.txt', 'OPTION readGimA22i')

  postgs <- postgs_parameters(par, 'Manhattan_plot_R')
  ## Before #222: 'OPTION chrinfo m.txt'.
  expect_identical(map_lines(postgs), 'OPTION map_file m.txt')
  expect_false(any(grepl('chrinfo', postgs)))

  ## the same through postgsf90(), on a fit whose BLUPF90+ options name the map
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file m.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  expect_identical(map_lines(postgs_parfile(wd)), 'OPTION map_file m.txt')
})

## A map named in postgsf90()'s extra_options is the one postGSf90 reads, for
## that call. postGSf90 1.89 reads the first OPTION map_file and ignores later
## ones, and the fit's line comes first, so the fit's is left out.
test_that("a map_file in postgsf90()'s extra_options replaces the fit's (#222)", {
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file m.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  par <- postgs_parfile(wd, extra_options = 'map_file other_map.txt')
  ## Before #222: 'OPTION chrinfo m.txt' and 'OPTION map_file other_map.txt'.
  expect_identical(map_lines(par), 'OPTION map_file other_map.txt')
})

## A chrinfo in extra_options replaces the fit's map_file in the same way: with
## the fit's line kept, postGSf90 would place the SNPs by the fit's map and
## ignore the map the user named. postGSf90 1.89 refuses chrinfo, so the call
## stops, and postgsf90() says so (#237).
test_that("a chrinfo in postgsf90()'s extra_options replaces the fit's map_file (#222)", {
  wd <- fit_dir(c('SNP_file geno.txt', 'map_file m.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  par <- postgs_parfile(wd, extra_options = 'chrinfo other_map.txt')
  ## Before: 'OPTION map_file m.txt' and 'OPTION chrinfo other_map.txt'.
  expect_identical(map_lines(par), 'OPTION chrinfo other_map.txt')
})

## extra_options are passed on as given, a chrinfo included; postGSf90 1.89
## then stops, and postgsf90() says so (#237).
test_that("a chrinfo in extra_options reaches postGSf90 as given (#222)", {
  wd <- fit_dir(c('SNP_file geno.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  expect_identical(map_lines(postgs_parfile(wd, extra_options = 'chrinfo m.txt')),
                   'OPTION chrinfo m.txt')
})

test_that("a fit without a map gives postGSf90 no map line (#222)", {
  wd <- fit_dir(c('SNP_file geno.txt', 'readGimA22i'))
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  expect_identical(map_lines(postgs_parfile(wd)), character(0))
})
