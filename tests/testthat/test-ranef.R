context("Names of the random effects and their standard errors")

## parse_results() keeps the solutions file's row numbers as the names of each
## effect's values and s.e. ranef() relabels the levels (animals, or the rows
## of a generic structure matrix), and must relabel the s.e. alike: otherwise
## a lookup by name returns another level's s.e. (issue #60).

test_that("the s.e. of the genetic effect is named by animal", {

  res <- load_res("ped_ar")
  expect_null(attr(get_pedigree(res), 'map'))   # not recoded: labels are the ids
  g <- ranef(res)$genetic
  se <- attr(g, 'se')
  lab <- as.character(get_pedigree(res)@label)

  expect_identical(names(g), lab)
  expect_identical(names(se), lab)

  ## the solutions list the animals in code order, so animal 1000's s.e. is
  ## the 1000th of the effect. The name '1000' used to belong to animal 986.
  expect_identical(lab[1000], '1000')
  expect_equal(se[['1000']], res$ranef$genetic[[1]]$s.e.[1000])
})


test_that("the s.e. of a generic effect is named like its values", {

  ## A fit reduced to what ranef() reads: a generic effect whose structure
  ## matrix names its levels, and its parsed solutions, which are named by
  ## their row in the solutions file.
  lv <- c('a', 'b', 'c')
  cov.mat <- diag(3)
  dimnames(cov.mat) <- list(lv, lv)
  res <- structure(
    list(components = list(pedigree = FALSE),
         effects = list(
           g = effect_group(list(generic(incidence = diag(3),
                                         covariance = cov.mat)),
                            cov.ini = 1, ntraits = 1)),
         ranef = list(
           g = list(data.frame(value = c(0.1, 0.2, 0.3),
                               s.e. = c(1, 2, 3),
                               row.names = 5:7)))),
    class = 'remlf90')

  g <- ranef(res)$g
  expect_identical(names(g), lv)
  expect_identical(names(attr(g, 'se')), lv)
  expect_equal(attr(g, 'se')[['b']], 2)
})


test_that("genetic values are named by the ids the pedigree was given, when it is recoded (#63)", {

  ## Parents 3 and 4 are coded above their offspring 1 and 2, so
  ## build_pedigree() recodes 3, 4, 1, 2 as 1, 2, 3, 4. Every internal code
  ## is another animal's id: named by them, animal 1's value was found
  ## under '3', and animal 3's under '1'.
  ped <- suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(3, 4, 1, 2), dad = c(0, 0, 3, 3), mum = c(0, 0, 4, 4))))
  expect_identical(attr(ped, 'map'), c(3L, 4L, 1L, 2L))

  ## The solutions list the animals by internal code: row k is the animal
  ## recoded as k
  id  <- c(2, 1, 2)
  res <- structure(
    list(components = list(pedigree = TRUE),
         effects = list(genetic = effect_group(
           list(direct = additive_genetic_animal(ped, id)),
           cov.ini = 1, ntraits = 1)),
         ranef = list(genetic = list(data.frame(
           value = c(0.1, 0.2, 0.3, 0.4), s.e. = c(1, 2, 3, 4),
           row.names = 1:4)))),
    class = 'remlf90')

  g  <- ranef(res)$genetic
  se <- attr(g, 'se')
  expect_identical(names(g), c('3', '4', '1', '2'))
  expect_identical(names(se), names(g))

  ## renamed only: the same numbers in the same order
  expect_identical(as.numeric(g),  c(0.1, 0.2, 0.3, 0.4))
  expect_identical(as.numeric(se), c(1, 2, 3, 4))

  ## each id finds its own animal
  expect_identical(g[['1']], 0.3)
  expect_identical(se[['3']], 1)

  ## and the column each record points to is named by the record's id
  Z <- as.matrix(res$effects$genetic$effects$direct$incidence.matrix)
  expect_identical(names(g)[apply(Z, 1, which.max)], as.character(id))
})

test_that("pedigree_labels() translates recoded codes back, and leaves others alone (#63)", {
  p0 <- build_pedigree(1:3, data = data.frame(self = 1:4, dad = c(0, 0, 1, 1),
                                              mum = c(0, 0, 2, 2)))
  expect_null(attr(p0, 'map'))
  expect_identical(pedigree_labels(p0), p0@label)

  ## gaps, and offspring coded below a parent
  p1 <- suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(30, 7, 12, 5), dad = c(0, 0, 30, 12), mum = c(0, 0, 7, 7))))
  map <- attr(p1, 'map')
  expect_identical(pedigree_labels(p1),
                   as.character(match(as.integer(p1@label), map)))
  expect_identical(map[as.integer(pedigree_labels(p1))], seq_along(p1@label))
})

test_that("a single-level, multi-trait generic effect keeps its trait names (#78)", {
  ## ldf2matrix() drops the trait x level matrix to a vector when the effect
  ## has one level, and that vector is already named by trait (drop() keeps
  ## the surviving dimnames). label_levels() used to relabel it with the
  ## (single) level name regardless, via names(y) <- nm: since nm has length
  ## 1 and y has length ntraits, this silently replaced the second trait's
  ## name with NA instead of erroring.
  lv <- "onlyrow"
  cov.mat <- diag(1); dimnames(cov.mat) <- list(lv, lv)
  res <- structure(
    list(components = list(pedigree = FALSE),
         effects = list(
           g = effect_group(list(generic(incidence = diag(1), covariance = cov.mat)),
                             cov.ini = diag(2), ntraits = 2)),
         ranef = list(
           g = list(y1 = data.frame(value = 0.1, s.e. = 1, row.names = "1"),
                     y2 = data.frame(value = 0.2, s.e. = 2, row.names = "1")))),
    class = 'remlf90')

  g <- ranef(res)$g
  expect_identical(names(g), c("y1", "y2"))
  expect_identical(names(attr(g, "se")), c("y1", "y2"))
  expect_equal(g[["y2"]], 0.2)
  expect_equal(attr(g, "se")[["y2"]], 2)
})

test_that("a single-trait level/label mismatch with the pedigree still errors (#78)", {
  ## label_levels()'s guard against relabelling a trait-collapsed vector must
  ## not also swallow a genuine level/label length mismatch in the
  ## single-trait case: that must still error, exactly as on unmodified
  ## label_levels() (names(y) <- nm with mismatched lengths), rather than
  ## silently keep the solutions-file row numbers as level names -- which, in
  ## a numeric pedigree, read as other animals' ids (the #60 failure class).
  ped <- suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(3, 4, 1, 2), dad = c(0, 0, 3, 3), mum = c(0, 0, 4, 4))))
  id  <- c(2, 1, 2)
  res <- structure(
    list(components = list(pedigree = TRUE),
         effects = list(genetic = effect_group(
           list(direct = additive_genetic_animal(ped, id)),
           cov.ini = 1, ntraits = 1)),
         ranef = list(genetic = list(data.frame(
           value = c(0.1, 0.2, 0.3), s.e. = c(1, 2, 3), row.names = 1:3)))),
    class = 'remlf90')

  expect_error(ranef(res), "must be the same length")
})


## The permanent environmental competition effect (pec) has one level per
## record, in the order of the data. The levels of a spatial effect are the
## cells of a grid, the knots of the splines or the blocks. Neither was
## relabelled, so both kept the row numbers of the solutions file as names,
## next to genetic effects named by individual: a row number reads as an
## individual's code, and is not one (issue #177).

## A competition fit reduced to what ranef() reads. Nine trees on a 3 x 3
## grid, in an order that is not that of the pedigree, and three parents coded
## above them, so that build_pedigree() recodes. The solutions are named by
## their row in the solutions file, after the intercept: p rows for each
## genetic effect, then one row per record for pec.
pec_fit <- function(ntraits = 1) {
  id    <- c(20, 6, 12, 8, 26, 4, 15, 10, 18)
  coord <- expand.grid(x = 1:3, y = 1:3)
  ped <- suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = id, dad = rep(c(40, 41), length.out = 9), mum = 43)))
  p <- length(ped@label)
  n <- length(id)

  ## trait t's solutions are those of the first trait plus t - 1
  sol <- function(value, rows) {
    ans <- lapply(seq_len(ntraits), function(t)
      data.frame(value = value + t - 1, s.e. = 10 * (value + t - 1),
                 row.names = rows))
    if (ntraits > 1) names(ans) <- paste0('y', seq_len(ntraits))
    ans
  }
  res <- structure(
    list(components = list(pedigree = TRUE, spatial = FALSE),
         effects = list(
           genetic = effect_group(
             list(genetic_direct = additive_genetic_animal(ped, id),
                  genetic_competition = additive_genetic_competition(
                    ped, coord, id, decay = 1)),
             cov.ini = diag(2 * ntraits), ntraits = ntraits),
           pec = effect_group(
             list(pec = permanent_environmental_competition(coord, decay = 1)),
             cov.ini = diag(ntraits), ntraits = ntraits)),
         ranef = list(
           genetic_direct      = sol(seq_len(p) / 100, 1 + seq_len(p)),
           genetic_competition = sol(seq_len(p) / 10, 1 + p + seq_len(p)),
           pec                 = sol(seq_len(n), 1 + 2 * p + seq_len(n)))),
    class = 'remlf90')
  list(res = res, id = id, ped = ped)
}

test_that("the pec effect and its s.e. are named by the tree of each record (#177)", {

  f   <- pec_fit()
  id  <- f$id
  n   <- length(id)
  rr  <- ranef(f$res)
  pec <- rr$pec
  se  <- attr(pec, 'se')

  ## The pedigree is recoded, and no tree's code is its internal code or the
  ## position of its record: named by either, every name would be another
  ## tree's. Tree 26 has the code of the first of the pec rows in the
  ## solutions (26 to 34), so that a lookup by that row number succeeds and
  ## returns another tree's value.
  code <- pedigree_index(f$ped, id)
  expect_false(is.null(attr(f$ped, 'map')))
  expect_false(any(id == code))
  expect_false(any(id == seq_len(n)))
  expect_identical(rownames(f$res$ranef$pec[[1]])[1], '26')

  ## one name per record, in the order of the data
  expect_identical(names(pec), as.character(id))
  expect_identical(names(se), names(pec))

  ## renamed only: the same numbers in the same order
  expect_identical(as.numeric(pec), as.numeric(seq_len(n)))
  expect_identical(as.numeric(se), 10 * seq_len(n))

  ## each code finds its own tree: the value of record k is k
  for (k in seq_len(n)) {
    expect_identical(pec[[as.character(id[k])]], as.numeric(k))
    expect_identical(se[[as.character(id[k])]], 10 * k)
  }

  ## and it is the name the genetic effects give to the same tree, which
  ## are named as before
  lab <- pedigree_labels(f$ped)
  expect_identical(names(rr$genetic_direct), lab)
  expect_identical(names(attr(rr$genetic_direct, 'se')), lab)
  expect_identical(names(rr$genetic_competition), lab)
  expect_identical(names(attr(rr$genetic_competition, 'se')), lab)
  Z <- as.matrix(f$res$effects$genetic$effects$genetic_direct$incidence.matrix)
  expect_identical(names(rr$genetic_direct)[apply(Z, 1, which.max)], names(pec))
})

test_that("the rows of a multi-trait pec effect and of its s.e. are named by tree (#177)", {

  f   <- pec_fit(ntraits = 2)
  id  <- f$id
  n   <- length(id)
  pec <- ranef(f$res)$pec
  se  <- attr(pec, 'se')

  expect_identical(dimnames(pec), list(as.character(id), c('y1', 'y2')))
  expect_identical(dimnames(se), dimnames(pec))
  expect_null(names(pec))

  ## the same numbers in the same places
  expect_identical(matrix(as.numeric(pec), nrow = n),
                   cbind(seq_len(n), seq_len(n) + 1))
  expect_identical(matrix(as.numeric(se), nrow = n),
                   10 * cbind(seq_len(n), seq_len(n) + 1))
  for (k in seq_len(n))
    expect_identical(pec[as.character(id[k]), ], c(y1 = k, y2 = k + 1))
})


test_that("the spatial effect and its s.e. have no names (#177)", {

  ## AR without and with a genetic effect, splines and blocks. The names
  ## were the rows of the solutions file: 16 to 1167 in the first fit.
  for (key in c('ar', 'ped_ar', 'spl', 'blk')) {
    res <- load_res(key)
    sp  <- ranef(res)$spatial
    se  <- attr(sp, 'se')

    expect_null(names(sp), info = key)
    expect_null(names(se), info = key)

    ## the same numbers in the same order: one per column of the incidence
    ## matrix of the effect
    expect_identical(as.numeric(sp), res$ranef$spatial[[1]]$value, info = key)
    expect_identical(as.numeric(se), res$ranef$spatial[[1]]$s.e., info = key)
    expect_identical(length(sp), ncol(model.matrix(res)$spatial), info = key)
  }
})

test_that("a multi-trait spatial effect has trait names and no level names (#177)", {

  ## A fit reduced to what ranef() reads: a spatial effect of four blocks,
  ## and its solutions for two traits, named by their row in the solutions
  ## file. With two traits, these are the rows of the first one: 3, 5, 7, 9
  coord <- expand.grid(x = 1:4, y = 1:4)
  spatial_fit <- function(block, rows) {
    structure(
      list(components = list(pedigree = FALSE, spatial = TRUE),
           effects = list(spatial = effect_group(
             list(blocks = breedr_blocks(coord, block)),
             cov.ini = diag(2), ntraits = 2)),
           ranef = list(spatial = list(
             y1 = data.frame(value = rows / 10, s.e. = rows,
                             row.names = rows),
             y2 = data.frame(value = rows / 5, s.e. = 2 * rows,
                             row.names = rows)))),
      class = 'remlf90')
  }

  rows <- c(3, 5, 7, 9)
  sp <- ranef(spatial_fit(factor(rep(1:4, each = 4)), rows))$spatial
  se <- attr(sp, 'se')
  expect_identical(dimnames(sp), list(NULL, c('y1', 'y2')))
  expect_identical(dimnames(se), list(NULL, c('y1', 'y2')))
  expect_identical(matrix(as.numeric(sp), nrow = 4), cbind(rows / 10, rows / 5))
  expect_identical(matrix(as.numeric(se), nrow = 4),
                   unname(cbind(rows, 2 * rows)))

  ## With a single level the values are a vector named by trait, as for any
  ## other effect (#78): those names are not level names, and stay
  sp1 <- ranef(spatial_fit(factor(rep(1, 16)), 3))$spatial
  expect_identical(names(sp1), c('y1', 'y2'))
  expect_identical(names(attr(sp1, 'se')), c('y1', 'y2'))
  expect_equal(sp1[['y2']], 0.6)
})


test_that("a random factor is named by its levels, next to an unnamed spatial effect", {

  ## not part of #177: these names come from parse_results() and stay
  res <- load_res("ar")
  gg  <- ranef(res)$gg
  expect_identical(names(gg), levels(res$mf$gg))
  expect_identical(names(attr(gg, 'se')), levels(res$mf$gg))

  res <- load_res("mt")
  bl  <- ranef(res)$block
  expect_identical(rownames(bl), levels(res$mf$block))
  expect_identical(rownames(attr(bl, 'se')), levels(res$mf$block))
})


test_that("a random factor named 'spatial' keeps its level names (#177)", {

  ## With no spatial component, a random factor may be called 'spatial'.
  ## parse_results() then sets components$spatial all the same, as it does
  ## for any effect of that name, and names the solutions by the levels of
  ## the factor. Those names are labels, not row numbers, and must stay: the
  ## spatial effect is told by its class, not by its name.
  lv  <- paste0('s', 1:5)
  fac <- factor(rep(lv, times = 2))
  factor_fit <- function(ntraits) {
    sol <- lapply(seq_len(ntraits), function(t)
      data.frame(value = seq_along(lv) / 10 + t, s.e. = seq_along(lv) + t,
                 row.names = lv))
    if (ntraits > 1) names(sol) <- paste0('y', seq_len(ntraits))
    structure(
      list(components = list(pedigree = FALSE, spatial = TRUE),
           effects = list(spatial = effect_group(
             list(diagonal(fac)), cov.ini = diag(ntraits), ntraits = ntraits)),
           ranef = list(spatial = sol)),
      class = 'remlf90')
  }

  s <- ranef(factor_fit(1))$spatial
  expect_identical(names(s), lv)
  expect_identical(names(attr(s, 'se')), lv)
  expect_equal(unname(s['s3']), 1.3)
  expect_equal(unname(attr(s, 'se')['s3']), 4)

  s2 <- ranef(factor_fit(2))$spatial
  expect_identical(dimnames(s2), list(lv, c('y1', 'y2')))
  expect_identical(dimnames(attr(s2, 'se')), list(lv, c('y1', 'y2')))
  expect_equal(s2['s3', ], c(y1 = 1.3, y2 = 2.3))

  ## nor does a fixed covariate of that name, which is not a group of
  ## effects, stop ranef()
  res <- structure(
    list(components = list(pedigree = FALSE, spatial = TRUE),
         effects = list(spatial = fixed(as.numeric(seq_along(fac))),
                        f = effect_group(list(diagonal(fac)), cov.ini = 1,
                                         ntraits = 1)),
         ranef = list(f = list(data.frame(value = seq_along(lv) / 10,
                                          s.e. = seq_along(lv),
                                          row.names = lv)))),
    class = 'remlf90')
  expect_identical(names(ranef(res)), 'f')
  expect_identical(names(ranef(res)$f), lv)
})


test_that("plot() of the random effects draws one point per unnamed level (#177)", {

  ## An unnamed effect is labelled by position. For a single level the
  ## positions were taken as seq.int() of its value, so the number of points
  ## drawn depended on the estimate: two for 2.7, three for -1.5. A spatial
  ## effect of a single block, now unnamed, reaches that.
  ##
  ## plot.ranef.breedR() builds the plot with aes_string(), which ggplot2
  ## has deprecated: that warning is muffled here, and no other.
  plot_data <- function(x) withCallingHandlers(
    plot(x)$data,
    lifecycle_warning_deprecated = function(w) invokeRestart('muffleWarning'))

  coord <- expand.grid(x = 1:4, y = 1:4)
  for (v in c(2.7, -1.5, 0.3)) {
    res <- structure(
      list(components = list(pedigree = FALSE, spatial = TRUE),
           effects = list(spatial = effect_group(
             list(blocks = breedr_blocks(coord, factor(rep(1, 16)))),
             cov.ini = 1, ntraits = 1)),
           ranef = list(spatial = list(
             data.frame(value = v, s.e. = 0.5, row.names = 2)))),
      class = 'remlf90')
    rr <- ranef(res)
    expect_null(names(rr$spatial))

    pd <- plot_data(rr)
    expect_identical(nrow(pd), 1L, info = paste('value', v))
    expect_identical(pd$BLUP, v, info = paste('value', v))
    expect_identical(pd$level, 1L, info = paste('value', v))
  }

  ## several unnamed levels are labelled 1 to n, as before
  rr <- structure(
    list(spatial = structure(c(0.4, 0.5, 0.6), se = c(1, 1, 1))),
    class = c('ranef.breedR', 'breedR_estimates'))
  pd <- plot_data(rr)
  expect_identical(pd$level, 1:3)
  expect_identical(pd$BLUP, c(0.4, 0.5, 0.6))
})


## coef() binds the stored solutions, whose row names are the rows of the
## backend's solutions file, or 1, 2, ... in a fit that uses `traits`. For
## the genetic, pec, spatial and generic effects those numbers read as codes
## of individuals and are not: a lookup of a breeding value by an
## individual's code returned another individual's value. coef() takes the
## names of these levels from ranef(), and leaves the values and their order
## as they were (issue #200).

test_that("coef() names genetic levels by individual and spatial ones by position (#200)", {

  res <- load_res("ped_ar")
  cf  <- coef(res)
  rr  <- ranef(res)
  ng  <- nlevels(res$mf$gg)
  ni  <- length(rr$genetic)
  ns  <- ncol(model.matrix(res)$spatial)
  expect_identical(length(cf), ng + ni + ns)

  ## the same numbers in the same order
  expect_identical(unname(cf), c(res$fixed$gg[[1]]$value,
                                 res$ranef$genetic[[1]]$value,
                                 res$ranef$spatial[[1]]$value))

  ## the fixed effect is named as before
  expect_identical(names(cf)[seq_len(ng)], paste0('gg.', levels(res$mf$gg)))
  ## the genetic effect by individual, as in ranef()
  expect_identical(names(cf)[ng + seq_len(ni)],
                   paste0('genetic.', names(rr$genetic)))
  ## and the spatial effect by the position of its levels
  expect_identical(names(cf)[ng + ni + seq_len(ns)],
                   paste0('spatial.', seq_len(ns)))

  ## a lookup by an individual's code finds that individual. 'genetic.15'
  ## used to be the first individual of the pedigree
  for (id in c('15', '92', '1000', '1'))
    expect_identical(cf[[paste0('genetic.', id)]], rr$genetic[[id]], info = id)
})

test_that("coef() keeps the names of a random factor and numbers the spatial levels (#200)", {

  res <- load_res("ar")
  cf  <- coef(res)
  gg  <- ranef(res)$gg
  ns  <- ncol(model.matrix(res)$spatial)
  expect_identical(length(cf), 1L + length(gg) + ns)
  expect_identical(unname(cf), c(res$fixed$Intercept[[1]]$value,
                                 res$ranef$gg[[1]]$value,
                                 res$ranef$spatial[[1]]$value))
  expect_identical(names(cf),
                   c('Intercept', paste0('gg.', levels(res$mf$gg)),
                     paste0('spatial.', seq_len(ns))))
})

test_that("coef() names the levels of multi-trait genetic effects by individual (#200)", {

  ## Both fixtures have recoded pedigrees, with two traits
  for (key in c('mt', 'mtcp')) {
    res    <- load_res(key)
    cf     <- coef(res)
    rr     <- ranef(res)
    lv     <- levels(res$mf$orig)
    traits <- names(res$fixed$orig)
    nf     <- length(traits) * length(lv)

    ## the same numbers in the same order
    expect_identical(unname(cf),
                     c(as.vector(fixef(res)$orig),
                       unlist(lapply(rr, as.vector), use.names = FALSE)),
                     info = key)

    ## the fixed effect, and the random factor of 'mt', named as before
    expect_identical(names(cf)[seq_len(nf)],
                     paste('orig', rep(traits, each = length(lv)), lv,
                           sep = '.'), info = key)

    ## each random effect: effect, trait, level as in ranef()
    pos <- nf
    for (k in names(rr)) {
      g <- rr[[k]]
      expect_identical(names(cf)[pos + seq_along(g)],
                       paste(k, rep(colnames(g), each = nrow(g)), rownames(g),
                             sep = '.'), info = paste(key, k))
      pos <- pos + length(g)
    }
    expect_identical(pos, length(cf), info = key)

    ## a lookup by an individual's code finds that individual
    for (k in grep('genetic', names(rr), value = TRUE)) {
      g <- rr[[k]]
      for (id in rownames(g)[c(1, 10, nrow(g))])
        for (tr in traits)
          expect_identical(cf[[paste(k, tr, id, sep = '.')]], g[id, tr],
                           info = paste(key, k, tr, id))
    }
  }
})

test_that("coef() names the pec levels by the individual of each record (#200)", {

  for (ntraits in 1:2) {
    f   <- pec_fit(ntraits)
    id  <- f$id
    n   <- length(id)
    lab <- pedigree_labels(f$ped)
    p   <- length(lab)
    cf  <- coef(f$res)

    tr  <- if (ntraits > 1) paste0('y', seq_len(ntraits))
    nms <- function(k, lev)
      if (is.null(tr)) paste(k, lev, sep = '.')
      else paste(k, rep(tr, each = length(lev)), lev, sep = '.')
    expect_identical(names(cf),
                     c(nms('genetic_direct', lab),
                       nms('genetic_competition', lab),
                       nms('pec', as.character(id))),
                     info = paste('ntraits', ntraits))

    ## the same numbers in the same order: trait t adds t - 1, computed as
    ## pec_fit() does
    by_trait <- function(value)
      unlist(lapply(seq_len(ntraits), function(t) value + t - 1))
    expect_identical(unname(cf),
                     c(by_trait(seq_len(p) / 100), by_trait(seq_len(p) / 10),
                       by_trait(seq_len(n))),
                     info = paste('ntraits', ntraits))

    ## tree 26 has the 5th record. 'pec.26' used to be the first record
    if (ntraits == 1) {
      expect_identical(cf[['pec.26']], 5)
    } else {
      expect_identical(cf[['pec.y1.26']], 5)
      expect_identical(cf[['pec.y2.26']], 6)
    }
  }
})

test_that("coef() names the levels of a genetic effect restricted by traits by individual (#200)", {

  ## In a fit that uses `traits`, the solutions of each effect are numbered
  ## 1, 2, ... The pedigree recodes 3, 4, 1, 2 as 1, 2, 3, 4, so each of
  ## these numbers is the code of another individual.
  ped <- suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(3, 4, 1, 2), dad = c(0, 0, 3, 3), mum = c(0, 0, 4, 4))))
  d  <- data.frame(y1 = c(1, 2, 3), y2 = c(3, 2, 4))
  data <- d   # build.mf() takes the data from a variable called 'data'
  mf <- build.mf(call('remlf90', fixed = cbind(y1, y2) ~ 1, data = quote(d)))
  sol <- function(value, rows)
    data.frame(value = value, s.e. = ifelse(is.na(value), NA_real_, 1),
               row.names = rows)
  res <- structure(
    list(mf = mf,
         components = list(pedigree = TRUE),
         effects = list(genetic = effect_group(
           list(genetic = additive_genetic_animal(ped, c(2, 1, 2))),
           cov.ini = diag(2), ntraits = 2,
           trait.active = c(y1 = TRUE, y2 = FALSE))),
         fixed = list(Intercept = list(y1 = sol(10, '1'), y2 = sol(20, '1'))),
         ranef = list(genetic = list(
           y1 = sol(c(0.1, 0.2, 0.3, 0.4), 1:4),
           y2 = sol(rep(NA_real_, 4), 1:4)))),
    class = 'remlf90')

  cf <- coef(res)
  expect_identical(names(cf),
                   c('Intercept.y1', 'Intercept.y2',
                     paste('genetic', rep(c('y1', 'y2'), each = 4),
                           c(3, 4, 1, 2), sep = '.')))
  expect_identical(unname(cf), c(10, 20, 0.1, 0.2, 0.3, 0.4, NA, NA, NA, NA))
  expect_identical(cf[['genetic.y1.1']], 0.3)
})

test_that("coef() names a generic effect by the rows of its structure matrix (#200)", {

  ## Six records on a 3 x 2 grid: a generic effect whose structure matrix
  ## names its levels, solved in rows 2 to 4, and a spatial effect of a
  ## single block, whose one coefficient has no level label
  lv <- c('a', 'b', 'c')
  cov.mat <- diag(3)
  dimnames(cov.mat) <- list(lv, lv)
  coord <- expand.grid(x = 1:3, y = 1:2)
  res <- structure(
    list(components = list(pedigree = FALSE, spatial = TRUE),
         effects = list(
           g = effect_group(list(generic(incidence = rbind(diag(3), diag(3)),
                                         covariance = cov.mat)),
                            cov.ini = 1, ntraits = 1),
           spatial = effect_group(
             list(blocks = breedr_blocks(coord, factor(rep(1, 6)))),
             cov.ini = 1, ntraits = 1)),
         fixed = list(Intercept = list(
           data.frame(value = 10, s.e. = 1, row.names = 1))),
         ranef = list(
           g = list(data.frame(value = c(0.1, 0.2, 0.3), s.e. = c(1, 2, 3),
                               row.names = 2:4)),
           spatial = list(data.frame(value = 0.5, s.e. = 1, row.names = 5)))),
    class = 'remlf90')

  cf <- coef(res)
  expect_identical(names(cf), c('Intercept', 'g.a', 'g.b', 'g.c', 'spatial'))
  expect_identical(unname(cf), c(10, 0.1, 0.2, 0.3, 0.5))
  expect_identical(cf[['g.b']], 0.2)
})


## ranef() told the genetic effects, and the generic effects to name by their
## structure matrix, by searching the names of the effects for 'genetic' and
## 'spatial'. A generic effect whose name contained either word, a random
## factor whose name contained 'genetic', or a generic effect renamed
## generic_genetic or generic_spatial because it was called genetic or
## spatial, was caught: named by the pedigree, so that a lookup by name
## returned another level's value or the names did not fit, or left with the
## row numbers of the solutions file. coef() takes its names from ranef()
## (issue #231).

## The pedigree of #63: build_pedigree() recodes 3, 4, 1, 2 as 1, 2, 3, 4, so
## the genetic effect is named '3', '4', '1', '2'
ped231 <- function()
  suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(3, 4, 1, 2), dad = c(0, 0, 3, 3), mum = c(0, 0, 4, 4))))

## A generic effect whose structure matrix names its levels lev, and the
## level of each record
generic231 <- function(lev, rec) {
  K <- diag(length(lev))
  dimnames(K) <- list(lev, lev)
  effect_group(list(generic(incidence = outer(rec, lev, `==`) * 1,
                            covariance = K)),
               cov.ini = 1, ntraits = 1)
}

## Solutions named by their row in the solutions file
sol231 <- function(value, rows)
  list(data.frame(value = value, s.e. = 10 * value, row.names = rows))

intercept231 <- list(Intercept = list(
  data.frame(value = 10, s.e. = 1, row.names = 1)))

## Each level of the effect k, looked up by its name in the structure matrix
## (lev), in ranef() and in coef(), has the value and the s.e. of the
## solution at the position of that name
expect_levels_by_name <- function(res, k, lev) {
  sol <- res$ranef[[k]][[1]]
  g   <- ranef(res)[[k]]
  cf  <- coef(res)
  expect_identical(names(g), lev, info = k)
  expect_identical(names(attr(g, 'se')), lev, info = k)
  for (i in lev) {
    expect_identical(g[[i]], sol$value[match(i, lev)], info = paste(k, i))
    expect_identical(attr(g, 'se')[[i]], sol$s.e.[match(i, lev)],
                     info = paste(k, i))
    expect_identical(cf[[paste0(k, '.', i)]], sol$value[match(i, lev)],
                     info = paste(k, i))
  }
}

test_that("a generic named genetic_* next to the genetic effect is named by its structure matrix (#231)", {

  ped <- ped231()
  lab <- pedigree_labels(ped)
  expect_identical(lab, c('3', '4', '1', '2'))
  id  <- c(2, 1, 4, 3)
  lev <- rev(lab)            # the user's own order of the individuals
  res <- structure(
    list(components = list(pedigree = TRUE),
         effects = list(
           genetic = effect_group(
             list(direct = additive_genetic_animal(ped, id)),
             cov.ini = 1, ntraits = 1),
           genetic_dom = generic231(lev, as.character(id))),
         fixed = intercept231,
         ranef = list(genetic     = sol231(c(0.1, 0.2, 0.3, 0.4), 2:5),
                      genetic_dom = sol231(c(1, 2, 3, 4), 6:9))),
    class = 'remlf90')

  ## named in pedigree order, '2' found the value of individual 3
  expect_levels_by_name(res, 'genetic_dom', lev)

  ## the column each record points to is named by the record's individual
  rr <- ranef(res)
  Z  <- as.matrix(res$effects$genetic_dom$effects[[1]]$incidence.matrix)
  expect_identical(names(rr$genetic_dom)[apply(Z, 1, which.max)],
                   as.character(id))

  ## the genetic effect is named as before
  expect_identical(names(rr$genetic), lab)
  expect_identical(names(attr(rr$genetic, 'se')), lab)
  expect_identical(as.numeric(rr$genetic), c(0.1, 0.2, 0.3, 0.4))
  expect_identical(coef(res)[['genetic.1']], 0.3)
})

test_that("a generic named genetic_* with fewer levels than the pedigree is named by its structure matrix (#231)", {

  ## one level per family, named by the code of the mother: these names
  ## did not fit the four individuals of the pedigree
  ped <- ped231()
  id  <- c(2, 1, 4, 3)
  lev <- c('7', '4')
  res <- structure(
    list(components = list(pedigree = TRUE),
         effects = list(
           genetic = effect_group(
             list(direct = additive_genetic_animal(ped, id)),
             cov.ini = 1, ntraits = 1),
           genetic_fam = generic231(lev, c('4', '4', '7', '7'))),
         fixed = intercept231,
         ranef = list(genetic     = sol231(c(0.1, 0.2, 0.3, 0.4), 2:5),
                      genetic_fam = sol231(c(1, 2), 6:7))),
    class = 'remlf90')

  expect_levels_by_name(res, 'genetic_fam', lev)
  expect_identical(names(ranef(res)$genetic), pedigree_labels(ped))
})

test_that("a generic named *spatial* or genetic_* without a pedigree is named by its structure matrix (#231)", {

  lev <- c('a', 'b', 'c')
  rec <- c('a', 'b', 'c', 'a', 'b', 'c')
  res <- structure(
    list(components = list(pedigree = FALSE),
         effects = list(fam_spatial = generic231(lev, rec),
                        genetic_fam = generic231(lev, rec)),
         fixed = intercept231,
         ranef = list(fam_spatial = sol231(c(1, 2, 3), 2:4),
                      genetic_fam = sol231(c(4, 5, 6), 5:7))),
    class = 'remlf90')

  ## both kept the row numbers of the solutions file
  expect_levels_by_name(res, 'fam_spatial', lev)
  expect_levels_by_name(res, 'genetic_fam', lev)
})

test_that("generic effects called genetic and spatial are named by their structure matrix (#231)", {

  ## remlf90() renames them generic_genetic and generic_spatial
  nm  <- generic_effect_names(list(genetic = 1, spatial = 1))
  expect_identical(nm, c('generic_genetic', 'generic_spatial'))

  ped <- ped231()
  id  <- c(2, 1, 4, 3)
  lev.g <- rev(pedigree_labels(ped))
  lev.s <- c('a', 'b', 'c')
  effects <- list(
    genetic = effect_group(list(direct = additive_genetic_animal(ped, id)),
                           cov.ini = 1, ntraits = 1),
    generic231(lev.g, as.character(id)),
    generic231(lev.s, c('a', 'b', 'c', 'a')))
  names(effects)[2:3] <- nm
  ranefs <- list(genetic = sol231(c(0.1, 0.2, 0.3, 0.4), 2:5),
                 sol231(c(1, 2, 3, 4), 6:9),
                 sol231(c(5, 6, 7), 10:12))
  names(ranefs)[2:3] <- nm
  res <- structure(
    list(components = list(pedigree = TRUE), effects = effects,
         fixed = intercept231, ranef = ranefs),
    class = 'remlf90')

  ## generic_genetic was named in pedigree order, generic_spatial by the
  ## rows of the solutions file
  expect_levels_by_name(res, 'generic_genetic', lev.g)
  expect_levels_by_name(res, 'generic_spatial', lev.s)
  expect_identical(names(ranef(res)$genetic), pedigree_labels(ped))
})

test_that("next to genetic, pec and spatial effects, a generic named genetic_* is named by its structure matrix (#231)", {

  ## The competition fit of #177, with a spatial effect of three blocks on
  ## its grid and a generic effect with one level per individual of the
  ## pedigree, in the reverse of the pedigree's order
  f   <- pec_fit()
  id  <- f$id
  n   <- length(id)
  lab <- pedigree_labels(f$ped)
  p   <- length(lab)
  lev <- rev(lab)
  res <- f$res
  res$components$spatial <- TRUE
  res$effects$spatial <- effect_group(
    list(blocks = breedr_blocks(expand.grid(x = 1:3, y = 1:3),
                                factor(rep(1:3, each = 3)))),
    cov.ini = 1, ntraits = 1)
  res$effects$genetic_dom <- generic231(lev, as.character(id))
  res$fixed <- intercept231
  res$ranef$spatial <- sol231(c(0.5, 0.6, 0.7), 1 + 2 * p + n + 1:3)
  res$ranef$genetic_dom <- sol231(100 + seq_len(p), 1 + 2 * p + n + 3 + seq_len(p))

  expect_levels_by_name(res, 'genetic_dom', lev)

  ## the other effects are named as before
  rr <- ranef(res)
  expect_identical(names(rr$genetic_direct), lab)
  expect_identical(names(rr$genetic_competition), lab)
  expect_identical(names(rr$pec), as.character(id))
  expect_identical(names(attr(rr$pec, 'se')), as.character(id))
  expect_null(names(rr$spatial))
  expect_null(names(attr(rr$spatial, 'se')))
  for (k in c('genetic_direct', 'genetic_competition', 'pec', 'spatial'))
    expect_identical(as.numeric(rr[[k]]), res$ranef[[k]][[1]]$value, info = k)

  expect_identical(names(coef(res)),
                   c('Intercept',
                     paste0('genetic_direct.', lab),
                     paste0('genetic_competition.', lab),
                     paste0('pec.', id),
                     paste0('spatial.', 1:3),
                     paste0('genetic_dom.', lev)))
})

test_that("a random factor named genetic_* keeps its level names (#231)", {

  ## parse_results() names the solutions of a random factor by its levels.
  ## Four levels, as many as the individuals of the pedigree: they were
  ## renamed by the pedigree, silently
  ped <- ped231()
  id  <- c(2, 1, 4, 3)
  lv  <- c('f1', 'f2', 'f3', 'f4')
  res <- structure(
    list(components = list(pedigree = TRUE),
         effects = list(
           genetic = effect_group(
             list(direct = additive_genetic_animal(ped, id)),
             cov.ini = 1, ntraits = 1),
           genetic_x = effect_group(list(diagonal(factor(c(lv, lv)))),
                                    cov.ini = 1, ntraits = 1)),
         fixed = intercept231,
         ranef = list(genetic   = sol231(c(0.1, 0.2, 0.3, 0.4), 2:5),
                      genetic_x = sol231(c(1, 2, 3, 4), lv))),
    class = 'remlf90')

  expect_levels_by_name(res, 'genetic_x', lv)
  expect_identical(names(ranef(res)$genetic), pedigree_labels(ped))
})
