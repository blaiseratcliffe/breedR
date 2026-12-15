## ----setup, include = FALSE---------------------------------------------------
library(breedR)
library(ggplot2)


## ----fit-additive-genetic-ai, message = FALSE---------------------------------
res.animal <- remlf90(fixed  = phe_X ~ 1,
                      random = ~ gg,
                      genetic = list(model = 'add_animal', 
                                     pedigree = globulus[, 1:3],
                                     id = 'self'), 
                      data = globulus)
summary(res.animal)


## ----globulus-se_covar_function, message = FALSE------------------------------
globulus <- transform(globulus,
                      fam = factor(mum, exclude = 0))

h2fml <- '4*G_3_3_1_1/(G_3_3_1_1+R_1_1)'

res.fml <- remlf90(fixed  = phe_X ~ gg,
                   random = ~ bl + fam,
                   progsf90.options = paste('se_covar_function h2', h2fml),
                   data = globulus)
summary(res.fml)


## ----extract-invAI------------------------------------------------------------
(invAI <- res.fml$reml$invAI)


## ----sqrt-invAI---------------------------------------------------------------
sqrt(diag(invAI))


## ----deltamethod-msm----------------------------------------------------------
if (require(msm, quietly = TRUE)) {
  
  h2hat <- with(as.list(res.fml$var[, "Estimated variances"]),
                4*fam/(fam+Residual))
  h2se <- deltamethod(~ 4*x2/(x2+x3),
                      res.fml$var[, "Estimated variances"],
                      invAI)
  cat(paste0('Heritability (delta method): ', 
             round(h2hat, 2), ' (', 
             round(h2se, 2), ')'))
}


## ----simple-model-fit, message = FALSE----------------------------------------
globulus <- transform(globulus,
                      fam = factor(mum, exclude = 0))

res <- remlf90(fixed  = phe_X ~ 1,
               random = ~ bl + fam,
               data = globulus)


## ----resampling-function------------------------------------------------------

resample_globulus <- function(N = 1, fit = res) {
  
  dat <- breedR.sample.phenotype(
    fixed = 1,
    random = list(bl = list(nlevels = 15,
                            sigma2 = fit$var['bl', 1]),
                  fam = list(nlevels = 63,
                             sigma2 = fit$var['fam', 1])),
    residual.variance = fit$var['Residual', 1],
    N = nrow(model.frame(fit))
  )
  
  # rename variables to keep the original names
  names(dat) <- gsub("rnd\\.", "", names(dat))
  
  return(dat)
}


## ----simulate-variances, message = FALSE--------------------------------------

sim_target <- function(dat = resample_globulus()) {

  ## Fit the original model
  ## avoiding messages about initial variances spec
  res <- suppressMessages(
    remlf90(fixed  = phenotype ~ 1,
            random = ~ bl + fam,
            data = dat)
  )
  
  ## Extract point estimates of all variances
  ## and point estimate of heritability
  ans <- res$var[, 'Estimated variances']
  ans <- c(ans, h2 = unname(4*ans['fam']/sum(ans)))

  return(ans)
}



## ----simulator-example--------------------------------------------------------
sim_target()
sim_target()
sim_target()


## ----sampling-distribution-variances, fig.cap = 'Approximate sampling distribution of variance components', message = FALSE----
set.seed(123)
empirical_dist <- as.data.frame(t(replicate(500, sim_target())))

if (require(tidyr, quietly = TRUE)) {

  plotdat <- gather(empirical_dist[, 1:3], 'variable', 'value')
  qplot(value, data = plotdat, facets = ~ variable)
}



## ----sampling-distribution-heritability, fig.cap = 'Approximate sampling distribution of heritability', message = FALSE----

qplot(h2, data = empirical_dist, xlim = c(0, 1))
  


## ----standard-errors, results='hold'------------------------------------------
cat('Standard Errors:\n')
round(sapply(empirical_dist, sd), 2)


## ----confidence-intervals, results='hold'-------------------------------------
cat('95% Confidence Intervals:\n')
round(sapply(empirical_dist, quantile, probs = c(.025, .975)), 2)


## ----ci-fit, message = FALSE--------------------------------------------------
h2fml3 <- '4*G_3_3_1_1/(G_2_2_1_1+G_3_3_1_1+R_1_1)'

res.ci <- remlf90(fixed  = phe_X ~ 1,
                  random = ~ bl + fam,
                  progsf90.options = c(paste('se_covar_function h2', h2fml3),
                                       'out_se_covar_function'),
                  data = globulus)
(h2.ci <- res.ci$funvars[, 'h2'])


## ----ci-wald------------------------------------------------------------------
z <- qnorm(0.975)
(ci.wald <- h2.ci[['mean']] + c(-1, 1) * z * h2.ci[['sample sd']])


## ----ci-delta-----------------------------------------------------------------
v <- res.ci$var[, 'Estimated variances']
g <- attr(eval(deriv(~ 4*fam/(bl + fam + Residual), names(v)), as.list(v)),
          'gradient')
(se.delta <- sqrt(drop(g %*% res.ci$reml$invAI %*% t(g))))
(ci.delta <- h2.ci[['mean']] + c(-1, 1) * z * se.delta)


## ----ci-sample----------------------------------------------------------------
smp <- read.table(file.path(res.ci$reml$dir, 'samples_covfuncs'),
                  col.names = c('h2', 'bl', 'fam', 'Residual'))
dim(smp)
head(smp, 3)


## ----ci-sample-check----------------------------------------------------------
rbind(file    = c(mean(smp$h2), sd(smp$h2)),
      summary = h2.ci[c('sample mean', 'sample sd')])

recomputed <- with(smp, 4*fam/(bl + fam + Residual))
stopifnot(all.equal(mean(smp$h2), h2.ci[['sample mean']], tolerance = 1e-4),
          all.equal(sd(smp$h2),   h2.ci[['sample sd']],   tolerance = 1e-4),
          max(abs(smp$h2 - recomputed)) < 1e-4)


## ----ci-sample-normal---------------------------------------------------------
rbind(estimates = v, sample = colMeans(smp[, -1]))
round(cov(smp[, -1]), 3)
round(res.ci$reml$invAI, 3)


## ----ci-quantile--------------------------------------------------------------
(ci.mc <- quantile(smp$h2, c(0.025, 0.975)))


## ----ci-comparison------------------------------------------------------------
ci.boot <- quantile(empirical_dist$h2, c(0.025, 0.975))

ci <- rbind('Estimate +/- 1.96 S.E. (Monte Carlo)'  = ci.wald,
            'Estimate +/- 1.96 S.E. (delta method)' = ci.delta,
            'Quantiles of the Monte Carlo sample'   = ci.mc,
            'Quantiles of the bootstrap replicates' = ci.boot)
colnames(ci) <- c('lower', 'upper')
round(cbind(ci, width = ci[, 'upper'] - ci[, 'lower']), 3)


## ----ci-skewness--------------------------------------------------------------
skewness <- function(x) mean((x - mean(x))^3) / sd(x)^3
vars <- c('bl', 'fam', 'Residual', 'h2')
round(rbind('Monte Carlo sample'   = sapply(smp[, vars], skewness),
            'Bootstrap replicates' = sapply(empirical_dist[, vars], skewness)),
      2)


## ----ci-boundary, message = FALSE---------------------------------------------
fit_group <- function(group) {
  remlf90(fixed  = phe_X ~ 1,
          genetic = list(model = 'add_animal',
                         pedigree = globulus[, 1:3],
                         id = 'self'),
          progsf90.options = 'out_se_covar_function',
          data = subset(globulus, gg == group))
}

h2_intervals <- function(fit) {

  smp <- read.table(file.path(fit$reml$dir, 'samples_covfuncs'),
                    col.names = c('h2', 'genetic', 'Residual'))
  h2 <- fit$funvars[, 'Heritability']
  recomputed <- with(smp, genetic/(genetic + Residual))
  stopifnot(all.equal(mean(smp$h2), h2[['sample mean']], tolerance = 1e-4),
            all.equal(sd(smp$h2),   h2[['sample sd']],   tolerance = 1e-4),
            max(abs(smp$h2 - recomputed)) < 1e-4)

  c('Estimate'                = h2[['mean']],
    'Sample Mean'             = h2[['sample mean']],
    'S.E.'                    = h2[['sample sd']],
    'Estimate - 1.96 S.E.'    = h2[['mean']] - z * h2[['sample sd']],
    'Estimate + 1.96 S.E.'    = h2[['mean']] + z * h2[['sample sd']],
    'Sample quantile 2.5%'    = quantile(smp$h2, 0.025, names = FALSE),
    'Sample quantile 97.5%'   = quantile(smp$h2, 0.975, names = FALSE),
    'Draws with genetic < 0'  = mean(smp$genetic < 0),
    'Draws with Residual < 0' = mean(smp$Residual < 0),
    'Skewness of the sample'  = skewness(smp$h2))
}

fit14 <- fit_group(14)
fit8  <- fit_group(8)
(near <- round(cbind('group 14' = h2_intervals(fit14),
                     'group 8'  = h2_intervals(fit8)), 3))


## ----ci-boundary-12, message = FALSE------------------------------------------
fit12 <- fit_group(12)
fit12$var
fit12$reml$rounds
(near12 <- round(cbind('group 12' = h2_intervals(fit12)), 5))


## ----ci-boundary-12-draws, include = FALSE------------------------------------
smp12 <- read.table(file.path(fit12$reml$dir, 'samples_covfuncs'),
                    col.names = c('h2', 'genetic', 'Residual'))
low12 <- smp12$Residual < 5

