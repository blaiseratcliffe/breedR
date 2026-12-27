## Nothing to export

## Package-level constants
## Maximum number of competitors (8 cardinal/intercardinal directions on a grid)
MAX_COMPETITORS <- 8L
## Default REML iteration cap of BLUPF90+ (OPTION maxrounds): a fit that
## cannot converge stops at round 10000, and 2.73/2.76 echo "default=10000".
## The 5000 of the manual and --help belongs to the legacy REMLF90/AIREMLF90.
MAX_REML_ITERATIONS <- 10000L
## Default REML convergence criterion of BLUPF90+ (OPTION conv_crit), as its
## output echoes it: "convergence criterion (default=1e-12)".
REML_CONV_CRIT <- 1e-12
## Variances of the response, by trait, for which BLUPF90+ is run with its own
## limits, and those for which it is run with limits that follow the scale of the
## response (#344, see reml_scale_options()). Outside the latter remlf90() warns.
REML_PLAIN_VARIANCE <- c(1e-2, 1e5)
REML_SCALED_VARIANCE <- c(1e-7, 1e7)
## The factor between the variances of the traits up to which that is done under
## AI-REML. Where a variance is 0 in the smaller trait, BLUPF90+'s own limits gave
## the right fit of traits further apart and scaled ones did not, from a factor of
## about 300 on; within 100 no such loss was found.
REML_SCALED_RATIO <- 100
## How many times the smallest residual variance the largest variance component of
## several traits can be under AI-REML before remlf90() warns (#344, see
## warn_component_scale()). No value parts the right fits from the wrong ones: in
## trials a few were wrong below it, and some right up to 2e9.
REML_COMPONENT_RATIO <- 2e7
## Number of boundary knots added at each end of B-spline basis
SPLINE_BOUNDARY_KNOTS <- 3L
## Quantile range used to detect regular grid spacing in fill_holes()
REGULAR_GRID_QUANTILE_RANGE <- c(.1, .6)
## Largest grid fill_holes() builds along one coordinate, in lines: the larger
## of MAX_GRID_LINES and MAX_GRID_LINES_PER_POSITION times the number of
## different positions. A larger one means positions that differ by rounding
## error (#209).
MAX_GRID_LINES <- 1e4
MAX_GRID_LINES_PER_POSITION <- 100

## Define the environment for breedR used to store options and the
## model-list. Reuse the environment if it is there already.

## Thanks to the INLA team, from where I took the whole option management system.

if (exists(".breedREnv") && is.environment(.breedREnv)) {
    ## then reuse it
} else {
    .breedREnv = new.env()
}

`breedR.get.breedREnv` = function(...)
{
    if (exists(".breedREnv") && is.environment(.breedREnv))
        return (.breedREnv)
    stop("Environment '.breedREnv' does not exists and is required for breedR to work. Restart 'R'.")
}

