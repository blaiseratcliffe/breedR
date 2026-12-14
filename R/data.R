#' Longitudinal Larix dataset
#' 
#' Repeated measurements of microdensity data along 16 years, with climatic
#' covariates.
#' 
#' Each one of the 8 replicate is composed of 5 incomplete blocks, which gives a
#' nested variable with 40 levels.
#' 
#' @format A dataframe with 11897 observations of the following variables
#' \itemize{
#'   \item{\code{self}}{   id of the tree}
#'   \item{\code{dad}}{    id of sire}
#'   \item{\code{mum}}{    id of dam}
#'   \item{\code{x, y}}{   coordinates (in rows/cols)}
#'   \item{\code{rep}}{    factor replicate with 8 levels}
#'   \item{\code{bl}}{     factor block with 40 levels nested within rep}
#'   \item{\code{yr}}{     factor (growth) year with 16 ordered levels}
#'   \item{\code{map}}{    mean annual precipitation}
#'   \item{\code{mat}}{    mean annual temperature}
#'   \item{\code{mi}}{     martone index}
#'   \item{\code{LAS}}{    phenotype LAS}
#'   \item{\code{DOS}}{    phenotype DOS}
#' }
#' 
#' @name larix
#' @docType data
#' @examples 
#' library(tidyr)
#' library(dplyr)
#' library(ggplot2)
#' data(larix)
#' 
#' ## N observations by year and replicate
#' with(larix, table(yr, rep))
#' 
#' ## Mean response evolution by replicate
#' larix %>%
#'   group_by(yr, rep) %>% 
#'   summarise(MLAS = mean(LAS)) %>% 
#'   ggplot(aes(yr, MLAS, group = rep)) +
#'   geom_line()
#'  
#' ## Visualise trial by year
#' ggplot(larix, aes(x, y)) +
#'   geom_tile(aes(fill = LAS)) + 
#'   facet_wrap(~ yr)
#' 
#' ## Correlations with environmental variables
#' if (require(GGally)) {
#'   ggpairs(larix[, c('map', 'mat', 'mi', 'LAS', 'DOS')])
#' }
NULL


#' Multi-site Douglas-fir dataset
#' 
#' Provenance test with measurements of height and circumference
#' 
#' The dataset includes measurements of height, circumference, angle and
#' branching, for a progeny from 11 different origins which were planted in 1998
#' in 3 different sites.
#' 
#' Only 4 out of 11 origins are available in all the three sites.
#' 
#' Circumference was measured in all the three sites in 2013, but 
#' measurements of height were taken in 2002, 2003 and 2004 for site 3, and in 
#' 2005 for site 2. Measurements of angle and  branching are only available for
#' site 3.
#' 
#' The spacing between trees is different among sites, and in general between
#' rows and columns. Coordinate units are meters.
#' 
#' @format A dataframe with 1021 individuals and the following 9 variables
#' \itemize{
#'   \item{\code{self}}{   id of the tree}
#'   \item{\code{dad}}{    id of sire or 0 if unknown}
#'   \item{\code{mum}}{    id of dam or 0 if unknown}
#'   \item{\code{orig}}{   factor origin of the seeds with 11 levels
#'    partially crossed with site}
#'   \item{\code{site}}{   factor site with 3 levels}
#'   \item{\code{block}}{  factor block with 127 levels nested within site}
#'   \item{\code{x, y}}{   coordinates (in m)}
#'   \item{\code{H02:H05}}{heights as measured in 2002-2005}
#'   \item{\code{C13}}{    circumference as measured in 2013}
#'   \item{\code{AN}}{     factor angle quality with 5 levels}
#'   \item{\code{BR}}{     factor branching quality with 5 levels}
#' }
#' 
#' @name douglas
#' @docType data
#' @examples 
#' data(douglas)
#' 
#' ## Individuals by origin and site
#' with(douglas, table(orig, site))
#' 
#' ## Measurements by variable and site
#' library(tidyr)
#' library(dplyr)
#' douglas %>%
#'  gather(variable, value, H02:BR, na.rm = TRUE) %>% 
#'  with(., table(variable, site))
#'  
#' ## Visualise trials
#' library(ggplot2)
#' ggplot(douglas, aes(x, y)) +
#'   geom_point() + 
#'   facet_wrap(~ site)
#'  
NULL

#' Eucalyptus Globulus dataset
#' 
#' Open-pollinated field test with one generation of 1021 individuals.
#' 
#' The individuals are split into 14 genetic groups and arranged in blocks.
#' The plantation is gridded with a separation of 3 m.
#' 
#' @format A dataframe with 1021 individuals and the following 9 variables
#' \itemize{
#'   \item{\code{self}}{ id of the tree}
#'   \item{\code{dad}}{  id of sire or 0 if unknown}
#'   \item{\code{mum}}{  id of dam or 0 if unknown}
#'   \item{\code{gen}}{  generation (there is only 1)}
#'   \item{\code{gg}}{   genetic group}
#'   \item{\code{bl}}{   block}
#'   \item{\code{phe_X}}{observed phenotype}
#'   \item{\code{x, y}}{ coordinates (in m)}
#' }
#' @name globulus
#' @docType data
#' @examples data(globulus)
NULL

#' A small Metagene synthesized dataset
#' 
#' Simulated progeny of one single generation under phenotypic selection and spatial arrangement.
#' The dataset includes the true Breeding values, the environmental effect and the observed phenotype for 1760 individuals.
#' 
#' The generation of founders (generation 0) consist in 80 independent couples, each of which produces 20 descendants (10 of each sex).
#' 
#' The full dataset contains data for the \eqn{2\times 80 + 1600 = 1760}{2*80 + 1600 = 1760} simulated individuals.
#' However, the Metagene program does not simulate phenotypes for the founders.
#' 
#' The 1600 descendants were arranged at random in a \eqn{40\times 40}{40 x 40} spatial grid
#'
#' @section Simulation parameters:
#' The parameters that were given to Metagene were not kept with the dataset.
#' The figures below were recovered from the object itself and, for the
#' settings of the spatial effect, from the history of the package's
#' repository. They are grouped by where they come from.
#'
#' Read from the Metagene output, which the object keeps in its \code{file}
#' element (\code{m1$file}; the header comes before the pedigree table):
#' \itemize{
#'   \item the first line is \code{metagenev53}, which reads as the name of
#'     the program followed by its version;
#'   \item \code{Tmax}, the number of generations, is 1;
#'   \item \code{Nloci_sel} and \code{Nloci_neu} are both 100. Going by these
#'     labels, they are the numbers of loci under selection and of neutral
#'     loci; the output does not say so.
#' }
#'
#' Estimated from the data (\code{m1$Data}):
#' \itemize{
#'   \item the variance of the breeding values \code{BV_X} is 51.5 among the
#'     160 founders and 51.7 in generation 1;
#'   \item the variance of the phenotypes \code{phe_X} in generation 1 is
#'     108.6, so that the ratio of the two variances in generation 1, the
#'     realised heritability, is 0.476. On the phenotype as Metagene simulated
#'     it, which is \code{indx_X} (see Format), the variance is 105.2 and the
#'     ratio 0.492;
#'   \item \code{Dom_X} is zero for every individual. Going by its name, the
#'     column holds dominance effects, in which case there are none;
#'   \item the variance of the spatial effect \code{sp_X} is 23.3.
#' }
#' The heritability that was given to Metagene is not recorded. The file was
#' read from a directory named \code{metagene1g5h} (\code{m1$file.path}),
#' which can be read as one generation and a heritability of 0.5. That reading
#' is an inference from the name. It agrees with the realised ratio, for which
#' the like-for-like figure is the one on Metagene's own phenotype, 0.492.
#'
#' The spatial effect was not simulated by Metagene. It was added afterwards
#' with \code{\link{sim.spatial}}, which places the individuals other than the
#' founders at random on the grid, simulates a spatial field over it, and
#' rebuilds \code{phe_X} as the sum of \code{BV_X}, the spatial effect
#' \code{sp_X} and the remaining part of the phenotype scaled down, so that the
#' phenotypic variance stays about the same. Therefore \code{phe_X} in this
#' object is not the phenotype that Metagene produced, which is the
#' \code{phe_X} column of the table in \code{m1$file}.
#'
#' The arguments of the \code{sim.spatial} call are not recorded, and the
#' history of the package's repository does not settle them. By the dates in
#' that history, the dataset was added on 3 January 2014, just before the
#' change, made on the same day, that gave \code{sim.spatial} its arguments
#' \code{variance} and \code{range}. In the code as it stood in the repository
#' when the dataset was added, the two settings were still fixed: the variance
#' of the field at the variance of
#' \code{BV_X} in generation 1, which is 51.7 here, and its range at 0.2 of the
#' side of the region. The variance of \code{sp_X}, 23.3, does not agree with
#' that. With the default \code{variance = 0.5} of the version with arguments,
#' the variance of the field is set to half the difference between the
#' variances of the phenotypes and of the breeding values that Metagene
#' simulated in generation 1, which is 26.7 here. The variance of \code{sp_X}
#' is consistent with that default, without establishing that it was used.
#'
#' Not recorded, in the object or elsewhere in the package: the Metagene input
#' file with the parameters as they were given, the random seeds of Metagene
#' and of the spatial simulation, and the arguments of the \code{sim.spatial}
#' call.
#'
#' @format An object of class \code{\link{metagene}} with 1760 individuals: 160
#'   founders (generation 0) and 1600 descendants (generation 1). Its
#'   \code{Data} element is a data frame with one row per individual and the 16
#'   columns below, which can also be read directly from the object, as in
#'   \code{m1$BV_X}.
#' \describe{
#'   \item{\code{self}}{code of the individual, from 1 to 1760. The founders
#'     come first.}
#'   \item{\code{dad}, \code{mum}}{codes of the father and of the mother; 0 for
#'     the founders.}
#'   \item{\code{gen}}{generation, an ordered factor: 0 for the founders and 1
#'     for their descendants.}
#'   \item{\code{sex}}{factor with levels \code{f} and \code{m}.}
#'   \item{\code{BV_X}}{true breeding value.}
#'   \item{\code{Dom_X}}{zero for every individual. Going by its name, a
#'     dominance effect.}
#'   \item{\code{phe_X}}{phenotype. For the founders, for whom Metagene
#'     simulates no phenotype, it repeats \code{BV_X}. For the others it is the
#'     phenotype as rebuilt by \code{\link{sim.spatial}}; see the section
#'     Simulation parameters.}
#'   \item{\code{sp_X}}{spatially structured environmental effect, added by
#'     \code{\link{sim.spatial}}; \code{NA} for the founders.}
#'   \item{\code{indx_X}}{selection index written by Metagene: the value on
#'     which the parents are selected in \code{\link{m4}}. It is equal to the
#'     \code{phe_X} column of the Metagene output kept in \code{m1$file}, so it
#'     holds the phenotype as Metagene simulated it.}
#' }
#' The remaining columns are carried over unchanged from Metagene's output.
#' They are described by what is observed in this dataset, which is not
#' necessarily how Metagene defines them.
#' \describe{
#'   \item{\code{rank}}{running number of the individual within its
#'     generation: 1 to 160 for the founders and 1 to 1600 in generation 1. It
#'     is not a ranking on merit.}
#'   \item{\code{contrib}}{1 for the 80 males and the 80 females with the
#'     highest \code{indx_X} in generation 1, and 0 for the others and for the
#'     founders. In \code{\link{m4}}, the individuals marked in this way are the
#'     parents of the next generation.}
#'   \item{\code{pop}}{1 for every individual.}
#'   \item{\code{succ_gamet}}{0 for every individual.}
#'   \item{\code{fiped}}{0 for every individual, as is the inbreeding
#'     coefficient computed from the pedigree; see \code{\link{m4}}, where the
#'     two agree on values other than 0.}
#'   \item{\code{fimol}}{0 for every individual. Not interpreted here.}
#' }
#' \code{as.data.frame(m1)} gives these columns for the 1600 descendants,
#' preceded by their positions in the grid, \code{irow} and \code{icol}.
#'
#' @seealso \code{\link{metagene}} for the class of the object and the
#'   functions that work on it, \code{\link{sim.spatial}} for the simulation of
#'   the spatial effect, and \code{\link{m4}} for a dataset with four
#'   generations.
#' @name m1
#' @docType data
#' @examples
#'   # Load, summarize and visualize data
#'   data(m1)
#'   summary(m1)
#'   plot(m1)
#'   
#'   # Environmental component of the phenotype
#'   # (spatially structured)
#'   plot(m1, type = 'spatial')
#'   
#'   # The phenotypes are noisy observations around the 
#'   # true Breeding values with a standard deviation of about 7.3.
#'   library(ggplot2)
#'   qplot(BV_X, phe_X-BV_X, colour = dad, data = as.data.frame(m1)) + 
#'     geom_abline(intercept=0, slope=0, col='gray')
NULL

#' Metagene synthesized dataset with four generations
#' 
#' Simulated progeny of four generations under phenotypic selection and spatial arrangement.
#' The dataset includes the true Breeding values, the environmental effect and the observed phenotype for the 6560 individuals.
#' 
#' The generation of founders (generation 0) consist in 80 independent couples, each of which produces 20 descendants (10 of each sex).
#' The second generation descend from 80 random couples of the best individuals among the 1600 members of the first generation.
#' The same procedure is simulated to obtain the third and fourth generations.
#' 
#' The full dataset contains data for the \eqn{2\times 80 + 4\times 1600 = 6560}{2*80 + 4*1600 = 6560} simulated individuals.
#' However, the Metagene program does not simulate phenotypes for the founders.
#' 
#' The 6400 individuals from generations 1 to 4 were arranged at random in a \eqn{80\times 80}{80 x 80} spatial grid
#'
#' @section Simulation parameters:
#' The parameters that were given to Metagene were not kept with the dataset.
#' The figures below were recovered from the object itself and, for the
#' settings of the spatial effect, from the history of the package's
#' repository. They are grouped by where they come from.
#'
#' Read from the Metagene output, which the object keeps in its \code{file}
#' element (\code{m4$file}; the header comes before the pedigree table):
#' \itemize{
#'   \item the first line is \code{metagenev53}, which reads as the name of
#'     the program followed by its version;
#'   \item \code{Tmax}, the number of generations, is 4;
#'   \item \code{Nloci_sel} and \code{Nloci_neu} are both 100. Going by these
#'     labels, they are the numbers of loci under selection and of neutral
#'     loci; the output does not say so.
#' }
#'
#' Estimated from the data (\code{m4$Data}):
#' \itemize{
#'   \item the variance of the breeding values \code{BV_X} is 53.5 among the
#'     160 founders and 46.0 in generation 1;
#'   \item the variance of the phenotypes \code{phe_X} in generation 1 is
#'     150.0, so that the ratio of the two variances in generation 1, the
#'     realised heritability, is 0.306. On the phenotype as Metagene simulated
#'     it, which is \code{indx_X} (see Format), the variance is 146.1 and the
#'     ratio 0.314. In generation 4 the variance of \code{BV_X} is 35.1 and
#'     the ratio on the stored \code{phe_X} is 0.251;
#'   \item \code{Dom_X} is zero for every individual. Going by its name, the
#'     column holds dominance effects, in which case there are none;
#'   \item the variance of the spatial effect \code{sp_X} is 48.6.
#' }
#' The heritability that was given to Metagene is not recorded. The file was
#' read from a directory named \code{metagene4g3h} (\code{m4$file.path}),
#' which can be read as four generations and a heritability of 0.3. That
#' reading is an inference from the name. It agrees with the realised ratio in
#' generation 1, for which the like-for-like figure is the one on Metagene's
#' own phenotype, 0.314.
#'
#' Found in the pedigree (the columns \code{self}, \code{dad} and \code{mum} of
#' the data): the parents of generations 2, 3 and 4 are exactly the 80 males
#' and the 80 females with the highest \code{indx_X} among the 800 of each sex
#' in the generation before, that is 10\% of them. They form 80 couples, each
#' individual being in one couple only, with 20 descendants each, 10 of each
#' sex. Ranking the candidates by \code{phe_X} as it is stored does not give
#' these parents, because \code{phe_X} was changed after the selection had
#' been simulated, as explained next.
#'
#' The spatial effect was not simulated by Metagene. It was added afterwards
#' with \code{\link{sim.spatial}}, which places the individuals other than the
#' founders at random on the grid, simulates a spatial field over it, and
#' rebuilds \code{phe_X} as the sum of \code{BV_X}, the spatial effect
#' \code{sp_X} and the remaining part of the phenotype scaled down, so that the
#' phenotypic variance stays about the same. Therefore \code{phe_X} in this
#' object is not the phenotype that Metagene produced, which is the
#' \code{phe_X} column of the table in \code{m4$file}.
#'
#' This dataset was generated with an earlier version of \code{sim.spatial},
#' which had no arguments \code{variance} and \code{range}, so their present
#' defaults do not describe it. This comes from the history of the package's
#' repository. By its dates, the data file was last written on 1 January 2014
#' and has not changed since, and the arguments were introduced two days
#' later, on 3 January 2014. In the code as it stood on 1 January 2014, when
#' the file was last written, and in every earlier version, the two settings
#' were fixed:
#' the variance of the spatial field was set to the variance of \code{BV_X} in
#' generation 1, which is 46.0, and its range to 0.2 of the side of the region,
#' which is 16 tree spacings. The variance of \code{sp_X}, 48.6, agrees with
#' that setting. The way \code{phe_X} is rebuilt was the same as it is now.
#'
#' Not recorded, in the object or elsewhere in the package: the Metagene input
#' file with the parameters as they were given, and the random seeds of
#' Metagene and of the spatial simulation.
#'
#' @format An object of class \code{\link{metagene}} with 6560 individuals: 160
#'   founders (generation 0) and 1600 individuals in each of the generations 1
#'   to 4. Its \code{Data} element is a data frame with one row per individual
#'   and the 16 columns below, which can also be read directly from the object,
#'   as in \code{m4$BV_X}.
#' \describe{
#'   \item{\code{self}}{code of the individual, from 1 to 6560. The founders
#'     come first, followed by the generations in order.}
#'   \item{\code{dad}, \code{mum}}{codes of the father and of the mother; 0 for
#'     the founders.}
#'   \item{\code{gen}}{generation, an ordered factor: 0 for the founders and 1
#'     to 4 for their descendants.}
#'   \item{\code{sex}}{factor with levels \code{f} and \code{m}.}
#'   \item{\code{BV_X}}{true breeding value.}
#'   \item{\code{Dom_X}}{zero for every individual. Going by its name, a
#'     dominance effect.}
#'   \item{\code{phe_X}}{phenotype. For the founders, for whom Metagene
#'     simulates no phenotype, it repeats \code{BV_X}. For the others it is the
#'     phenotype as rebuilt by \code{\link{sim.spatial}}; see the section
#'     Simulation parameters.}
#'   \item{\code{sp_X}}{spatially structured environmental effect, added by
#'     \code{\link{sim.spatial}}; \code{NA} for the founders.}
#'   \item{\code{indx_X}}{selection index written by Metagene: the value on
#'     which the parents of the next generation are selected. It is equal to
#'     the \code{phe_X} column of the Metagene output kept in \code{m4$file},
#'     so it holds the phenotype as Metagene simulated it.}
#' }
#' The remaining columns are carried over unchanged from Metagene's output.
#' They are described by what is observed in this dataset, which is not
#' necessarily how Metagene defines them.
#' \describe{
#'   \item{\code{rank}}{running number of the individual within its
#'     generation: 1 to 160 for the founders and 1 to 1600 in each of the
#'     generations 1 to 4. It is not a ranking on merit.}
#'   \item{\code{contrib}}{1 for the 80 males and the 80 females with the
#'     highest \code{indx_X} in each of the generations 1 to 4, and 0 for the
#'     others and for the founders. In generations 1 to 3, the individuals
#'     marked in this way are exactly the parents of the next generation.}
#'   \item{\code{pop}}{1 for every individual.}
#'   \item{\code{succ_gamet}}{0 for every individual.}
#'   \item{\code{fiped}}{equal, to within 0.00005, to the inbreeding
#'     coefficient computed from the pedigree with
#'     \code{pedigreemm::inbreeding(get_pedigree(m4))}: 0 for the founders and
#'     in generation 1, and up to 0.375 in the later generations.}
#'   \item{\code{fimol}}{0 for the founders and in generation 1, and highly
#'     correlated with \code{fiped} (0.98) without being equal to it. Not
#'     interpreted here.}
#' }
#' \code{as.data.frame(m4)} gives these columns for the 6400 individuals of
#' generations 1 to 4, preceded by their positions in the grid, \code{irow} and
#' \code{icol}.
#'
#' @seealso \code{\link{metagene}} for the class of the object and the
#'   functions that work on it, \code{\link{sim.spatial}} for the simulation of
#'   the spatial effect, and \code{\link{m1}} for a smaller dataset with one
#'   generation.
#' @name m4
#' @docType data
#' @examples
#'   # Load, summarize and visualize data
#'   data(m4)
#'   summary(m4)
#'   plot(m4)
#'   
#'   # Environmental component of the phenotype
#'   # (spatially structured)
#'   plot(m4, type = 'spatial')
#'   
#'   # The phenotypes are noisy observations around the Breeding values
#'   # with a standard deviation of about 10.
#'   library(ggplot2)
#'   qplot(BV_X, phe_X-BV_X, facets = .~gen, data = as.data.frame(m4)) + 
#'     geom_abline(intercept=0, slope=0, col='gray')
NULL
