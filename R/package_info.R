utils::globalVariables(c('filter','resp','deparse0','SW',
                         'is_equal','all_vars','is.brmsfit',
                         'ulapply','combine_family_info',
                         'group_to_factor','family_names',
                         'get_dpar','softmax','component',
                         '.draw','rownum','pred',
                         'y','median_prop','y_agg',"y_plot",
                         'yplot','ymin','ymax','prop_ci_nice',
                         'restructure','prepare_predictions',
                         'collapse_comma',"is.bprepl","posterior_epred_trunc",
                         "is.bprepnl",
                         '.dpar_family','dpar_class',
                         'dpar_id','get_nlpar','is.mixfamily',
                         'conv_cats_dpars','seq_dim','p'))

#' ordbetareg: A Model for Continuous Data with Lower and Upper Bounds
#'
#' The `ordbetareg` package is essentially a wrapper around `brms` that
#' enables the ordered beta regression model to be fit. This model has
#' advantages over other alternatives for continous data with upper
#' and lower bounds, such as survey sliders, indexes,
#' dose-response relationships,
#' and visual analog scales (among others). The package allows for all of the
#' many `brms` regression modeling functions to be used with the ordered
#' beta regression distribution.
#'
#' To learn more about how the package works, see the vignette by using
#' the command `browseVignettes(package='ordbetareg')`.
#'
#' For more info about the distribution, see
#' this paper: https://osf.io/preprints/socarxiv/2sx6y/
#'
#' To cite the package, please cite the following paper:
#'
#' Kubinec, Robert. "Ordered Beta Regression: A Parsimonious, Well-Fitting Model for Continuous Data with Lower and Upper Bounds." **Political Analysis**. 2022.
#' @keywords internal
"_PACKAGE"


#' Pew American Trends Panel Wave 28
#'
#' A dataset with the non-missing responses for the 28th wave of the
#' Pew American Trends Panel survey.
#'
#' @format A data frame with 140 variables and 2,538 observations.
#' @source https://www.pewresearch.org/social-trends/dataset/american-trends-panel-wave-28/]
"pew"

#' Fitted Ordered Beta Regression Model
#'
#' A fitted ordered beta regression model to the mean of the thermometer
#' column from the pew data.
#' @format an `ordbetareg` object
"ord_fit_mean"

#' Fitted Ordered Beta Regression Model (Phi Regression)
#'
#' A fitted ordered beta regression model to the dispersion parameter
#' of the thermometer
#' column from the pew data.
#' @format an `ordbetareg` object
"ord_fit_phi"

#' Fitted Ordered Beta Regression Model (Multivariate regression)
#'
#' A fitted ordered beta regression model with two responses,
#' one an ordered beta regression and the other a Gaussian/Normal
#' outcome. Useful for examining mediation analysis.
#' @format an `ordbetareg` object
"fit_multivariate"

#' Simulated Ordered Beta Regression Values
#'
#' The simulated draws used in the vignette for calculating statistical
#' power.
#' @format A dataframe
"sim_data"

#' Cover of Sessile Organisms on Kelp Forest Reefs
#'
#' The percent cover of eight groups of algae, seagrasses and sessile
#' invertebrates on
#' permanent transects at 11 rocky reefs in the Santa Barbara Channel,
#' California, surveyed each summer from 2000 to 2025 by the Santa Barbara
#' Coastal Long Term Ecological Research program (SBC LTER). The vignette
#' "Compositions with Zeros" models the shares of the groups with
#' `ordbetareg(family = "ordered_dirichlet")` and `family = "zadr"`.
#'
#' Each transect is 40 m long and 2 m wide. Divers record the species found
#' at 80 points along it, in four segments of 20 points, and a species'
#' percent cover in a segment is the share of the points where it was found.
#' Because several species can be found at one point (an alga growing over a
#' sponge, say), a group's cover can exceed 100% and the groups' covers
#' need not add up to 100%. To get shares, divide each row by its total, as
#' the vignette does.
#'
#' Sampling began in 2000 at Bulito, Carpinteria and Naples, in 2001 at the
#' other mainland reefs and in 2004 at the two reefs on Santa Cruz Island.
#' Some reefs have more transects than others, and some transects were added
#' later.
#'
#' @format A data frame with 1,056 rows, one per transect per year, and 11
#'   columns:
#' \describe{
#'   \item{year}{Year of the survey.}
#'   \item{site}{The reef: `ABUR` (Arroyo Burro), `AHND` (Arroyo Hondo),
#'     `AQUE` (Arroyo Quemado), `BULL` (Bulito), `CARP` (Carpinteria),
#'     `GOLB` (Goleta Bay), `IVEE` (Isla Vista), `MOHK` (Mohawk), `NAPL`
#'     (Naples), `SCDI` (Santa Cruz Island, Diablo) and `SCTW` (Santa Cruz
#'     Island, Twin Harbor West).}
#'   \item{transect}{Transect number within the reef.}
#'   \item{red_algae}{Percent cover of red algae (phylum Rhodophyta).}
#'   \item{brown_algae}{Brown algae, including giant kelp (Ochrophyta).}
#'   \item{green_algae}{Green algae (Chlorophyta) and the seagrasses
#'     surfgrass and eelgrass (Tracheophyta).}
#'   \item{sponges}{Sponges (Porifera).}
#'   \item{cnidarians}{Anemones, corals, hydroids and other cnidarians
#'     (Cnidaria).}
#'   \item{bryozoans}{Bryozoans (Bryozoa).}
#'   \item{tunicates}{Tunicates (Chordata).}
#'   \item{other_inverts}{All other sessile invertebrates: tube worms,
#'     mollusks, barnacles, echinoderms and others (Annelida, Mollusca,
#'     Arthropoda, Echinodermata, Entoprocta and Phoronida).}
#' }
#' @source Reed, D. C. and Miller, R. J. (2025). SBC LTER: Reef: Kelp Forest
#'   Community Dynamics: Cover of sessile organisms, Uniform Point Contact,
#'   version 36. Environmental Data Initiative.
#'   \doi{10.6073/pasta/884d9f994704953a1bab4c900d678377}. Licensed under
#'   CC BY 4.0 (\url{https://creativecommons.org/licenses/by/4.0/}).
#'
#'   Changes from the original: dead giant kelp holdfasts and the one mobile
#'   species (a brittle star) were left out; the other species were combined
#'   into the eight groups above by summing their cover in each segment; the
#'   cover of one brown alga, *Stephanocystis osmundacea*, which was not
#'   recorded before 2008, was counted as zero in those years; and the
#'   segments of each transect were averaged.
#'   The code is in `dev/make_composition_data.R` in the package's source
#'   repository.
"kelp_forest_cover"

#' Simulated Compositions Whose Zeros Change With a Covariate
#'
#' Compositions over six prey types in which both the mean shares and the
#' chance that each prey is absent change with a covariate `x`. Used in the
#' vignette "Compositions with Zeros" to compare
#' `ordbetareg(family = "ordered_dirichlet")` with `family = "zadr"`.
#'
#' The data come from the ordered Dirichlet model. With
#' \eqn{x \sim \textrm{Uniform}(0, 1)} and
#' \eqn{\theta_k = \beta_{0k} + \beta_{1k} x}, where
#' \eqn{\beta_0 = (-1, -0.5, 0.2, 0.2, -0.5, 0)} and
#' \eqn{\beta_1 = (-4, -3, 0.5, 3, 4, 0)} for prey 1 to 6, each prey has a
#' utility \eqn{z_k = \theta_k + \epsilon_k} with independent standard Gumbel
#' errors. Prey \eqn{k} is present when its utility is within its threshold
#' \eqn{c_k} of the largest utility among the other prey, with
#' \eqn{c = (2, 2, 2, 2, 2, 3)}. All the thresholds are positive, so at least
#' one prey is always present. The shares of the prey present follow a
#' Dirichlet distribution with precision 8 and means proportional to
#' \eqn{\exp(\theta_k)}; a single prey present has a share of 1. As `x`
#' rises, prey 1 and 2 become rarer and prey 4 and 5 more common, and prey 3
#' and 6, which fall further behind prey 4 and 5, are absent more often.
#'
#' @format A data frame with 300 rows and 7 columns:
#' \describe{
#'   \item{x}{The covariate, between 0 and 1.}
#'   \item{prey_1, prey_2, prey_3, prey_4, prey_5, prey_6}{The share of each
#'     prey type. Each row sums to 1.}
#' }
#' @source Simulated, with seed 42. The code is in
#'   `dev/make_composition_data.R` in the package's source repository.
"sim_zero_shift"
