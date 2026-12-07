# Builds the two composition datasets in data/: `kelp_forest_cover` and
# `sim_zero_shift`.
#
# Run from the package root: Rscript dev/make_composition_data.R

# kelp_forest_cover ---------------------------------------------------------
# SBC LTER: Reef: Kelp Forest Community Dynamics: Cover of sessile organisms,
# Uniform Point Contact, version 36 (Reed and Miller 2025, CC BY 4.0,
# doi:10.6073/pasta/884d9f994704953a1bab4c900d678377), downloaded on
# 2026-02-16 into data/lter_cover_simplify/. Each transect is surveyed as four
# segments of 20 points; a species' percent cover in a segment is the share of
# points where it was found, and several species can be found at one point.
# Here the species are combined into eight groups (summing their cover within
# each segment) and the segments are averaged, giving the percent cover of
# each group on each transect in each year. Two codes are left out: dead
# giant kelp holdfasts (DMH), which are not living cover, and the one mobile
# species, a brittle star (OPES, mean cover 0.001%). The cover of two brown
# algae (DMH and CYOS) was not recorded before 2008; the other species'
# missing records count as zero. Unlike the derived files in
# data/lter_cover_simplify/, cover is not capped at 100, since the vignette
# divides each row by its total.

raw <- utils::read.csv(
  "data/lter_cover_simplify/data/raw/Annual_Cover_All_Years_20250903.csv",
  na.strings = "-99999")
stopifnot(nrow(raw) == 557700)
raw <- raw[!raw$SP_CODE %in% c("DMH", "OPES"), ]

phylum <- raw$TAXON_PHYLUM
raw$group <- ifelse(phylum == "Rhodophyta", "red_algae",
             ifelse(phylum == "Ochrophyta", "brown_algae",
             ifelse(phylum %in% c("Chlorophyta", "Tracheophyta"), "green_algae",
             ifelse(phylum == "Porifera", "sponges",
             ifelse(phylum == "Cnidaria", "cnidarians",
             ifelse(phylum == "Bryozoa", "bryozoans",
             ifelse(phylum == "Chordata", "tunicates", "other_inverts")))))))
stopifnot(!anyNA(raw$group))
groups <- c("red_algae", "brown_algae", "green_algae", "sponges",
            "cnidarians", "bryozoans", "tunicates", "other_inverts")

# cover of each group in each segment (missing species records count as 0)
segment <- stats::aggregate(
  PERCENT_COVER ~ YEAR + SITE + TRANSECT + QUAD + SIDE + group,
  data = transform(raw, PERCENT_COVER = ifelse(is.na(PERCENT_COVER), 0, PERCENT_COVER),
                   SIDE = ifelse(is.na(SIDE), "none", SIDE)),
  FUN = sum)
# averaged over the segments of each transect
transect <- stats::aggregate(PERCENT_COVER ~ YEAR + SITE + TRANSECT + group,
                             data = segment, FUN = mean)
wide <- stats::reshape(transect, idvar = c("YEAR", "SITE", "TRANSECT"),
                       timevar = "group", direction = "wide")
names(wide) <- sub("PERCENT_COVER.", "", names(wide), fixed = TRUE)
wide[groups][is.na(wide[groups])] <- 0

kelp_forest_cover <- data.frame(
  year = as.integer(wide$YEAR),
  site = factor(wide$SITE),
  transect = as.integer(wide$TRANSECT),
  wide[groups])
kelp_forest_cover <- kelp_forest_cover[with(kelp_forest_cover,
                                            order(site, transect, year)), ]
rownames(kelp_forest_cover) <- NULL
stopifnot(nrow(kelp_forest_cover) == 1056)

save(kelp_forest_cover, file = "data/kelp_forest_cover.rda", compress = "xz")

# sim_zero_shift ------------------------------------------------------------
# Compositions from the ordered Dirichlet (family = "ordered_dirichlet"). Each
# prey has a utility, its linear predictor theta_k = b0_k + b1_k x plus a
# standard Gumbel error, and is present when its utility is within its
# threshold of the largest utility among the other prey. Every threshold is
# positive, so the prey with the largest utility is always present. The
# shares of the prey present are Dirichlet, with means proportional to
# exp(theta_k) and precision 8. As x rises, prey 4 and 5 pull ahead, so the
# other prey are absent more often, prey 3 and 6 included.

N_sim <- 300L
K_sim <- 6L
beta_sim <- rbind(
  intercept = c(-1, -0.5, 0.2, 0.2, -0.5, 0),   # prey 6 is the reference
  x_effect  = c(-4, -3,   0.5, 3,    4,   0)
)
cut_sim <- c(2, 2, 2, 2, 2, 3)   # thresholds
phi_sim <- 8                     # precision

set.seed(42)
x_sim <- runif(N_sim)
theta_sim <- cbind(1, x_sim) %*% beta_sim
Y <- matrix(0, N_sim, K_sim)
for (i in seq_len(N_sim)) {
  z <- theta_sim[i, ] - log(-log(runif(K_sim)))   # utilities
  best_other <- vapply(seq_len(K_sim), function(k) max(z[-k]), numeric(1))
  A <- which(z - best_other >= -cut_sim)          # the prey present
  if (length(A) == 1L) { Y[i, A] <- 1; next }
  alpha <- phi_sim * exp(theta_sim[i, A]) / sum(exp(theta_sim[i, A]))
  g <- rgamma(length(A), alpha)
  Y[i, A] <- g / sum(g)
}
# a share so small that it underflows to zero would turn a present prey into
# an absent one
stopifnot(all(rowSums(Y > 0) >= 1), abs(rowSums(Y) - 1) < 1e-12)

colnames(Y) <- paste0("prey_", seq_len(K_sim))
sim_zero_shift <- data.frame(x = x_sim, Y)

cat("sim_zero_shift:", nrow(sim_zero_shift), "rows;",
    sum(sim_zero_shift$x <= 0.5), "with x <= 0.5\n")

save(sim_zero_shift, file = "data/sim_zero_shift.rda", compress = "xz")
