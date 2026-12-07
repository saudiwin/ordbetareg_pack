#' -------------------------
#' Load and create simplified
#' version of the SBC LTER 
#' sessile organism cover 
#' dataset for use in ordered
#' Dirichlet regression
#' 
#' From: https://sbclter.msi.ucsb.edu/data/catalog/package/?package=knb-lter-sbc.15
#' Downloaded on 2026-02-16
#' --------------------------


library(readr)
library(dplyr)
library(ggplot2)

dat <- read_csv("data/raw/Annual_Cover_All_Years_20250903.csv",
                na = "-99999")

class_dat <- dat |>
  group_by(YEAR, MONTH, DATE, SITE, TRANSECT, QUAD, SIDE, TAXON_CLASS) |>
  summarize(PERCENT_COVER = sum(PERCENT_COVER, na.rm = TRUE)) |>
  group_by(YEAR, MONTH, SITE, TRANSECT, TAXON_CLASS) |>
  summarize(PERCENT_COVER = mean(PERCENT_COVER, na.rm = TRUE)) |>
  mutate(PERCENT_COVER = ifelse(PERCENT_COVER>100, 100, PERCENT_COVER)) |>
  filter(!is.na(TAXON_CLASS))
  

ggplot(class_dat,
       aes(x = YEAR, y = PERCENT_COVER, group = paste(SITE, TRANSECT))) +
  geom_line(alpha = 0.5) +
  facet_wrap(vars(TAXON_CLASS))

write_csv(class_dat, "data/derived/lter_cover_taxon_class.csv")

###

phyla_dat <- dat |>
  group_by(YEAR, MONTH, DATE, SITE, TRANSECT, QUAD, SIDE, TAXON_PHYLUM) |>
  summarize(PERCENT_COVER = sum(PERCENT_COVER, na.rm = TRUE)) |>
  group_by(YEAR, MONTH, SITE, TRANSECT, TAXON_PHYLUM) |>
  summarize(PERCENT_COVER = mean(PERCENT_COVER, na.rm = TRUE)) |>
  mutate(PERCENT_COVER = ifelse(PERCENT_COVER>100, 100, PERCENT_COVER)) |>
  filter(!is.na(TAXON_PHYLUM))


ggplot(phyla_dat,
       aes(x = YEAR, y = PERCENT_COVER, group = paste(SITE, TRANSECT))) +
  geom_line(alpha = 0.5) +
  facet_wrap(vars(TAXON_PHYLUM))

write_csv(phyla_dat, "data/derived/lter_cover_taxon_phyla.csv")

####


kingdom_dat <- dat |>
  group_by(YEAR, MONTH, DATE, SITE, TRANSECT, QUAD, SIDE, TAXON_KINGDOM) |>
  summarize(PERCENT_COVER = sum(PERCENT_COVER, na.rm = TRUE)) |>
  group_by(YEAR, MONTH, SITE, TRANSECT, TAXON_KINGDOM) |>
  summarize(PERCENT_COVER = mean(PERCENT_COVER, na.rm = TRUE)) |>
  mutate(PERCENT_COVER = ifelse(PERCENT_COVER>100, 100, PERCENT_COVER)) |>
  filter(!is.na(TAXON_KINGDOM))


ggplot(kingdom_dat,
       aes(x = YEAR, y = PERCENT_COVER, group = paste(SITE, TRANSECT))) +
  geom_line(alpha = 0.5) +
  facet_wrap(vars(TAXON_KINGDOM))

write_csv(kingdom_dat, "data/derived/lter_cover_taxon_kingdom.csv")
