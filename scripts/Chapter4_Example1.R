## -----------------------------------------------------------------------------
## 1) Objectives:
##    - Explore the lung, bronchus and trachea cancer mortality data (ICD-10
##      codes C33-C34) in the 48 provinces of continental Spain and the
##      Balearic Islands (1989-2024), for males and females separately.
##    - Compute and map the crude mortality rates by province.
##    - Compute the expected number of deaths by indirect standardization.
##    - Compute and map the standardized mortality ratios (SMRs).
## -----------------------------------------------------------------------------

## -----------------------------------------------------------------------------
## 2) Packages
## -----------------------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(sf)
library(tmap)


## -----------------------------------------------------------------------------
## 3) Description of the data
## -----------------------------------------------------------------------------
load(url("https://raw.githubusercontent.com/aritz-adin/MUSIGT_2026-27/main/data/SpainPROV_LungCancer.Rdata"))

head(SpainPROV)    # cartography of the 48 provinces
str(LungCancer)    # deaths and population by sex, year, province and age group


## -----------------------------------------------------------------------------
## 4) Crude mortality rates
## -----------------------------------------------------------------------------
CR <- LungCancer |>
  group_by(Sex, Prov) |>
  summarise(O = sum(Deaths),
            Pop = sum(Pop),
            .groups = "drop") |>
  mutate(CR = 1e5*O/Pop)    # deaths per 100,000 inhabitants

CR |>
  group_by(Sex) |>
  summarise(min = min(CR),
            median = median(CR),
            max = max(CR))


## Maps of crude rates (different scale for males and females) -----------------
Map.CR <- SpainPROV |>
  inner_join(CR, by = "Prov")

paleta <- brewer.pal(5,"RdYlGn")[5:1]

tm_shape(Map.CR) +
  tm_polygons(fill = "CR",
              fill.free = TRUE, # different scales
              fill.scale = tm_scale_intervals(style = "quantile",
                                              values = paleta),
              fill.legend = tm_legend(title = "Crude rate", reverse = TRUE,
                                      position = tm_pos_in("right", "bottom"))) +
  tm_facets_wrap(by = "Sex", nrow = 1)


## -----------------------------------------------------------------------------
## 5) Expected cases: indirect standardization
## -----------------------------------------------------------------------------

## Reference rates by sex and age group (all provinces and years) --------------
ref.rates <- LungCancer |>
  group_by(Sex, Age.group) |>
  summarise(R = sum(Deaths)/sum(Pop),
            .groups = "drop")

ref.rates

ggplot(ref.rates, aes(x = Age.group, y = 1e5*R, colour = Sex, group = Sex)) +
  geom_line() +
  geom_point() +
  labs(x = "Age group", y = "Deaths per 100,000 inhabitants") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## Observed and expected cases by province and sex -----------------------------
Data <- LungCancer |>
  group_by(Sex, Prov, Age.group) |>
  summarise(Deaths = sum(Deaths),
            Pop = sum(Pop),
            .groups = "drop") |>
  left_join(ref.rates, by = c("Sex", "Age.group")) |>
  group_by(Sex, Prov) |>
  summarise(O = sum(Deaths),
            E = sum(R*Pop),
            .groups = "drop")

head(Data)


## Check: with internal standardization, sum(O) = sum(E) for each sex ----------
Data |>
  group_by(Sex) |>
  summarise(O.total = sum(O),
            E.total = sum(E))


## -----------------------------------------------------------------------------
## 6) Standardized mortality ratios (SMRs)
## -----------------------------------------------------------------------------
Data <- Data |>
  mutate(SMR = O/E)

Data |>
  group_by(Sex) |>
  summarise(min = min(SMR),
            median = median(SMR),
            max = max(SMR))


## Maps of SMRs (common scale, symmetric cut points on the log scale) ----------
Map.SMR <- SpainPROV |>
  inner_join(Data, by = "Prov")

breaks <- c(-Inf, 0.77, 0.83, 0.91, 1, 1.1, 1.2, 1.3, Inf)
lab <- c("< 0.77", "[0.77, 0.83)", "[0.83, 0.91)", "[0.91, 1.00)",
         "[1.00, 1.10)", "[1.10, 1.20)", "[1.20, 1.30)", "\u2265 1.30")
paleta <- brewer.pal(8, "RdYlGn")[8:1]

tm_shape(Map.SMR) +
  tm_polygons(fill = "SMR",
              fill.scale = tm_scale_intervals(breaks = breaks,
                                              values = paleta,
                                              labels = lab),
              fill.legend = tm_legend(title = "SMR", reverse = TRUE)) +
  tm_facets_wrap(by = "Sex", nrow = 1)
