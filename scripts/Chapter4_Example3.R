## -----------------------------------------------------------------------------
## 1) Objectives:
##    - Compute the expected cases and SMRs of lung cancer mortality in
##      females by province and year (1989-2024), and describe their
##      temporal evolution.
##    - Fit spatio-temporal models with the bigDM package: the additive model
##      and the models with Type I, II, III and IV interactions.
##    - Compare the models using the DIC and WAIC criteria.
##    - Represent the spatial pattern and the temporal trend common to all
##      provinces, and map the posterior relative risks and exceedance
##      probabilities for several years.
##    - Represent the area-specific temporal evolution of the relative risks.
## -----------------------------------------------------------------------------


## -----------------------------------------------------------------------------
## 2) Packages
## -----------------------------------------------------------------------------
library(bigDM)
library(dplyr)
library(ggplot2)
library(INLA)
library(RColorBrewer)
library(sf)
library(tmap)


## -----------------------------------------------------------------------------
## 3) Description of the data
## -----------------------------------------------------------------------------
load(url("https://raw.githubusercontent.com/aritz-adin/MUSIGT_2026-27/main/data/SpainPROV_LungCancer.Rdata"))

LungCancer.F <- LungCancer |>
  filter(Sex=="Females")

## Reference rates, expected cases and SMRs ------------------------------------
ref.rates <- LungCancer.F |>
  group_by(Age.group) |>
  summarise(R = sum(Deaths)/sum(Pop),
            .groups = "drop")

Data <- LungCancer.F |>
  left_join(ref.rates, by = "Age.group") |>
  group_by(Year, Prov) |>
  summarise(O = sum(Deaths),
            E = sum(R*Pop),
            .groups = "drop") |>
  mutate(SMR = O/E) |>
  arrange(Year, Prov)

head(Data)

## Temporal evolution of the SMRs ----------------------------------------------
highlight <- c("28" = "Madrid", "31" = "Navarra", "44" = "Teruel")
colours <- c(Madrid = "blue", Navarra = "red", Teruel = "green4")

Data.plot <- Data |>
  mutate(Highlight = ifelse(Prov %in% names(highlight), highlight[Prov], NA))

ggplot(Data.plot, aes(x = Year, y = SMR, group = Prov)) +
  geom_line(colour = "grey75", linewidth = 0.4) +
  geom_line(data = filter(Data.plot, !is.na(Highlight)),
            aes(colour = Highlight), linewidth = 0.9) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_log10() +
  scale_colour_manual(values = colours) +
  labs(x = "Year", y = "SMR (log scale)", colour = NULL) +
  theme_bw()

## Maps of the SMRs ------------------------------------------------------------
paleta <- brewer.pal(10, "RdYlGn")[10:1]
breaks <- c(-Inf, 0.5, 0.67, 0.77, 0.91, 1, 1.1, 1.3, 1.5, 2, Inf)
lab <- c("< 0.50", "[0.50, 0.67)", "[0.67, 0.77)", "[0.77, 0.91)", "[0.91, 1.00)",
         "[1.00, 1.10)", "[1.10, 1.30)", "[1.30, 1.50)", "[1.50, 2.00)", "\u2265 2.00")

t.min <- min(Data$Year)
t.max <- max(Data$Year)

Map.SMR <- SpainPROV |>
  left_join(Data, by = "Prov") |>
  filter(Year %in% seq(t.min, t.max, length.out=8))

tm_shape(Map.SMR) +
  tm_polygons(fill = "SMR",
              fill.scale = tm_scale_intervals(breaks = breaks,
                                              values = paleta,
                                              labels = lab),
              fill.legend = tm_legend(title = "", reverse = TRUE,
                                      position = tm_pos_out("right", "center"),
                                      frame = FALSE)) +
  tm_facets_wrap(by = "Year", nrow = 3, ncol = 3)


## -----------------------------------------------------------------------------
## 4) Fitting spatio-temporal models with bigDM
## -----------------------------------------------------------------------------
interactions <- c(Additive = "none",
                  TypeI    = "TypeI",
                  TypeII   = "TypeII",
                  TypeIII  = "TypeIII",
                  TypeIV   = "TypeIV")

Models <- lapply(interactions, function(x) {
  STCAR_INLA(carto=SpainPROV, data=as.data.frame(Data),
             ID.area="Prov", ID.year="Year", O="O", E="E",
             spatial="BYM2", temporal="rw1",
             interaction=x,
             model="global", inla.mode="compact")
})


## -----------------------------------------------------------------------------
## 5) Model comparison
## -----------------------------------------------------------------------------
Comparison <- data.frame(pD    = sapply(Models, function(x) x$dic$p.eff),
                         DIC   = sapply(Models, function(x) x$dic$dic),
                         WAIC  = sapply(Models, function(x) x$waic$waic))

Comparison |>
  mutate(across(c(pD, DIC, WAIC), \(x) round(x, 2)))


## -----------------------------------------------------------------------------
## 6) Results of the selected model (Type IV interaction)
## -----------------------------------------------------------------------------
Model <- Models$TypeIV

## Hyperparameters -------------------------------------------------------------
Model$summary.hyperpar |> round(3)

## Spatial pattern and temporal trend ------------------------------------------
S <- length(unique(Data$Prov))

## Spatial pattern exp(xi_i) ##
## (the BYM2 random effect has 2S elements; the first S correspond to xi_i)
Spatial.marg <- lapply(Model$marginals.random$ID.area[1:S],
                       function(x) inla.tmarginal(exp, x))

Spatial <- data.frame(Prov        = unique(Model$.args$data$Area),
                      post.median = sapply(Spatial.marg, function(x) inla.qmarginal(0.5, x)),
                      post.prob   = sapply(Spatial.marg, function(x) 1-inla.pmarginal(1, x)))

## Temporal trend exp(gamma_t) ##
Temporal.marg <- lapply(Model$marginals.random$ID.year,
                        function(x) inla.tmarginal(exp, x))

Temporal <- data.frame(Year        = as.numeric(unique(Model$.args$data$Year)),
                       post.median = sapply(Temporal.marg, function(x) inla.qmarginal(0.5, x)),
                       post.q1     = sapply(Temporal.marg, function(x) inla.qmarginal(0.025, x)),
                       post.q2     = sapply(Temporal.marg, function(x) inla.qmarginal(0.975, x)))

Map.spatial <- SpainPROV |>
  left_join(Spatial, by = "Prov")

tm_shape(Map.spatial) +
  tm_polygons(fill = c("post.median", "post.prob"),
              fill.free = TRUE,
              fill.scale = list(tm_scale_intervals(
                                breaks = c(-Inf,0.77,0.83,0.91,1,1.1,1.2,1.3,Inf),
                                values = brewer.pal(8, "RdYlGn")[8:1],
                                labels = c("< 0.77", "[0.77, 0.83)", "[0.83, 0.91)", "[0.91, 1.00)",
                                           "[1.00, 1.10)", "[1.10, 1.20)", "[1.20, 1.30)", "\u2265 1.30")),
                                tm_scale_intervals(
                                  breaks = c(0, 0.1, 0.2, 0.8, 0.9, 1),
                                  values = brewer.pal(5, "Blues"),
                                  labels = c("[0, 0.1)", "[0.1, 0.2)", "[0.2, 0.8)", "[0.8, 0.9)", "[0.9, 1]"))),
              fill.legend = list(tm_legend(title = "exp(xi)", reverse = TRUE,
                                           position = tm_pos_in("right", "bottom"),
                                           frame = FALSE,
                                           title.size = 0.35,
                                           text.size = 0.4),
                                 tm_legend(title = "Prob", reverse = TRUE,
                                           position = tm_pos_in("right", "bottom"),
                                           frame = FALSE,
                                           title.size = 0.8,
                                           text.size = 0.4))) +
  tm_layout(panel.labels = c("Spatial pattern", "Exceedance probabilities"))

ggplot(Temporal, aes(x = Year, y = post.median)) +
  geom_ribbon(aes(ymin = post.q1, ymax = post.q2), fill = "#1f4e79", alpha = 0.2) +
  geom_line(linewidth = 1, colour = "#1f4e79") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  ylim(0,2) +
  labs(x = "Year", y = expression(exp(gamma[t]))) +
  theme_bw()

## Relative risks --------------------------------------------------------------
Results <- Data |>
  mutate(RR = Model$summary.fitted.values$`0.5quant`,
         Prob = 1-Model$summary.fitted.values$`1cdf`)

Map.years <- SpainPROV |>
  left_join(Results, by = "Prov") |>
  filter(Year %in% seq(t.min, t.max, length.out=8))

paleta <- brewer.pal(8, "RdYlGn")[8:1]
breaks <- c(-Inf, 0.77, 0.83, 0.91, 1, 1.1, 1.2, 1.3, Inf)
lab <- c("< 0.77", "[0.77, 0.83)", "[0.83, 0.91)", "[0.91, 1.00)", "[1.00, 1.10)", "[1.10, 1.20)", "[1.20, 1.30)", "\u2265 1.30")

tm_shape(Map.years) +
  tm_polygons(fill = "RR",
              fill.scale = tm_scale_intervals(breaks = breaks,
                                              values = paleta,
                                              labels = lab),
              fill.legend = tm_legend(title = "RR", reverse = TRUE,
                                      position = tm_pos_out("right", "center"),
                                      frame = FALSE)) +
  tm_facets_wrap(by = "Year", nrow = 3, ncol = 3)

## Posterior exceedance probabilities ------------------------------------------
paleta <- brewer.pal(5, "Blues")
breaks <- c(0, 0.1, 0.2, 0.8, 0.9, 1)
lab <- c("[0, 0.1)", "[0.1, 0.2)", "[0.2, 0.8)", "[0.8, 0.9)", "[0.9, 1]")

tm_shape(Map.years) +
  tm_polygons(fill = "Prob",
              fill.scale = tm_scale_intervals(breaks = breaks,
                                              values = paleta,
                                              labels = lab),
              fill.legend = tm_legend(title = "Prob", reverse = TRUE,
                                      position = tm_pos_out("right", "center"),
                                      frame = FALSE)) +
  tm_facets_wrap(by = "Year", nrow = 3, ncol = 3)

## Area-specific temporal evolution --------------------------------------------
RR.evolution <- Results |>
  mutate(RR.q1 = Model$summary.fitted.values$`0.025quant`,
         RR.q2 = Model$summary.fitted.values$`0.975quant`) |>
  filter(Prov %in% names(highlight)) |>
  mutate(Name = factor(highlight[Prov], levels = highlight)) |>
  arrange(Prov, Year)

ggplot(RR.evolution, aes(x = Year)) +
  geom_ribbon(aes(ymin = RR.q1, ymax = RR.q2), fill = "#1f4e79", alpha = 0.2) +
  geom_line(aes(y = SMR, colour = "SMR"), linewidth = 0.5) +
  geom_line(aes(y = RR, colour = "Relative risk"), linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_colour_manual(values = c("Relative risk" = "#1f4e79", "SMR" = "red")) +
  facet_wrap(~ Name, ncol = 3) +
  labs(x = "Year", y = "Relative risk", colour = NULL) +
  theme_bw() +
  theme(legend.position = "top")
