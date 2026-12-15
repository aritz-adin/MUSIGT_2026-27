## -----------------------------------------------------------------------------
## 1) Objectives:
##    - Build the neighbourhood structure of the Spanish provinces,
##      connecting the Balearic Islands to the mainland.
##    - Fit a Poisson hierarchical model with different priors for the random
##      effects (iid, iCAR, Leroux and BYM2) using R-INLA.
##    - Compare the models using the DIC and WAIC criteria.
##    - Map the posterior relative risks and the posterior exceedance
##      probabilities P(r_i > 1 | O) of the selected model.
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
library(spdep)
library(tmap)


## -----------------------------------------------------------------------------
## 3) Description of the data
## -----------------------------------------------------------------------------
load(url("https://raw.githubusercontent.com/aritz-adin/MUSIGT_2026-27/main/data/SpainPROV_LungCancer.Rdata"))

LungCancer.F <- LungCancer |>
  filter(Sex=="Females") |>
  filter(Year==2024)


## Reference rates, expected cases and SMRs ------------------------------------
ref.rates <- LungCancer.F |>
  group_by(Age.group) |>
  summarise(R = sum(Deaths)/sum(Pop),
            .groups = "drop")

Data <- LungCancer.F |>
  group_by(Prov, Age.group) |>
  summarise(Deaths = sum(Deaths),
            Pop = sum(Pop),
            .groups = "drop") |>
  left_join(ref.rates, by = "Age.group") |>
  group_by(Prov) |>
  summarise(O = sum(Deaths),
            E = sum(R*Pop),
            .groups = "drop") |>
  mutate(SMR = O/E)

head(Data)


## -----------------------------------------------------------------------------
## 4) Neighbourhood structure
## -----------------------------------------------------------------------------

## Neighbours by contiguity ----------------------------------------------------
nb <- poly2nb(SpainPROV)
summary(nb)


## Connecting the Balearic Islands ---------------------------------------------
graph <- connect_subgraphs(SpainPROV, ID.area="Prov")

W <- graph$W
carto.nb <- graph$nb
summary(carto.nb)


## Plot of the neighbourhood graph ---------------------------------------------
coords <- st_centroid(st_geometry(SpainPROV), of_largest_polygon=TRUE)

plot(SpainPROV$geometry, axes=T)
plot(carto.nb, coords, pch=19, cex=0.5, col="red", add=TRUE)


## -----------------------------------------------------------------------------
## 5) Fitting the models with R-INLA
## -----------------------------------------------------------------------------

## Prior distributions for the hyperparameters ---------------------------------
sdunif <- "expression:
  logdens = -log_precision/2;
  return(logdens)"

lunif <- "expression:
  a = 1;
  b = 1;
  beta = exp(theta)/(1+exp(theta));
  logdens = lgamma(a+b)-lgamma(a)-lgamma(b)+(a-1)*log(beta)+(b-1)*log(1-beta);
  log_jacobian = log(beta*(1-beta));
  return(logdens+log_jacobian)"


## Model formulas --------------------------------------------------------------
f.iid <- O ~ 1 + f(ID.area, model="iid",
                   hyper=list(prec=list(prior=sdunif)))

f.icar <- O ~ 1 + f(ID.area, model="besag", constr=TRUE, graph=W,
                    hyper=list(prec=list(prior=sdunif)))

f.leroux <- O ~ 1 + f(ID.area, model="besagproper2", constr=TRUE, graph=W,
                      hyper=list(prec   = list(prior=sdunif),
                                 lambda = list(prior=lunif)))

f.bym2 <- O ~ 1 + f(ID.area, model="bym2", constr=TRUE, graph=W,
                    hyper=list(prec = list(prior=sdunif),
                               phi  = list(prior=lunif)))


## Data for INLA: area identifier in the same order as W -----------------------
Data.INLA <- Data |>
  mutate(ID.area = match(Prov, SpainPROV$Prov)) |>
  arrange(ID.area)

all(Data.INLA$Prov == SpainPROV$Prov)


## Model fitting ---------------------------------------------------------------
fit_model <- function(formula) {
  inla(formula, family="poisson",
       data=Data.INLA, E=Data.INLA$E,
       control.predictor = list(compute=TRUE),
       control.compute   = list(dic=TRUE, waic=TRUE,
                                return.marginals.predictor=TRUE))
}

Models <- list(iid    = fit_model(f.iid),
               iCAR   = fit_model(f.icar),
               Leroux = fit_model(f.leroux),
               BYM2   = fit_model(f.bym2))


## -----------------------------------------------------------------------------
## 6) Model comparison
## -----------------------------------------------------------------------------
Comparison <- data.frame(pD    = sapply(Models, function(x) x$dic$p.eff),
                         DIC   = sapply(Models, function(x) x$dic$dic),
                         WAIC  = sapply(Models, function(x) x$waic$waic))

Comparison |>
  mutate(across(c(pD, DIC, WAIC), \(x) round(x, 2)))


## -----------------------------------------------------------------------------
## 7) Results of the BYM2 model
## -----------------------------------------------------------------------------
Model <- Models$BYM2


## Hyperparameters -------------------------------------------------------------
Model$summary.hyperpar |> round(3)

marg.prec <- Model$marginals.hyperpar[[1]]   # precision tau
marg.phi  <- Model$marginals.hyperpar[[2]]   # mixing parameter phi

post <- rbind(data.frame(inla.smarginal(marg.prec), param = "tau"),
              data.frame(inla.smarginal(marg.phi),  param = "phi"))

post$param <- factor(post$param,
                     levels = c("tau", "phi"),
                     labels = c("tau[xi]", "phi"))

post.mean <- data.frame(param = factor(c("tau[xi]", "phi"), levels = c("tau[xi]", "phi")),
                        mean  = Model$summary.hyperpar$mean)

ggplot(post, aes(x = x, y = y)) +
  geom_line(linewidth = 1, colour = "#1f4e79") +
  geom_vline(data = post.mean, aes(xintercept = mean), linetype = "dashed") +
  facet_wrap(~ param, scales = "free", labeller = label_parsed) +
  labs(x = NULL, y = "Posterior density") +
  theme_bw()


## Relative risks --------------------------------------------------------------
Map <- SpainPROV |>
  left_join(Data.INLA, by = "Prov") |>
  mutate(RR    = Model$summary.fitted.values$mean,
         RR.sd = Model$summary.fitted.values$sd)

Map |> st_drop_geometry() |> head()


## Maps of SMRs and relative risks ---------------------------------------------
breaks <- c(-Inf, 0.77, 0.83, 0.91, 1, 1.1, 1.2, 1.3, Inf)
lab <- c("< 0.77", "[0.77, 0.83)", "[0.83, 0.91)", "[0.91, 1.00)",
         "[1.00, 1.10)", "[1.10, 1.20)", "[1.20, 1.30)", "\u2265 1.30")

paleta <- brewer.pal(8, "RdYlGn")[8:1]

tm_shape(Map) +
  tm_polygons(fill = c("SMR", "RR"),
              fill.free = FALSE,
              fill.scale = tm_scale_intervals(breaks = breaks,
                                              values = paleta,
                                              labels = lab),
              fill.legend = tm_legend(title = "", reverse = TRUE,
                                      position = tm_pos_out("right", "center"))) +
  tm_layout(panel.labels = c("SMR", "Relative risks (BYM2)"))


## SMRs vs. relative risks -----------------------------------------------------
ggplot(Map, aes(x = SMR, y = RR)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(alpha = 0.6, colour = "#1f4e79") +
  labs(x = "SMR", y = "Relative risk (BYM2)") +
  coord_equal(xlim=c(0.3,1.4), ylim=c(0.3,1.4)) +
  theme_bw()


## Posterior exceedance probabilities P(r_i > 1 | O) ---------------------------
Map <- Map |>
  mutate(Prob = sapply(Model$marginals.fitted.values,
                       function(x) 1 - inla.pmarginal(1, x)))

breaks.prob <- c(0, 0.1, 0.2, 0.8, 0.9, 1)
lab.prob <- c("[0, 0.1)", "[0.1, 0.2)", "[0.2, 0.8)", "[0.8, 0.9)", "[0.9, 1]")

paleta.prob <- brewer.pal(5, "Blues")

tm_shape(Map) +
  tm_polygons(fill = "Prob",
              fill.scale = tm_scale_intervals(breaks = breaks.prob,
                                              values = paleta.prob,
                                              labels = lab.prob),
              fill.legend = tm_legend(title = "Probability", reverse = TRUE,
                                      position = tm_pos_out("right", "center"),
                                      frame = FALSE))


## Posterior distribution of the relative risk of Navarre ----------------------
id <- which(Map$Prov=="31")    # Navarre (INE code 31)

Model$summary.fitted.values[id,]
