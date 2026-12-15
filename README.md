# Máster en Sistemas de Información Geográfica y Teledetección


<p align="left">

<img src="img/UPNA.jpg" height="60">     
<img src="img/MUSIGT.jpg" height="60">
</p>

## Análisis y Predicción Estadística de Datos Espacio-Temporales

Máster en Sistemas de Información Geográfica y Teledetección · Academic
year 2026-27

**Lecturers:** Aritz Adin and Tomás Goicoa (Universidad Pública de
Navarra)

------------------------------------------------------------------------

![](img/banner.png)

------------------------------------------------------------------------

### Chapter 3: Cokriging

**Examples** (guided practicals with commented code)

|  | Description |
|----|----|
| 📘 [Example 3.1](./Chapter3_Example1.html) | Meuse data: direct and cross-semivariograms, linear model of coregionalization |
| 📘 [Example 3.2](./Chapter3_Example2.html) | Meuse data: co-kriging prediction |
| 📘 [Example 3.3](./Chapter3_Example3.html) | Navarre weather stations: co-kriging of maximum temperature |

**Exercises** (to be solved by the students)

|  | Description |
|----|----|
| ✏️ [Exercise 3.1](./Chapter3_Exercise1.html) | Meuse data: co-kriging of cadmium using copper |
| ✏️ [Exercise 3.2](./Chapter3_Exercise2.html) | Navarre weather stations: co-kriging vs. universal kriging |

------------------------------------------------------------------------

### Chapter 4: Disease mapping

**Examples** (guided practicals with commented code)

|  | Description |
|----|----|
| 📘 [Example 4.1](./Chapter4_Example1.html) | Lung cancer mortality in Spain: crude rates, expected cases and SMRs |
| 📘 [Example 4.2](./Chapter4_Example2.html) | Lung cancer mortality in Spain: spatial models with R-INLA |

------------------------------------------------------------------------

### Requirements

The practical sessions use the following R packages:

``` r
install.packages(c("bigDM", "dplyr", "ggplot2", "gstat", "mapSpain", "RColorBrewer", "sf", "sp", "spdep", "tmap"))
```

The `INLA` package is not available from CRAN. It can be installed from
its own repository:

``` r
install.packages("INLA", repos = c(getOption("repos"),
                 INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

------------------------------------------------------------------------

### References

- Adin, A., Orozco-Acosta, E., & Ugarte, M. D. (2026). *bigDM: Scalable
  Bayesian Disease Mapping Models for High-Dimensional Data*. R package
  version 0.5.9. <https://github.com/spatialstatisticsupna/bigDM>

- Bivand, R. S., Pebesma, E., & Gómez-Rubio, V. (2013). *Applied Spatial
  Data Analysis with R* (2nd ed.). Springer. <https://asdar-book.org/>

- Bivand, R. (2022). “R Packages for Analyzing Spatial Data: A
  Comparative Case Study with Areal Data.” *Geographical Analysis*,
  54(3), 488-518. <https://doi.org/10.1111/gean.12319>

- Pebesma, E. J. (2004). “Multivariable geostatistics in S: the `gstat`
  package.” *Computers & Geosciences*, 30(7), 683-691.
  <https://doi.org/10.1016/j.cageo.2004.03.012>

- Pebesma, E. (2018). “Simple Features for R: Standardized Support for
  Spatial Vector Data.” *The R Journal*, 10(1), 439-446.
  <https://doi.org/10.32614/RJ-2018-009>

- Pebesma, E., & Bivand, R. (2023). *Spatial Data Science: With
  Applications in R*. Chapman & Hall/CRC. <https://r-spatial.org/book>

- Rue, H., Martino, S., & Chopin, N. (2009). “Approximate Bayesian
  inference for latent Gaussian models by using integrated nested
  Laplace approximations.” *Journal of the Royal Statistical Society:
  Series B*, 71(2), 319-392.
  <https://doi.org/10.1111/j.1467-9868.2008.00700.x>

- Tennekes M (2018). “tmap: Thematic Maps in R.” *Journal of Statistical
  Software*, 84(6), 1-39. <https://doi.org/10.18637/jss.v084.i06>
