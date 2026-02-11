# RVF-R0-Spatial-Climate-Model

This repository contains the full reproducible R code used to:

1. Derive the basic reproduction number (R₀) of Rift Valley Fever using next-generation matrix theory.
2. Spatialize R₀ as a function of temperature, precipitation, livestock density, and land-use suitability.
3. Generate monthly and mean-climate R₀ maps (2008–2022 baseline).
4. Project future R₀ under CMIP6 SSP2-4.5 and SSP5-8.5 scenarios (2050s, 2070s, 2100s).
5. Compute range shifts (ΔR₀) between future and baseline conditions.

## Data Sources
- TerraClimate (Abatzoglou et al., 2018)
- Gridded Livestock of the World (FAO, 2022)
- CMIP6 GCMs (EC-Earth3-Veg, HadGEM3-GC31-LL, INM-CM5-0, IPSL-CM6A-LR)

## Reproducibility
All spatial analyses were conducted in R using the terra package.
