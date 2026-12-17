# SHEM_analysis
This repository contains the model source modifications, configuration files, and Python notebooks used to tune, evaluate and analyze SalishSeaCast-SHEM

[![DOI](https://zenodo.org/badge/github/1499768609.svg)](https://doi.org/10.5281/zenodo.25306308)
### Analysis ###
`analysis/`
- `TS_hbac.ipynb`: heterotrophic bacterial biomass in relation to temperature and salinity
- `regional_analysis.ipynb`: regional and thalweg distributions of bacteria, nitrogen, grazing and production
- `impact_Zoo.ipynb`: differences in zooplankton (Z1, Z2) between model versions and with/without bacteria
- `hypoxia.ipynb`: bottom-layer oxygen and hypoxic area
- `eval/`: evaluation of O2, NO3, primary and bacterial production

The `.npy` files hold intermediate results used by the notebooks.

### Model version comparison ###
`model_versions_compare/`: notebooks comparing SHEM test runs and earlier model versions, by region and variable.

### Tuning ###
`tuning/`: parameter tuning and evaluation of O2, NO3 and production. The observation data is not available in the repository but is described and cited in the paper.

### Figures ###
`figures/`
- `Figure_1.ipynb`: heterotrophic bacteria along thalwegs
- `Figure_2.ipynb`: bacterial vertical profiles and maximum concentrations
- `Figure_3.ipynb`: nitrogen changes relative to v202111
- `Figure_4.ipynb`: zooplankton changes relative to v202111
- `Figure_5.ipynb`: oxygen and hypoxic area changes relative to v202111
- `salishmap.ipynb`: map of the Salish Sea

### Config files ###
`config_files/`: biology and tracer namelists, output (XIOS) field and file definitions, and example run files.

### Model source ###
`NEMO/MY_SRC/`: modified NEMO Fortran source files.

## Requirements
Python with Jupyter, numpy, pandas, xarray, and matplotlib. Some notebooks may need additional packages.

## Data
Model output and forcing files are not included. This data can be requested.

### Acknowledgements ###
This README was drafted with the help of Claude (Claude Sonnet 5.5, Anthropic, December 2026) and reviewed by the author.
