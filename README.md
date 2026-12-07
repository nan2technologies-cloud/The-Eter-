# The Vortex-Dynamic and Vacuum-Energetic World Model (175 SPARC Galaxies)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24955116.svg)](https://doi.org/10.5281/zenodo.24955116)

**Author:** Nándor T. Borbély  
**Affiliation:** N@N2 Technologies  

## Overview
This repository contains the official manuscript, empirical verification datasets, visualizations, and zero-dependency Python reproduction scripts for **The Vortex-Dynamic and Vacuum-Energetic World Model**. 

The model defines the vacuum as a superfluid antimatter-ether matrix and describes gravity through an active mass-rotation dynamo coefficient, reproducing flat galactic rotation curves across dwarf, low-surface-brightness, and giant spiral galaxies **without dark matter halos**.

## SPARC 175-Galaxy Empirical Verification
Using all **3,391 radial data points** across the **175 disk and dwarf galaxies** in the official SPARC database (*Lelli, McGaugh & Schombert 2016*), orbital velocities are evaluated via a single universal coupling constant:

$$V_{\text{model}}(R) = \sqrt{V_{\text{bar}}^2(R) + \kappa_{\text{ether}} \sqrt{R}\, V_{\text{bar}}(R)}, \quad \kappa_{\text{ether}} = 45.90\ \frac{\text{km/s}}{\sqrt{\text{kpc}}}$$

### Key Results (Zero Dark Matter)
* **Outer Periphery Stabilization (Fixed M/L):** Improves outer radial velocity residuals ($R_{\max}$) in **159 of 175 galaxies (90.9%)**, reducing median per-galaxy RMSE from **40.95 km/s** (Classical Newtonian) to **12.41 km/s**.
* **Accounting for Stellar M/L Uncertainty ($0.15 \le \Upsilon_{\text{disk}} \le 0.90$):** Keeping $\kappa_{\text{ether}} = 45.90$ strictly universal and zero dark matter improves **166 of 175 galaxies (94.9%)**, lowering the median per-galaxy RMSE to **8.08 km/s** (within typical radio-interferometric and $\sin(i)$ inclination uncertainties).

## Citation
> **Borbély, N. T. (2026).** *The Vortex-Dynamic and Vacuum-Energetic World Model (175 SPARC Galaxies)* (Version v1.0.0). N@N2 Technologies. Zenodo. https://doi.org/10.5281/zenodo.24955116

## Acknowledgments / Computational Assistance
Data processing scripts, statistical batch evaluation of the SPARC catalog, and English manuscript formatting were assisted by Google Gemini AI under the direction and theoretical framework of the author.
