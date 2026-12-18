---
title: "A code to calculate the energy flux of ocean waves from oceanographic buoy data"
tags:
  - wave energy flux
  - oceanographic buoys
  - linear wave theory
  - Julia
  - Python
  - GNU Octave
authors:
  - name: Thalles Augusto Abreu Araújo
    orcid: 0000-0002-6204-6886
    affiliation: 1, 2
  - name: Andriee Alcazar
    orcid: 0009-0003-1502-4945
    affiliation: 3
  - name: Breylla Campos Carvalho
    orcid: 0000-0001-5131-6177
    affiliation: 3, 4
affiliations:
  - name: University of Western Australia, Australia
    index: 1
  - name: Brazilian Navy, Brazil
    index: 2
  - name: Universidade Federal de São Paulo, Brazil
    index: 3
  - name: Universidade do Estado do Rio de Janeiro, Brazil
    index: 4
date: 9 July 2025
bibliography: references.bib
---

## Summary

The `wef` (wave energy flux algorithm) is a function for estimating the wave energy flux vector from statistical wave parameters commonly reported by oceanographic buoys. It uses significant wave height, mean period, water depth, latitude, water density, and wave and coast directions to calculate flux magnitude and its geographic and coast components. The function solves the linear wave dispersion relation for finite depth and is implemented in Python, Julia, and GNU Octave.

## Statement of need

Quantifying wave energy flux in nearshore environments is critical for coastal geomorphology, engineering, and climate adaptation research. Existing tools often assume deep-water approximations or omit Earth’s rotational effects. This function fills a niche by offering:

- The energy flux of ocean waves serves as a parameter in operational forecasting.
- Computational models for ocean forecasting are improved by assimilating ocean data.
- Several oceanographic buoys provide statistical information about waves in a non-spectral fashion.

Many buoy products provide summary statistics such as significant wave height and characteristic periods. Those parameters are useful for estimating flux, but they do not by themselves give a coast-relative vector. A user may need a concise calculation that accepts these commonly available statistics, accounts for finite water depth, and projects the flux into geographic and shoreline directions. The `wef` (wave energy flux algorithm) addresses this use case with a small, vectorized function in three programming languages. The inputs and directional conventions are explicit, and the output contains both geographic and coast-relative components. This makes the calculation straightforward to incorporate into teaching materials, exploratory analyses, and data processing workflows.

## State of the field

Wave energy flux has been used to assess global wave power trends and to investigate changes in extreme coastal wave conditions. Chen (2024) analyzed seven decades of global wave power and its relationship with prolonged ocean warming, while Mentaschi et al. (2017) examined projected changes in extreme coastal wave energy flux and their links to large-scale climate variability. These studies illustrate the relevance of wave energy flux to resource assessment and coastal hazard research. The `wef` software complements such large-scale analyses by calculating finite-depth flux from bulk wave parameters and resolving it into geographic and coast-relative components; it is not a spectral wave model and does not simulate wave transformation [@chen2024wavepower; @mentaschi2017extreme].

## Software design/functionality

The software provides a function, `wef`, implemented in Julia, Python, and GNU Octave. It calculates the wave energy flux vector from significant wave height, mean wave period, water depth, latitude, water density, wave propagation direction, and coastline orientation. The function solves the linear wave dispersion relation iteratively to account for finite water depth, calculates the group velocity, and resolves the flux into eastward, northward, coast-normal, and alongshore components. All implementations use the same input and output conventions. Directions are azimuths measured clockwise from north; `dir_wave` specifies the direction to which waves propagate, and `dir_coast` specifies the seaward-facing coastal normal. The method estimates flux at the input location and does not account for refraction or diffraction between that location and the coast.

## Mathematics

Uses an iterative dispersion relation for arbitrary depths.

Accounts for gravity variation with latitude.

Depth-inclusive energy flux computation valid across shallow, intermediate, and deep waters.

Built-in correction for latitude-dependent gravity.

$$
P = \frac{\rho \cdot g \cdot H_s^2}{16} \cdot \left[\frac{1}{2} + \frac{\tau \cdot d}{\lambda \cdot \sinh(2 \cdot \tau \cdot d / \lambda)}\right] \cdot c
$$

$$
P_{\perp} = P \cdot n = P_x n_x + P_y n_y
$$

Where $\mathbf{n} = n_x \cdot \mathbf{i} + n_y \cdot \mathbf{j}$ is a unit vector perpendicular to the coast that points to the sea. $H_s$ as input, making it suitable for real ocean conditions. Oceanographic buoys commonly report bulk wave parameters used to estimate `wef`. The significant wave height ($H_s$, in m) characterizes the energy density of the sea state, while the wave period ($T_m$, in s) is used with the local water depth ($d$, in m) to solve the dispersion relation and determine the wave number ($k$, in m$^{-1}$) and phase velocity ($c$, in m s$^{-1}$). Together, these quantities define the finite-depth correction to the flux. The calculation also uses water density ($\rho$, in kg m$^{-3}$) and gravitational acceleration ($g$, in m s$^{-2}$); in this implementation, $g$ varies with latitude.

Wave direction specifies the orientation of the flux vector, while coastline direction defines the axes used to resolve it into cross-shore and alongshore components. Because some datasets report the direction waves come from, that direction must be converted to the propagation direction expected by the function. Thus, buoy observations provide the wave height, period, and often direction, while depth, density, latitude, and coastline orientation complete the inputs needed to calculate the flux and its components.

## Usage

The function requires bulk wave parameters: significant wave height ($H_s$), mean wave period ($T_m$), and wave direction, along with local depth, latitude, water density, and seaward coastline direction. Check the period definition and directional convention in the source data before using them. Some datasets report the direction FROM which waves arrive; convert it to the propagation direction expected by `wef` using (direction_from + 180) mod 360. The example data are available from the Copernicus Marine global wave reanalysis product GLOBAL_MULTIYEAR_WAV_001_032, dataset cmems_mod_glo_wav_my_0.2deg_PT3H-i, at the project’s extraction point near Santos, Brazil (46.364813° W, 23.989424° S). The project’s Dados directory contains CSV files for significant wave height (VHM0), mean period (VTM10), and mean wave direction (VMDR). These are model reanalysis values, not in-situ buoy observations. Match records by timestamp and use only complete records. Use site-specific depth and coastline orientation when interpreting coast-relative flux.

### Julia

Run `julia example.jl` from the Julia example directory. The script loads `wef.jl` from the same directory and demonstrates how to pass wave parameters to the function. The function returns a tuple containing the flux magnitude and its eastward, northward, coast-normal, & alongshore components.

### Python

Run `python example.py` from the Python example directory. The implementation requires NumPy. The function returns the flux magnitude and its four directional components in a dictionary. For a time series, provide arrays of matching length for the wave parameters.

### Octave

Run `example.m` from the Octave example directory. The script adds the function’s directory to the search path. The function returns the flux magnitude and its four directional components as separate outputs. For a time series, provide vectors of matching size; scalar parameters can be expanded across the records.

## Acknowledgements

The first author acknowledges the Brazilian Navy for its support during the early stages of developing the algorithm. This project received no financial support.

## References
