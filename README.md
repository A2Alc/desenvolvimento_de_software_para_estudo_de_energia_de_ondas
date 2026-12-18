# **WEF — Wave Energy Flux**

WEF is a small scientific software project for calculating the horizontal energy flux vector of surface gravity waves from bulk wave parameters. It includes implementations in Python, Julia, and GNU Octave.

The function uses linear (Airy) wave theory and solves the dispersion relation iteratively to account for finite water depth. It returns the flux magnitude, eastward and northward components, and components perpendicular and parallel to the coast.

## **Inputs**

The function accepts:

Hs: significant wave height, in meters.

Tm: mean wave period, in seconds.

d: local water depth, in meters.

lat: latitude in degrees; north is positive and south is negative.

dens: water density, in kg/m³.

dir_wave: direction toward which waves propagate, in degrees clockwise from north.

dir_coast: seaward-facing coastline normal, in degrees clockwise from north.

Wave products may report the direction from which waves come. Convert that direction to the propagation direction expected by WEF using (direction_from + 180) % 360.

## **Outputs**

The function returns five components, all in kW/m:

P: magnitude of the wave energy flux.

Px: eastward component.

Py: northward component.

Pper: coast-normal component, positive toward shore.

Ppar: alongshore component, positive to the right when facing seaward.

The calculation estimates flux at the location represented by the input parameters. It does not simulate refraction, diffraction, or other wave transformations between that location and the coast.

## **Implementations and examples**

Each language directory contains the wef function and an example script:

*Python*: python/wef.py and python/example.py

*Julia*: julia/wef.jl and julia/example.jl

*GNU Octave*: octave/wef.m and octave/example.m

Run the example from its directory:

python example.py

julia example.jl

## **example**

The examples read ondas_santos_2016.csv from C:\Users\andri\Downloads. Update the path in each example if the CSV is stored elsewhere. The dataset is a Copernicus Marine wave reanalysis for the Santos region, not an in-situ buoy record. The example uses illustrative local depth and coastline orientation; replace them with site-specific values for scientific interpretation.

## **Requirements**

Python example: Python, NumPy, and pandas.

Julia example: Julia.

GNU Octave example: GNU Octave.

# **License**

This project is distributed under the MIT License. See LICENSE.txt.

# **Citation**

If you use this software, please cite the associated paper:

Araújo, T. A. A., Alcazar, A., and Carvalho, B. C. A code to calculate the energy flux of ocean waves from oceanographic buoy data. Journal of Open Source Software. DOI: to be added after publication.

Repository: https://github.com/A2Alc/Desenvolvimento-de-software-para-estudo-de-energia-de-ondas
