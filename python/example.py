# Authors: Thalles A. A. Araújo (<https://orcid.org/0000-0002-6204-6886>), Andriee Alcazar (<https://orcid.org/0009-0003-1502-4945>) and Breylla Campos Carvalho (<https://orcid.org/0001-5131-6177>)
# Contacts: <thalles.araujo@alumni.usp.br> <a.alcazar@unifesp.br>
# Version: v1.0.0
# If you use this code, please cite the article <https://joss.theoj.org/papers/10.21105/joss.01234>.
# Feel free to send suggestions for improvement to <thalles.araujo@alumni.usp.br> and <a.alcazar@unifesp.br>.
# Implementations of this code in Julia, Python, and Octave are available at the repository


"""Run WEF for the Santos-region Copernicus Marine 2016 wave time series."""
from pathlib import Path

import numpy as np
import pandas as pd

from wef import wef


DATA_FILE = Path(r"C:\Users\andri\Downloads\ondas_santos_2016.csv")
# Load the downloaded 2016 wave data for the Santos region.
waves = pd.read_csv(DATA_FILE)

# Use one grid cell consistently across the example; remove missing wave records.
# Keeping one cell makes the time series represent a single location.
waves = waves.loc[
    (waves["latitude"] == -24.0)
    & np.isclose(waves["longitude"], -46.400005)
].dropna(subset=["VHM0", "VTM10", "VMDR"]).copy()

if waves.empty:
    raise ValueError("No complete records found for the selected grid cell.")

# VMDR is the direction FROM which waves come; wef expects propagation TO.
# Some timestamps have missing values, so only complete observations are used above.
waves["dir_wave"] = (waves["VMDR"] + 180.0) % 360.0

# Illustrative local parameters; update depth and coastal normal for the site.
# These settings are examples; use local bathymetry and coastline orientation for applications.
depth_m = 100.0
coast_seaward_azimuth_deg = 166.0
results = wef(
    Hs=waves["VHM0"].to_numpy(),
    T=waves["VTM10"].to_numpy(),
    d=depth_m,
    lat=-24.0,
    dens=1025.0,
    dir_wave=waves["dir_wave"].to_numpy(),
    dir_coast=coast_seaward_azimuth_deg,
)

# Summarize the series so the results are easy to inspect.
print(f"Complete records: {len(waves)}")
print(f"Grid cell: {waves.iloc[0]['latitude']}°, {waves.iloc[0]['longitude']}°")
print("First record:", waves.iloc[0]["time"])
print("Last record:", waves.iloc[-1]["time"])
for key in ("P", "Px", "Py", "Pper", "Ppar"):
    print(f"{key}: first={results[key][0]:.3f}, maximum={np.max(results[key]):.3f} kW/m")
