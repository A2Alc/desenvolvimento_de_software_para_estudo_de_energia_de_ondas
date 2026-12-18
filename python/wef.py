# Authors: Thalles A. A. Araújo (<https://orcid.org/0000-0002-6204-6886>), Andriee Alcazar (<https://orcid.org/0009-0003-1502-4945>) and Breylla Campos Carvalho (<https://orcid.org/0001-5131-6177>)
# Contacts: <thalles.araujo@alumni.usp.br> <a.alcazar@unifesp.br>
# Version: v1.0.0
# If you use this code, please cite the article <https://joss.theoj.org/papers/10.21105/joss.01234>.
# Feel free to send suggestions for improvement to <thalles.araujo@alumni.usp.br> and <a.alcazar@unifesp.br>.
# Implementations of this code in Julia, Python, and Octave are available at the repository


def wef(Hs, T, d, lat, dens, dir_wave, dir_coast):
    """
    Calculate the horizontal wave energy flux vector using linear wave theory.

    Parameters
    ----------
    Hs : float or array_like
        Significant wave height, in m.
    T : float or array_like
        Mean wave period, in s. Use the spectral mean period associated
        with the wave data; this is not the peak period.
    d : float or array_like
        Local water depth, in m.
    lat : float or array_like
        Latitude, in degrees. North is positive and south is negative.
    dens : float or array_like
        Water density, in kg m-3.
    dir_wave : float or array_like
        Direction TO which waves propagate, in degrees clockwise from north.
    dir_coast : float or array_like
        Direction TO which the coast faces (seaward normal), in degrees
        clockwise from north.

    Returns
    -------
    dict
        P : float or ndarray
            Magnitude of the wave energy flux, in kW m-1.
    Pper : float or ndarray
        Signed component in the onshore direction, in kW m-1.
        Positive means flux toward the coast; negative means offshore.
        Ppar : float or ndarray
            Signed component parallel to the coast, in kW m-1. Positive is
            to the right when standing on the beach and facing seaward.
        Px : float or ndarray
            Eastward component, in kW m-1.
        Py : float or ndarray
            Northward component, in kW m-1.

    Notes
    -----
    Inputs must be scalars or broadcast-compatible arrays. The direction
    convention is azimuth clockwise from north and specifies propagation
    direction ("toward"), not the direction waves come from.

    The method uses linear Airy wave theory and does not account for
    refraction or diffraction between the measurement location and the coast.
    """
    import numpy as np

    Hs, T, d, lat, dens, dir_wave, dir_coast = np.broadcast_arrays(
        np.asarray(Hs, dtype=float),
        np.asarray(T, dtype=float),
        np.asarray(d, dtype=float),
        np.asarray(lat, dtype=float),
        np.asarray(dens, dtype=float),
        np.asarray(dir_wave, dtype=float),
        np.asarray(dir_coast, dtype=float),
    )

    inputs = (Hs, T, d, lat, dens, dir_wave, dir_coast)
    if not all(np.all(np.isfinite(x)) for x in inputs):
        raise ValueError("All inputs must contain only finite values.")
    if np.any(Hs < 0):
        raise ValueError("Hs must be non-negative.")
    if np.any(T <= 0):
        raise ValueError("T must be positive.")
    if np.any(d <= 0):
        raise ValueError("d must be positive.")
    if np.any(dens <= 0):
        raise ValueError("dens must be positive.")
    if np.any(np.abs(lat) > 90):
        raise ValueError("Latitude must be between -90 and 90 degrees.")

    # Effective gravity including the centrifugal acceleration from rotation.
    G = 6.6743015e-11
    earth_mass = 5.9736e24
    earth_radius = 6.371e6
    rotation_rate = 2.0 * np.pi / 86164.0905
    lat_rad = np.deg2rad(lat)
    g = G * earth_mass / earth_radius**2 - (
        rotation_rate**2 * earth_radius * np.cos(lat_rad)**2
    )

    # Solve L = (g T^2 / 2 pi) tanh(2 pi d / L) by fixed-point iteration.
    L_deep = g * T**2 / (2.0 * np.pi)
    L = L_deep.copy()
    converged = np.zeros(L.shape, dtype=bool)

    for _ in range(1000):
        L_next = L_deep * np.tanh(2.0 * np.pi * d / L)
        converged |= np.abs(L_next - L) <= 0.001
        L = np.where(converged, L, L_next)
        if np.all(converged):
            break
    else:
        raise RuntimeError("Wavelength iteration did not converge.")

    k = 2.0 * np.pi / L
    omega = 2.0 * np.pi / T
    c = omega / k

    # Azimuth clockwise from north: east = sin(theta), north = cos(theta).
    wave_rad = np.deg2rad(dir_wave)
    wave_east = np.sin(wave_rad)
    wave_north = np.cos(wave_rad)

    # Mean wave energy per unit horizontal area for significant wave height.
    E = dens * g * Hs**2 / 16.0

    # Group velocity for finite water depth.
    two_kd = 2.0 * k * d
    # Stable evaluation of x/sinh(x) when x is large.
    ratio = np.zeros_like(two_kd)
    moderate = two_kd < 50.0
    np.divide(
        two_kd,
        np.sinh(np.minimum(two_kd, 50.0)),
        out=ratio,
        where=moderate,
    )
    group_factor = 0.5 * (1.0 + ratio)
    Cg = group_factor * c

    # Energy flux, converted from W/m to kW/m.
    Px = E * Cg * wave_east / 1000.0
    Py = E * Cg * wave_north / 1000.0
    P = np.hypot(Px, Py)

    # dir_coast points seaward. The onshore unit normal is its negative.
    coast_rad = np.deg2rad(dir_coast)
    Pper = -(Px * np.sin(coast_rad) + Py * np.cos(coast_rad))
    # Positive alongshore is to the right when facing seaward, 90 degrees
    # counterclockwise from the seaward normal in east-north coordinates.
    Ppar = -Px * np.cos(coast_rad) + Py * np.sin(coast_rad)

    result = {"P": P, "Px": Px, "Py": Py, "Pper": Pper, "Ppar": Ppar}
    return {key: value.item() if value.ndim == 0 else value
            for key, value in result.items()}
