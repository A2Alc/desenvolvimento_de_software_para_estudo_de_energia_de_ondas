% Authors: Thalles A. A. Araújo (<https://orcid.org/0000-0002-6204-6886>), Andriee Alcazar (<https://orcid.org/0009-0003-1502-4945>) and Breylla Campos Carvalho (<https://orcid.org/0001-5131-6177>)
% Contacts: <thalles.araujo@alumni.usp.br> <a.alcazar@unifesp.br>
% Version: v1.0.0
% If you use this code, please cite the article <https://joss.theoj.org/papers/10.21105/joss.01234>.
% Feel free to send suggestions for improvement to <thalles.araujo@alumni.usp.br> and <a.alcazar@unifesp.br>.
% Implementations of this code in Julia, Python, and Octave are available at the repository


function [P, Px, Py, Pper, Ppar] = wef(Hs, Tm, d, lat, dens, dir_wave, dir_coast)

  % Expand scalar inputs to the common array size, then validate physical inputs.
  target_size = size(Hs);
  all_sizes = {size(Hs), size(Tm), size(d), size(lat), size(dens), ...
               size(dir_wave), size(dir_coast)};
  for j = 1:numel(all_sizes)
    current = all_sizes{j};
    if prod(current) > 1
      if prod(target_size) == 1
        target_size = current;
      elseif !isequal(current, target_size)
        error('wef:shapeMismatch', 'Non-scalar inputs must have identical sizes.');
      endif
    endif
  endfor
  Hs = Hs + zeros(target_size); Tm = Tm + zeros(target_size);
  d = d + zeros(target_size); lat = lat + zeros(target_size);
  dens = dens + zeros(target_size); dir_wave = dir_wave + zeros(target_size);
  dir_coast = dir_coast + zeros(target_size);
  inputs = {Hs, Tm, d, lat, dens, dir_wave, dir_coast};
  for j = 1:numel(inputs)
    if any(!isfinite(inputs{j}(:)))
      error('wef:invalidInput', 'All inputs must contain only finite values.');
    endif
  endfor
  if any(Hs(:) < 0), error('wef:invalidInput', 'Hs must be non-negative.'); endif
  if any(Tm(:) <= 0), error('wef:invalidInput', 'Tm must be positive.'); endif
  if any(d(:) <= 0), error('wef:invalidInput', 'd must be positive.'); endif
  if any(dens(:) <= 0), error('wef:invalidInput', 'dens must be positive.'); endif
  if any(abs(lat(:)) > 90), error('wef:invalidInput', 'Latitude must be between -90 and 90 degrees.'); endif

  % This function computes the wave energy flux (WEF) vector of gravity waves at the air–water
  % interface using Linear (Airy) Wave Theory. Based on the general case of "intermediate waters", its
  % solutions automatically converge to the "deep" and "shallow" water limits where appropriate.
  % The coastal components of the WEF vector are computed via vector projection. All outputs are given
  % in units of kJ/(m*s), equivalent to kW/m. Further details can be found in the full documentation
  % (link below).
  %
  % USAGE:
  %   [P, Px, Py, Pper, Ppar] = wef(Hs, Tm, d, lat, dens, dir_wave, dir_coast)
  %
  % INPUTS:
  %   1.        Hs: Significant wave height [m].
  %   2.        Tm: Mean wave period [s] (in the spectral sense).
  %   3.         d: Local depth [m].
  %   4.       lat: Latitude [degrees] (positive if north, negative if south).
  %   5.      dens: Water density [kg/m^3].
  %   6.  dir_wave: Direction *to which* the wave propagates [degrees from N, clockwise].
  %   7. dir_coast: Direction *to which* the coast faces [degrees from N, clockwise].
  %
  % OUTPUTS:
  %   1.    P: Magnitude of vector WEF [kW/m].
  %   2.   Px: Zonal (east-west) component of WEF [kW/m]
  %            (positive if towards east, negative if towards west).
  %   3.   Py: Meridional (north-south) component of WEF [kW/m]
  %            (positive if towards north, negative if towards south).
  %   4. Pper: Component of WEF perpendicular to the coast [kW/m]
  %            (positive if towards the coast, negative if away from the coast).
  %   5. Ppar: Component of WEF parallel to the coast [kW/m]
  %            (positive if to the right of an observer standing at the beach facing the ocean,
  %             negative if to the left of an observer standing at the beach facing the ocean).
  %
  % VERSION:
  %   v1.0.0, 2025-07-11.
  %   This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
  %
  % CITATION:
  %   <https://doi.org/10.21105/joss.XXXXX>.
  %
  % LICENSE:
  %   This code is released under the MIT License. See `LICENSE.txt` file.
  %
  % SEE ALSO:
  %   Full documentation at <https://github.com/thallesaaa/wef>.
  %
  % AUTHOR:
  %   Thalles A. A. Araújo (<thalles.araujo@alumni.usp.br>)

  % Defining required physical constants:
  tau     = 2*pi;           % Circle constant, approximately 6.28.
  gconst  = 6.6743015e-11;  % Gravitational constant in SI.
  emass   = 5.9736e24;      % Earth's mass in kg.
  eradius = 6.371e6;        % Earth's radius in m.
  omega   = tau/86164.0905; % Earth's angular speed in rad/s.

  % Conversion of latitude from degrees to radians:
  lat = tau.*lat./360;

  % Effective gravity (considers centripetal force due to Earth's rotation):
  g = gconst*emass/eradius^2 - (omega^2)*eradius*cos(lat)^2;

  % Conversion of dir_wave and dir_coast due to the trigonometric convention:
  dir_wave_converted  = 90 - dir_wave;
  dir_coast_converted = 90 - dir_coast;
  % This angle conversion is needed because an azimuth angle has its zero on north and grows
  % clockwise whereas a conventional angle in the trigonometric circle has its zero on the right
  % ("east") and grows anticlockwise.

  % Vectorial wave azimuth (describe direction *to which* wave is propagating):
  dx_wave = cos(dir_wave_converted.*tau./360);
  dy_wave = sin(dir_wave_converted.*tau./360);

  % Vectorial coast azimuth (describe direction *to which* the coast is facing):
  dx_coast = cos(dir_coast_converted.*tau./360);
  dy_coast = sin(dir_coast_converted.*tau./360);

  % Calculating the wavelength (L) via iteration of the dispersion relation:
  Ldeep = g.*Tm.^2./tau; % Initial value for L (its deep water value).
  L1 = Ldeep;
  L2 = Ldeep .* tanh(tau.*d./L1);

  % All of the other iterations, until L differs to its real value by 1 mm:
  tolerance = 1e-3; % Tolerance of 1 mm.
  converged = false(size(L1));
  for iteration = 1:1000
    if all(converged(:)), break; endif
    L1(!converged) = L2(!converged);
    L2(!converged) = Ldeep(!converged) .* ...
                     tanh(tau.*d(!converged)./L1(!converged));
    converged = converged | abs(L1 - L2) <= tolerance;
  endfor
  converged = converged | abs(L1 - L2) <= tolerance;
  if !all(converged(:))
    error('wef:noConvergence', 'Wavelength iteration did not converge.');
  end
  L = L2; % Final value for the wavelength (L).

  % Calculating the wavenumber:
  K = tau./L;     % Magnitude of the wavenumber vector.
  k = K.*dx_wave; % Zonal (east-west) component of the wavenumber vector.
  l = K.*dy_wave; % Meridional (north-south) component of the wavenumber vector.

  % Calculating the wave energy density:
  E = dens.*g.*Hs.^2 ./ 16;

  % Group speed and directional components of energy flux.
  twoKd = 2.*K.*d;
  ratio = zeros(size(twoKd));
  moderate = twoKd < 50;
  ratio(moderate) = twoKd(moderate)./sinh(twoKd(moderate));
  group_factor = 0.5 .* (1 + ratio);
  Cg = group_factor .* (tau./Tm./K);
  Px = E.*Cg.*dx_wave;
  Py = E.*Cg.*dy_wave;

  % Conversion to kJ/(m*s) = kW/m:
  Px = Px./1000; % Zonal (east-west) component of the WEF vector.
  Py = Py./1000; % Meridional (north-south) component of the WEF vector.

  % Magnitude of the vector Wave Energy Flux (WEF):
  P = sqrt(Px.^2 + Py.^2);

  % Coast-normal and alongshore components in kW/m.
  Pper = - (Px.*dx_coast + Py.*dy_coast);
  Ppar = + (Px.*dy_coast - Py.*dx_coast);

end
