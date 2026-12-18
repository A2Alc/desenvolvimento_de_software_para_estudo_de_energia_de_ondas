% Authors: Thalles A. A. Araújo (<https://orcid.org/0000-0002-6204-6886>), Andriee Alcazar (<https://orcid.org/0009-0003-1502-4945>) and Breylla Campos Carvalho (<https://orcid.org/0001-5131-6177>)
% Contacts: <thalles.araujo@alumni.usp.br> <a.alcazar@unifesp.br>
% Version: v1.0.0
% If you use this code, please cite the article <https://joss.theoj.org/papers/10.21105/joss.01234>.
% Feel free to send suggestions for improvement to <thalles.araujo@alumni.usp.br> and <a.alcazar@unifesp.br>.
% Implementations of this code in Julia, Python, and Octave are available at the repository


% Santos-region Copernicus Marine wave reanalysis example for 2016.
addpath(fileparts(mfilename('fullpath')));

data_file = 'C:\Users\andri\Downloads\ondas_santos_2016.csv';
% Load the downloaded 2016 wave data for the Santos region.
fid = fopen(data_file, 'r');
if fid < 0, error('Cannot open CSV file: %s', data_file); endif
header = strsplit(strtrim(fgetl(fid)), ',');
idx_time = find(strcmp(header, 'time'));
idx_lat = find(strcmp(header, 'latitude'));
idx_lon = find(strcmp(header, 'longitude'));
idx_dir = find(strcmp(header, 'VMDR'));
idx_period = find(strcmp(header, 'VTM10'));
idx_hs = find(strcmp(header, 'VHM0'));

times = {};
Hs = []; Tm = []; direction_from = [];
latitude = -24.0; longitude = -46.400005;
while true
  line = fgetl(fid);
  if !ischar(line), break; endif
  fields = strsplit(strtrim(line), ',');
  if numel(fields) < numel(header), continue; endif
  needed = [idx_lat, idx_lon, idx_dir, idx_period, idx_hs];
  if any(cellfun(@isempty, fields(needed))), continue; endif
  lat = str2double(fields{idx_lat}); lon = str2double(fields{idx_lon});
  % Select one grid cell so the records form a time series at one location.
  if lat != latitude || abs(lon - longitude) > 1e-5, continue; endif
  times{end+1} = fields{idx_time};
  direction_from(end+1) = str2double(fields{idx_dir});
  Tm(end+1) = str2double(fields{idx_period});
  Hs(end+1) = str2double(fields{idx_hs});
endwhile
fclose(fid);
if isempty(Hs), error('No complete records found for the selected grid cell.'); endif

% VMDR is FROM; wef expects propagation TO.
% Rows with missing wave parameters are skipped above.
dir_wave = mod(direction_from + 180.0, 360.0);
% Illustrative local settings; replace with site-specific values for interpretation.
% Update depth and coastline orientation for a specific coastal site.
[P, Px, Py, Pper, Ppar] = wef(Hs, Tm, 100.0, latitude, 1025.0, dir_wave, 166.0);
fprintf('Complete records: %d\n', numel(Hs));
% Print the first and maximum flux values as a compact check of the results.
fprintf('Grid cell: %.6f°, %.6f°\n', latitude, longitude);
fprintf('First record: %s; last record: %s\n', times{1}, times{end});
names = {'P', 'Px', 'Py', 'Pper', 'Ppar'};
outputs = {P, Px, Py, Pper, Ppar};
for k = 1:numel(outputs)
  fprintf('%s: first=%.3f, maximum=%.3f kW/m\n', names{k}, outputs{k}(1), max(outputs{k}));
endfor
