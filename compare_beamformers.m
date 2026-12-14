% Compare the original MERIT beamformers (DAS, DMAS, CDAS) with the added
% ones (pDAS, PCF-DAS, CF-DMAS, MV, ESMV) on the example breast-phantom data.
% Written with 'Name', value syntax so it runs on MATLAB R2020b.
%
% Outputs (folder results/):
%   compare_<phantom>_P<n>.png   image slices of all beamformers
%   compare_<phantom>_P<n>.csv   SCR, SMR, FWHM and run time

phantom = "B0";      % {'B0','B10E','B15E','B20E','B30E'}
position = 3;        % 1..22
z_slice = 35e-3;     % slice height for display (m)
eps_r = 8;           % assumed relative permittivity

frequencies = dlmread('example_data/frequencies.csv');
antenna_locations = dlmread('example_data/antenna_locations.csv');
channel_names = dlmread('example_data/channel_names.csv');
[scan1, scan2] = load_example_scan(phantom, position);
signals = scan1 - scan2;   % rotation subtraction

[points, axes_] = merit.domain.hemisphere(7e-2, 'resolution', 2.5e-3);
delays = merit.get_delay(channel_names, antenna_locations, ...
  'relative_permittivity', eps_r);

methods = {
  'DAS',          merit.beamformer.DAS
  'DMAS',         merit.beamformer.DMAS
  'CDAS',         merit.beamformer.CDAS
  'pDAS (p=2)',   merit.beamformer.pDAS(2)
  'pDAS (p=3)',   merit.beamformer.pDAS(3)
  'PCF-DAS',      merit.beamformer.PCF_DAS(1)
  'CF-DMAS',      merit.beamformer.CF_DMAS
  'MV',           merit.beamformer.MV('loading', 0.05)
  'ESMV',         merit.beamformer.MV('loading', 0.05, 'subspace', 0.9)
};
nM = size(methods, 1);

imgs = zeros(size(points, 1), nM);
run_time = zeros(nM, 1);
for m = 1:nM
  fprintf('%-12s ... ', methods{m, 1});
  t = tic;
  imgs(:, m) = abs(merit.beamform(signals, frequencies, points, delays, methods{m, 2}));
  run_time(m) = toc(t);
  fprintf('%.1f s\n', run_time(m));
end

%% Metrics (peak taken as the target; images normalised to their maxima)
SCR_dB = zeros(nM, 1); SMR_dB = zeros(nM, 1); FWHM_mm = zeros(nM, 1);
peak_xyz_mm = zeros(nM, 3);
for m = 1:nM
  img = imgs(:, m)./max(imgs(:, m));
  [~, mx] = max(img);
  peak_xyz_mm(m, :) = 1e3*points(mx, :);
  % Axes are passed so that FWHM (and the target region) is in metres.
  SCR_dB(m) = merit.metric.SCR(img, points, axes_{:});
  SMR_dB(m) = merit.metric.SMR(img, points, axes_{:});
  [fx, fy, fz] = merit.metric.FWHM(img, points, axes_{:});
  FWHM_mm(m) = 1e3*mean([fx, fy, fz]);
end
Method = methods(:, 1);
results = table(Method, SCR_dB, SMR_dB, FWHM_mm, ...
  peak_xyz_mm(:, 1), peak_xyz_mm(:, 2), peak_xyz_mm(:, 3), run_time, ...
  'VariableNames', {'Method', 'SCR_dB', 'SMR_dB', 'FWHM_mm', ...
  'peak_x_mm', 'peak_y_mm', 'peak_z_mm', 'time_s'});
disp(results);

if ~isfolder('results'), mkdir('results'); end
tag = sprintf('%s_P%d', phantom, position);
writetable(results, fullfile('results', ['compare_', tag, '.csv']));

%% Slices
fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 900]);
cols = ceil(nM/3);
for m = 1:nM
  img = imgs(:, m)./max(imgs(:, m));
  sl = merit.domain.get_slice(img, points, axes_, 'z', z_slice);
  subplot(3, cols, m);
  imagesc(1e3*axes_{1}, 1e3*axes_{2}, sl.');
  axis image; set(gca, 'YDir', 'normal'); caxis([0, 1]); colormap(jet);
  title(sprintf('%s  (SCR %.1f dB)', methods{m, 1}, SCR_dB(m)));
  xlabel('x (mm)'); ylabel('y (mm)');
end
sgtitle(sprintf('%s, position %d, z = %g mm, \\epsilon_r = %g', ...
  phantom, position, 1e3*z_slice, eps_r));
saveas(fig, fullfile('results', ['compare_', tag, '.png']));
close(fig);
