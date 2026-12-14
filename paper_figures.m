% Regenerates the MATLAB figures of the accompanying article
% (English labels, equal aspect ratio).
% Output: results/figures/*.pdf (vector) and *.png
%
%   fig_brigid_B0P3       all beamformers on BRIGID example (B0, position 3)
%   fig_umbmid_raw        UM-BMID gen-three, adipose-referenced scans
%   fig_umbmid_isolated   same scans, tumour-isolated (scan - fib_ref)
%   fig_umbmid_error      localisation-error box plots (needs evaluation CSVs)
%
% Run parts selectively by setting `parts` before calling the script.

if ~exist('parts', 'var'), parts = {'brigid', 'umbmid', 'error'}; end
out = fullfile('results', 'figures');
if ~isfolder(out), mkdir(out); end
set(groot, 'defaultAxesFontName', 'Times New Roman', 'defaultTextFontName', 'Times New Roman');

%% 1) BRIGID example, B0 position 3, all beamformers
if any(strcmp(parts, 'brigid'))
  frequencies = dlmread('example_data/frequencies.csv');
  antenna_locations = dlmread('example_data/antenna_locations.csv');
  channel_names = dlmread('example_data/channel_names.csv');
  [scan1, scan2] = load_example_scan("B0", 3);
  signals = scan1 - scan2;
  [points, axes_] = merit.domain.hemisphere(7e-2, 'resolution', 2.5e-3);
  delays = merit.get_delay(channel_names, antenna_locations, 'relative_permittivity', 8);
  M = {
    'DAS',         merit.beamformer.DAS
    'DMAS',        merit.beamformer.DMAS
    'CDAS',        merit.beamformer.CDAS
    'pDAS (p=2)',  merit.beamformer.pDAS(2)
    'pDAS (p=3)',  merit.beamformer.pDAS(3)
    'PCF-DAS',     merit.beamformer.PCF_DAS(1)
    'CF-DMAS',     merit.beamformer.CF_DMAS
    'MV',          merit.beamformer.MV('loading', 0.05)
    'ESMV',        merit.beamformer.MV('loading', 0.05, 'subspace', 0.9)
  };
  f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 17]);
  tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
  for m = 1:size(M, 1)
    img = abs(merit.beamform(signals, frequencies, points, delays, M{m, 2}));
    img = img./max(img);
    sl = merit.domain.get_slice(img, points, axes_, 'z', 35e-3);
    nexttile;
    h = imagesc(1e3*axes_{1}, 1e3*axes_{2}, sl.');
    set(h, 'AlphaData', ~isnan(sl.'));
    axis xy equal tight; caxis([0 1]); colormap(gca, jet);
    set(gca, 'Color', 'k', 'FontSize', 8);
    % Sub-figure label below each tile (centred), under the x-axis label on the bottom row.
    lab = sprintf('(%c) %s', 'a' + m - 1, M{m, 1});
    if m > 6, xlabel({'x (mm)', lab}, 'FontSize', 9); else, xlabel(lab, 'FontSize', 9); end
    if mod(m, 3) == 1, ylabel('y (mm)'); end
    fprintf('BRIGID %s done\n', M{m, 1});
  end
  cb = colorbar; cb.Layout.Tile = 'east';
  save_fig(f, out, 'fig_brigid_B0P3');
end

%% 2) UM-BMID images: 4 tumour scans x 7 methods, raw and tumour-isolated
if any(strcmp(parts, 'umbmid')) || any(strcmp(parts, 'umbmid_cached'))
  M = {
    'DAS',      merit.beamformer.DAS
    'DMAS',     merit.beamformer.DMAS
    'CDAS',     merit.beamformer.CDAS
    'pDAS p=2', merit.beamformer.pDAS(2)
    'pDAS p=3', merit.beamformer.pDAS(3)
    'PCF-DAS',  merit.beamformer.PCF_DAS(1)
    'CF-DMAS',  merit.beamformer.CF_DMAS
  };
  nM = size(M, 1); n_show = 4; res = 1e-3;
  data = umbmid.load('three');
  md = data.md;
  cache = fullfile('results', 'umbmid_images.mat');
  if any(strcmp(parts, 'umbmid_cached')) && isfile(cache)
    load(cache, 'imgs', 'info', 'sel', 'ax1', 'ax2');
  else
  tum = find(md.has_tumour & ismember(md.fib_ref_id, md.id));
  sel = tum(round(linspace(1, numel(tum), n_show)));   % evenly spaced, not chosen on results
  [points, axes_] = merit.domain.hemisphere(8e-2, 'resolution', res, 'no_z', true);
  ax1 = axes_{1}; ax2 = axes_{2};
  ix = round((points(:, 1) - ax1(1))/res) + 1;
  iy = round((points(:, 2) - ax2(1))/res) + 1;
  to_grid = @(v) accumarray([iy, ix], v, [numel(ax2), numel(ax1)], [], NaN);

  imgs = cell(nM, 2, n_show); info = cell(n_show, 1);
  for s = 1:n_show
    k = sel(s); r = find(md.id == md.fib_ref_id(k), 1);
    sc = umbmid.scan(data, k); sr = umbmid.scan(data, r);
    sig = {sc.signals, sc.signals - sr.signals};
    info{s} = sc;
    for m = 1:nM
      for row = 1:2
        v = abs(merit.beamform(sig{row}, sc.frequencies, points, sc.delays, M{m, 2}));
        imgs{m, row, s} = to_grid(v./max(v));
      end
    end
    fprintf('UM-BMID scan %d/%d done\n', s, n_show);
  end
  save(cache, 'imgs', 'info', 'sel', 'ax1', 'ax2', 'M');
  end

  names = {'fig_umbmid_raw', 'fig_umbmid_isolated'};
  for row = 1:2
    f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 18 11]);
    tl = tiledlayout(n_show, nM, 'TileSpacing', 'tight', 'Padding', 'compact');
    for s = 1:n_show
      for m = 1:nM
        nexttile;
        draw(imgs{m, row, s}, ax1, ax2, info{s});
        if s == 1, title(M{m, 1}, 'FontSize', 8, 'FontWeight', 'normal'); end
        if m == 1
          ylabel({sprintf('ID %d, r=%.1f mm', md.id(sel(s)), 1e3*info{s}.tumour(3)), 'y (cm)'}, 'FontSize', 7);
        else
          set(gca, 'YTickLabel', []);
        end
        if s == n_show, xlabel('x (cm)', 'FontSize', 7); else, set(gca, 'XTickLabel', []); end
      end
    end
    cb = colorbar; cb.Layout.Tile = 'east';
    save_fig(f, out, names{row});
  end
end

%% 0) Measurement geometry illustration (BRIGID 3-D array, UM-BMID ring)
if any(strcmp(parts, 'geometry'))
  f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 7.5]);
  tl = tiledlayout(1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

  % (a) BRIGID: antenna positions on hemispherical radome
  nexttile;
  A = 1e3*dlmread('example_data/antenna_locations.csv');
  [u, v] = meshgrid(linspace(0, 2*pi, 60), linspace(0, pi/2, 20));
  R = 70;
  surf(R*cos(u).*sin(v), R*sin(u).*sin(v), R*cos(v), 'FaceColor', [0.85 0.88 0.95], ...
    'FaceAlpha', 0.35, 'EdgeColor', [0.7 0.7 0.8], 'EdgeAlpha', 0.3); hold on;
  scatter3(A(:, 1), A(:, 2), A(:, 3), 22, [0.8 0.1 0.1], 'filled', 'MarkerEdgeColor', 'k');
  axis equal; grid on; view(35, 22);
  xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
  set(gca, 'FontSize', 8);
  ax_a = gca; lab_a = sprintf('(a) BRIGID: %d antennas, multistatic', size(A, 1));

  % (b) UM-BMID: monostatic rotation around the phantom
  nexttile;
  data = umbmid.load('three');
  sc = umbmid.scan(data, 1);
  t = linspace(0, 2*pi, 300);
  ant = 1e2*sc.antenna_locations; a = 1e2*sc.adipose; c = 1e2*sc.tumour;
  fill(a(1) + a(3)*cos(t), a(2) + a(3)*sin(t), [0.98 0.9 0.7], 'EdgeColor', [0.6 0.45 0.1]); hold on;
  fill(c(1) + c(3)*cos(t), c(2) + c(3)*sin(t), [0.85 0.2 0.2], 'EdgeColor', 'k');
  plot(ant(:, 1), ant(:, 2), 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.15 0.3 0.6], 'MarkerEdgeColor', 'none');
  plot(ant(1, 1), ant(1, 2), 's', 'MarkerSize', 7, 'MarkerFaceColor', [0.1 0.6 0.2], 'MarkerEdgeColor', 'k');
  quiver(ant(1, 1), ant(1, 2), -0.25*ant(1, 1), -0.25*ant(1, 2), 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.8);
  r0 = norm(ant(1, :))*1.08; ang0 = atan2(ant(1, 2), ant(1, 1));
  tt = linspace(ang0, ang0 - pi/3, 40);   % clockwise rotation
  plot(r0*cos(tt), r0*sin(tt), 'k-', 'LineWidth', 0.8);
  plot(r0*cos(tt(end)), r0*sin(tt(end)), 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
  axis equal; grid on; box on;
  lim = 1.2*norm(ant(1, :)); xlim([-lim lim]); ylim([-lim lim]);
  xlabel('x (cm)'); ylabel('y (cm)');
  legend({'Adipose shell', 'Tumour', sprintf('%d antenna positions', size(ant, 1)), 'Start position'}, ...
    'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7, 'Box', 'off');
  set(gca, 'FontSize', 8);
  ax_b = gca; lab_b = '(b) UM-BMID: rotating monostatic S_{11}';

  % Sub-figure labels below each panel, centred on the axes (IEEE style).
  tl.OuterPosition = [0 0.09 1 0.91];
  drawnow;
  fp = getpixelposition(f);
  axs = {ax_a, ax_b}; labs = {lab_a, lab_b};
  for k = 1:2
    p = getpixelposition(axs{k}, true);
    xc = (p(1) + p(3)/2)/fp(3); w = 0.48;   % centred on the axes, wide enough for one line
    annotation(f, 'textbox', [min(max(xc - w/2, 0), 1 - w), 0.01, w, 0.08], 'String', labs{k}, ...
      'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
      'EdgeColor', 'none', 'FontSize', 9, 'FontName', 'Times New Roman');
  end
  save_fig(f, out, 'fig_geometry');
end

%% 3) Localisation error distribution
if any(strcmp(parts, 'error'))
  files = {fullfile('results', 'umbmid_three_adi_per_scan.csv'), ...
           fullfile('results', 'umbmid_three_adi_fib_per_scan.csv')};
  ttl = {'(a) Adipose-referenced', '(b) Tumour-isolated'};
  f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17 6.5]);
  tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
  for p = 1:2
    nexttile;
    if ~isfile(files{p}), title([ttl{p}, ' (missing)']); continue; end
    T = readtable(files{p});
    T = T(T.has_tumour == 1, :);
    order = {'DAS', 'DMAS', 'CDAS', 'pDAS_p2', 'pDAS_p3', 'PCF_DAS', 'CF_DMAS'};
    lbl = {'DAS', 'DMAS', 'CDAS', 'pDAS2', 'pDAS3', 'PCF-DAS', 'CF-DMAS'};
    g = categorical(T.method, order, lbl);
    boxplot(T.loc_err_mm, g, 'Symbol', '.', 'Colors', [0.15 0.3 0.6]);
    ylabel('Localisation error (mm)'); ylim([0 90]); grid on;
    xlabel(ttl{p}, 'FontSize', 9);   % sub-figure label below the plot, centred
    set(gca, 'FontSize', 8, 'XTickLabelRotation', 30);
  end
  save_fig(f, out, 'fig_umbmid_error');

  % Detection AUC (tumour vs healthy) from the un-normalised image peak,
  % adipose-referenced data only (healthy scans have no tumour-isolated form).
  T = readtable(files{1});
  order = {'DAS', 'DMAS', 'CDAS', 'pDAS_p2', 'pDAS_p3', 'PCF_DAS', 'CF_DMAS'};
  auc = zeros(numel(order), 1);
  for m = 1:numel(order)
    s = T(strcmp(T.method, order{m}), :);
    pt = s.peak_value(s.has_tumour == 1); ph = s.peak_value(s.has_tumour == 0);
    auc(m) = mean(mean((pt > ph.') + 0.5*(pt == ph.')));
  end
  writetable(table(order(:), auc, 'VariableNames', {'method', 'AUC'}), ...
    fullfile('results', 'umbmid_three_adi_auc.csv'));
  disp(table(order(:), auc));
end

function save_fig(f, out, name)
  % PNG at 300 dpi (IEEE minimum for colour). exportgraphics to PDF in
  % R2020b cropped the bottom of tiledlayout figures, so PDF is not used.
  exportgraphics(f, fullfile(out, [name, '.png']), 'Resolution', 300);
  close(f);
  fprintf('Saved %s\n', name);
end

function draw(I, ax1, ax2, sc)
  h = imagesc(1e2*ax1, 1e2*ax2, I);
  set(h, 'AlphaData', ~isnan(I));
  axis xy equal tight; colormap(gca, jet); caxis([0 1]);
  set(gca, 'Color', 'k', 'FontSize', 7); hold on;
  t = linspace(0, 2*pi, 200);
  a = sc.adipose;
  if ~isnan(a(3))
    plot(1e2*(a(1) + a(3)*cos(t)), 1e2*(a(2) + a(3)*sin(t)), '-', 'Color', [.75 .75 .75], 'LineWidth', 0.5);
  end
  c = sc.tumour;
  plot(1e2*(c(1) + c(3)*cos(t)), 1e2*(c(2) + c(3)*sin(t)), 'w-', 'LineWidth', 1);
  [~, mx] = max(I(:)); [py, px] = ind2sub(size(I), mx);
  plot(1e2*ax1(px), 1e2*ax2(py), 'w+', 'MarkerSize', 5, 'LineWidth', 1);
end
