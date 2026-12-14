% Show reconstructed UM-BMID images for every beamformer, one figure
% (window) per method, with the true tumour outline overlaid.
%
% Row 1: adipose-referenced scan as stored in UM-BMID ('adi').
% Row 2: tumour-isolated signal, scan minus its fibroglandular reference
%        scan (fib_ref_id): an upper bound that removes the clutter the
%        imaging step cannot, NOT a realistic clinical pre-processing.
%
% Scans are chosen evenly over the tumour scans (not selected on results).
% Output: results/images/umbmid_<method>.png and umbmid_overview.png

gen = 'three';
n_show = 4;
roi_radius = 8e-2; resolution = 1e-3;

methods = {
  'DAS',      merit.beamformer.DAS
  'DMAS',     merit.beamformer.DMAS
  'CDAS',     merit.beamformer.CDAS
  'pDAS p=2', merit.beamformer.pDAS(2)
  'pDAS p=3', merit.beamformer.pDAS(3)
  'PCF-DAS',  merit.beamformer.PCF_DAS(1)
  'CF-DMAS',  merit.beamformer.CF_DMAS
};
nM = size(methods, 1);

data = umbmid.load(gen);
md = data.md;
tum = find(md.has_tumour & ismember(md.fib_ref_id, md.id));
sel = tum(round(linspace(1, numel(tum), n_show)));

[points, axes_] = merit.domain.hemisphere(roi_radius, 'resolution', resolution, 'no_z', true);
ax1 = axes_{1}; ax2 = axes_{2};
ix = round((points(:, 1) - ax1(1))/resolution) + 1;
iy = round((points(:, 2) - ax2(1))/resolution) + 1;
to_grid = @(v) accumarray([iy, ix], v, [numel(ax2), numel(ax1)], [], NaN);

% Reconstruct all images: imgs{m, row, s}
imgs = cell(nM, 2, n_show); info = cell(n_show, 1);
for s = 1:n_show
  k = sel(s); r = find(md.id == md.fib_ref_id(k), 1);
  sc = umbmid.scan(data, k); sr = umbmid.scan(data, r);
  sig = {sc.signals, sc.signals - sr.signals};
  info{s} = sc;
  for m = 1:nM
    for row = 1:2
      v = abs(merit.beamform(sig{row}, sc.frequencies, points, sc.delays, methods{m, 2}));
      imgs{m, row, s} = to_grid(v./max(v));
    end
  end
  fprintf('scan %d/%d done\n', s, n_show);
end

out = fullfile('results', 'images');
if ~isfolder(out), mkdir(out); end
row_names = {'Ref. adiposa', 'Tumor terisolasi'};

% One window per method
for m = 1:nM
  f = figure('Visible', 'off', 'Position', [0 0 1500 760], 'Name', methods{m, 1});
  for row = 1:2
    for s = 1:n_show
      subplot(2, n_show, (row-1)*n_show + s);
      draw(imgs{m, row, s}, ax1, ax2, info{s});
      if row == 1
        title(sprintf('ID %d (%s), r_{tum}=%.1f mm', md.id(sel(s)), md.phant_id{sel(s)}, ...
          1e3*info{s}.tumour(3)), 'FontSize', 9);
      end
      if s == 1, ylabel({row_names{row}, 'y (cm)'}); end
    end
  end
  sgtitle(sprintf('%s  -  UM-BMID gen-%s (putih: tumor sebenarnya, abu: adiposa)', ...
    methods{m, 1}, gen));
  name = lower(regexprep(methods{m, 1}, '[^A-Za-z0-9]', ''));
  exportgraphics(f, fullfile(out, ['umbmid_', name, '.png']), 'Resolution', 110);
  close(f);
end

% Overview: first selected scan, all methods side by side
f = figure('Visible', 'off', 'Position', [0 0 1900 600]);
for row = 1:2
  for m = 1:nM
    subplot(2, nM, (row-1)*nM + m);
    draw(imgs{m, row, 1}, ax1, ax2, info{1});
    if row == 1, title(methods{m, 1}); end
    if m == 1, ylabel({row_names{row}, 'y (cm)'}); end
  end
end
sgtitle(sprintf('Semua metode, scan ID %d (%s)', md.id(sel(1)), md.phant_id{sel(1)}));
exportgraphics(f, fullfile(out, 'umbmid_overview.png'), 'Resolution', 110);
close(f);
fprintf('Saved images to %s\n', out);

function draw(I, ax1, ax2, sc)
  h = imagesc(1e2*ax1, 1e2*ax2, I);
  set(h, 'AlphaData', ~isnan(I));
  axis xy equal tight; colormap(gca, jet); caxis([0 1]);
  set(gca, 'Color', 'k', 'FontSize', 8); hold on;
  t = linspace(0, 2*pi, 200);
  a = sc.adipose;
  if ~isnan(a(3))
    plot(1e2*(a(1) + a(3)*cos(t)), 1e2*(a(2) + a(3)*sin(t)), '-', 'Color', [.7 .7 .7]);
  end
  c = sc.tumour;
  plot(1e2*(c(1) + c(3)*cos(t)), 1e2*(c(2) + c(3)*sin(t)), 'w-', 'LineWidth', 1.5);
  [~, mx] = max(I(:)); [py, px] = ind2sub(size(I), mx);
  plot(1e2*ax1(px), 1e2*ax2(py), 'w+', 'MarkerSize', 8, 'LineWidth', 1.2);
  xlabel('x (cm)');
end
