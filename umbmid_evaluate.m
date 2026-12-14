% Evaluate MERIT beamformers on UM-BMID with ground-truth tumour positions.
%
% For every scan in the chosen generation the image is reconstructed with
% each beamformer. For tumour scans the following are recorded:
%   loc_err_mm  distance between image peak and true tumour centre
%   hit         peak within (tumour radius + 5 mm) of the true centre
%   scr_gt_dB   10*log10( max(image in tumour disc) / max(image outside
%               tumour disc + 10 mm margin) ); uses the TRUE tumour
%               region, unlike merit.metric.SCR which assumes the peak is
%               the tumour
% For healthy scans the peak value is stored so that detection (ROC) can
% be studied later with a common normalisation.
%
% Results: results/umbmid_<gen>_<ref>_per_scan.csv and ..._summary.csv
%
% Data: T. Reimer, J. Krenkevich, S. Pistorius, EuCAP 2020,
%       doi:10.23919/EuCAP48036.2020.9135659 (UM-BMID, Apache-2.0 code).

gen = 'three';
ref = 'adi';            % 'adi' (adipose reference) or 'emp' (empty chamber)
% subtract_fib = true: tumour scans only, minus their fibroglandular
% reference scan (fib_ref_id). Upper bound on clutter removal, NOT a
% realistic clinical pre-processing. Can be set before running the script.
if ~exist('subtract_fib', 'var'), subtract_fib = false; end
geometry = {};          % documented UM-BMID defaults (see umbmid.scan);
                        % a start-angle/eps calibration did not improve a
                        % held-out half, so none is applied
roi_radius = 8e-2;      % imaging region radius (m)
resolution = 2e-3;      % pixel size (m)

methods = {
  'DAS',        merit.beamformer.DAS
  'DMAS',       merit.beamformer.DMAS
  'CDAS',       merit.beamformer.CDAS
  'pDAS_p2',    merit.beamformer.pDAS(2)
  'pDAS_p3',    merit.beamformer.pDAS(3)
  'PCF_DAS',    merit.beamformer.PCF_DAS(1)
  'CF_DMAS',    merit.beamformer.CF_DMAS
};
nM = size(methods, 1);

data = umbmid.load(gen, 'ref', ref, 'download', true);
md = data.md;
if subtract_fib
  scan_list = find(md.has_tumour & ismember(md.fib_ref_id, md.id)).';
else
  scan_list = 1:height(md);
end
nScans = numel(scan_list);
[points, axes_] = merit.domain.hemisphere(roi_radius, 'resolution', resolution, 'no_z', true);

rows = cell(nScans*nM, 1); r = 0;
t_all = tic;
for k = scan_list
  sc = umbmid.scan(data, k, geometry{:});
  if subtract_fib
    sr = umbmid.scan(data, find(md.id == md.fib_ref_id(k), 1), geometry{:});
    sc.signals = sc.signals - sr.signals;
  end
  for m = 1:nM
    t = tic;
    img = abs(merit.beamform(sc.signals, sc.frequencies, points, sc.delays, methods{m, 2}));
    dt = toc(t);
    peak_val = max(img);
    img = img./peak_val;
    [~, mx] = max(img);
    peak = points(mx, :);
    if md.has_tumour(k)
      c = sc.tumour(1:2); rad = sc.tumour(3);
      dist = vecnorm(points - c, 2, 2);
      loc_err = 1e3*norm(peak - c);
      hit = loc_err <= 1e3*rad + 5;
      scr_gt = 10*log10(max(img(dist <= rad))/max(img(dist > rad + 10e-3)));
    else
      loc_err = NaN; hit = NaN; scr_gt = NaN;
    end
    r = r + 1;
    rows{r} = {k, md.id(k), md.phant_id{k}, md.has_tumour(k), 1e3*md.tum_r_m(k), ...
      methods{m, 1}, 1e3*peak(1), 1e3*peak(2), loc_err, hit, scr_gt, peak_val, dt};
  end
  if mod(r/nM, 20) == 0, fprintf('%d/%d scans (%.0f s)\n', r/nM, nScans, toc(t_all)); end
end

per_scan = cell2table(vertcat(rows{:}), 'VariableNames', {'row', 'id', 'phant_id', ...
  'has_tumour', 'tum_r_mm', 'method', 'peak_x_mm', 'peak_y_mm', 'loc_err_mm', 'hit', ...
  'scr_gt_dB', 'peak_value', 'time_s'});

tum = per_scan(per_scan.has_tumour == 1, :);
summary = table();
for m = 1:nM
  s = tum(strcmp(tum.method, methods{m, 1}), :);
  summary = [summary; table(methods(m, 1), height(s), median(s.loc_err_mm), ...
    mean(s.loc_err_mm), 100*mean(s.hit), median(s.scr_gt_dB), mean(s.scr_gt_dB), ...
    mean(per_scan.time_s(strcmp(per_scan.method, methods{m, 1}))), ...
    'VariableNames', {'method', 'n_tumour', 'loc_err_median_mm', 'loc_err_mean_mm', ...
    'hit_rate_pct', 'scr_gt_median_dB', 'scr_gt_mean_dB', 'time_mean_s'})]; %#ok<AGROW>
end
disp(summary);

if ~isfolder('results'), mkdir('results'); end
tag = sprintf('umbmid_%s_%s', gen, ref);
if subtract_fib, tag = [tag, '_fib']; end
writetable(per_scan, fullfile('results', [tag, '_per_scan.csv']));
writetable(summary, fullfile('results', [tag, '_summary.csv']));
fprintf('Saved results/%s_*.csv\n', tag);
