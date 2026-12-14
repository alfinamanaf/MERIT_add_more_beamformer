% Paired significance tests for the UM-BMID results (tumour scans only).
% Base MATLAB only (no Statistics Toolbox). Run after umbmid_evaluate.m has
% written both per-scan files:
%   results/umbmid_three_adi_per_scan.csv      (adipose-referenced)
%   results/umbmid_three_adi_fib_per_scan.csv  (tumour-isolated, oracle)
%
% For every beamformer:
%   hit rate with 95% Wilson confidence interval;
%   exact McNemar test of the hit rate against DAS (same scenario);
%   Wilcoxon signed-rank test (normal approximation, tie-corrected) of the
%   localisation error against DAS (same scenario);
%   exact McNemar test between the two scenarios (same beamformer).
% Output: results/umbmid_stats.csv and a printed table.

files = {'adi', fullfile('results', 'umbmid_three_adi_per_scan.csv'); ...
         'fib', fullfile('results', 'umbmid_three_adi_fib_per_scan.csv')};
T = cell(1, 2);
for k = 1:2
  t = readtable(files{k, 2}, 'TextType', 'string');
  T{k} = t(t.has_tumour == 1, :);
end
methods = unique(T{1}.method, 'stable');

out = table();
for k = 1:2
  ref = T{k}(T{k}.method == "DAS", :);
  ref = sortrows(ref, 'id');
  for m = 1:numel(methods)
    r = sortrows(T{k}(T{k}.method == methods(m), :), 'id');
    assert(isequal(r.id, ref.id), 'scan ids differ between methods');
    n = height(r);
    hits = sum(r.hit);
    [lo, hi] = wilson_ci(hits, n);
    if methods(m) == "DAS"
      p_hit = NaN; p_err = NaN;
    else
      b = sum(r.hit == 1 & ref.hit == 0);
      c = sum(r.hit == 0 & ref.hit == 1);
      p_hit = mcnemar_exact(b, c);
      p_err = signrank_normal(r.loc_err_mm - ref.loc_err_mm);
    end
    other = sortrows(T{3 - k}(T{3 - k}.method == methods(m), :), 'id');
    if k == 1
      b = sum(other.hit == 1 & r.hit == 0); c = sum(other.hit == 0 & r.hit == 1);
    else
      b = sum(r.hit == 1 & other.hit == 0); c = sum(r.hit == 0 & other.hit == 1);
    end
    p_scen = mcnemar_exact(b, c);
    row = table(string(files{k, 1}), methods(m), n, 100 * hits / n, lo, hi, ...
      median(r.loc_err_mm), p_hit, p_err, p_scen, 'VariableNames', ...
      {'scenario', 'method', 'n', 'hit_pct', 'hit_ci_lo', 'hit_ci_hi', ...
       'median_err_mm', 'p_hit_vs_DAS', 'p_err_vs_DAS', 'p_hit_adi_vs_fib'});
    out = [out; row]; %#ok<AGROW>
  end
end
disp(out);
writetable(out, fullfile('results', 'umbmid_stats.csv'));

function [lo, hi] = wilson_ci(k, n)
  z = 1.959963984540054;
  p = k / n;
  d = 1 + z^2 / n;
  c = (p + z^2 / (2 * n)) / d;
  h = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d;
  lo = 100 * (c - h); hi = 100 * (c + h);
end

function p = mcnemar_exact(b, c)
  % two-sided exact binomial test of b vs c discordant pairs (p = 0.5)
  n = b + c;
  if n == 0, p = 1; return; end
  i = 0:min(b, c);
  logpmf = gammaln(n + 1) - gammaln(i + 1) - gammaln(n - i + 1) - n * log(2);
  p = min(1, 2 * sum(exp(logpmf)));
end

function p = signrank_normal(d)
  % Wilcoxon signed-rank test, normal approximation with tie correction
  d = d(abs(d) > 1e-9);
  n = numel(d);
  if n == 0, p = 1; return; end
  a = abs(d);
  [s, idx] = sort(a);
  rk = zeros(n, 1);
  i = 1;
  while i <= n                       % average ranks for ties
    j = i;
    while j < n && s(j + 1) == s(i), j = j + 1; end
    rk(idx(i:j)) = (i + j) / 2;
    i = j + 1;
  end
  W = sum(rk(d > 0));
  mu = n * (n + 1) / 4;
  [~, ~, g] = unique(a);
  t = accumarray(g, 1);
  v = n * (n + 1) * (2 * n + 1) / 24 - sum(t.^3 - t) / 48;
  z = (W - mu) / sqrt(v);
  p = erfc(abs(z) / sqrt(2));
end
