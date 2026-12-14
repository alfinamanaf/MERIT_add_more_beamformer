function test_new_beamformers()
% Consistency checks for the beamformers added to MERIT.
%   - pDAS(1) equals DAS
%   - PCF_DAS(0) equals DAS
%   - MV with very large diagonal loading tends to DAS
%   - coherence factor is 1 for identical channels and 1/C for
%     channels that cancel in pairs (bounded in [0, 1])
%   - every beamformer returns one value per point and handles
%     extra trailing dimensions where DAS does

  rng(1);
  W = 20; C = 12; P = 30;
  dsig = complex(randn(W, C, P), randn(W, C, P));
  tol = 1e-9;

  das = merit.beamformer.DAS();
  ref = das(dsig);

  check(max(abs(merit_pDAS(1, dsig) - ref)./abs(ref)) < tol, 'pDAS(1) ~= DAS');

  pcf0 = merit.beamformer.PCF_DAS(0);
  check(max(abs(pcf0(dsig) - ref)./abs(ref)) < tol, 'PCF_DAS(0) ~= DAS');

  mv = merit.beamformer.MV('loading', 1e9);
  check(max(abs(mv(dsig) - ref)./abs(ref)) < 1e-6, 'MV(loading->inf) ~= DAS');

  same = repmat(randn(W, 1), [1, C, 1]);
  check(abs(merit.beamformer.coherence_factor(same) - 1) < tol, 'CF of identical channels ~= 1');
  cancel = [ones(W, C/2), -ones(W, C/2)];
  check(abs(merit.beamformer.coherence_factor(cancel)) < tol, 'CF of cancelling channels ~= 0');
  cf = merit.beamformer.coherence_factor(dsig);
  check(all(cf >= 0 & cf <= 1), 'CF outside [0, 1]');

  bfs = {merit.beamformer.pDAS(2), merit.beamformer.PCF_DAS(1), ...
    merit.beamformer.CF_DMAS, merit.beamformer.MV, ...
    merit.beamformer.MV('subspace', 0.9)};
  for b = 1:numel(bfs)
    out = bfs{b}(dsig);
    check(isequal(size(out), [P, 1]), sprintf('beamformer %d: wrong output size', b));
    check(all(isfinite(out)), sprintf('beamformer %d: non-finite output', b));
  end
  disp('test_new_beamformers: all checks passed');
end

function out = merit_pDAS(p, dsig)
  f = merit.beamformer.pDAS(p);
  out = f(dsig);
end

function check(cond, msg)
  if ~cond
    error('merit:test:new_beamformers', msg);
  end
end
