function [process_signals] = MV(options)
% Minimum-variance (Capon) and eigenspace-based minimum-variance (ESMV)
% beamformer.
%
%   img = merit.beamform(signals, axis_, points, delays, merit.beamformer.MV);
%   img = merit.beamform(..., merit.beamformer.MV('loading', 0.05));
%   img = merit.beamform(..., merit.beamformer.MV('subspace', 0.9));   % ESMV
%
%   After the signals are aligned on a focal point, the steering vector is
%   a = ones(C, 1). For every point the C x C sample covariance across the
%   window (frequency bins or time samples are used as snapshots)
%
%     R = (1/W) sum_w x_w x_w^H + delta * I,  delta = loading * trace(R)/C
%
%   gives the adaptive weights w = R^-1 a / (a^H R^-1 a), which pass the
%   focused response undistorted and minimise the power from other
%   directions. Diagonal loading is required because W can be smaller
%   than C (here 76 frequencies vs. 96 channels). As loading -> inf, MV
%   tends to DAS. The output is scaled by C so that it has the same scale
%   as merit.beamformer.DAS.
%
%   With 'subspace' < 1 the weights are projected onto the signal subspace
%   of R that holds that fraction of the eigenvalue energy (ESMV), which
%   further improves contrast and robustness to steering errors such as an
%   incorrect permittivity.
%
%   Refs: J. Capon, "High-resolution frequency-wavenumber spectrum
%   analysis," Proc. IEEE, vol. 57, no. 8, pp. 1408-1418, 1969.
%   B. M. Asl and A. Mahloojifar, "Eigenspace-based minimum variance
%   beamforming applied to medical ultrasound imaging," IEEE Trans.
%   Ultrason. Ferroelectr. Freq. Control, vol. 57, no. 11, pp. 2381-2390,
%   2010.
%
%   Assumes window x channel x points x ... ; this beamformer loops over
%   points and is markedly slower than DAS.
%
%   STATUS: EXPERIMENTAL. On the example multistatic data (frequency bins
%   used as snapshots, 76 bins < 96 channels) MV and ESMV did not focus for
%   any loading in 0.05-5: the image peak moved to the domain edge. A
%   time-domain formulation with sliding-window snapshots, or averaging
%   over frequency sub-bands, is needed before MV is used for results.
%   Added to MERIT (not part of the original toolbox).

  arguments
    options.loading (1,1) {mustBeNumeric, mustBeNonnegative} = 0.05
    options.subspace (1,1) {mustBeNumeric, mustBePositive, mustBeLessThanOrEqual(options.subspace, 1)} = 1
  end
  loading = options.loading;
  subspace = options.subspace;

  function [energies] = process_(dsig)
    sz = size(dsig);
    nWindow = sz(1);
    nChannels = sz(2);
    dsig = reshape(dsig, nWindow, nChannels, []);
    nPoints = size(dsig, 3);
    a = ones(nChannels, 1, 'like', dsig);
    I = eye(nChannels, 'like', real(dsig));
    energies = zeros(nPoints, 1, 'like', dsig);

    for p = 1:nPoints
      X = dsig(:, :, p);
      X = X(all(isfinite(X), 2), :);
      if isempty(X)
        continue
      end
      % Columns of X.' are the snapshots x_w.
      R = (X.'*conj(X))./size(X, 1);
      R = R + loading.*real(trace(R))./nChannels.*I;
      Ria = R\a;
      w = Ria./(a'*Ria);
      if subspace < 1
        [V, d] = eig((R + R')/2, 'vector');
        [d, order] = sort(real(d), 'descend');
        V = V(:, order);
        k = find(cumsum(d)./sum(d) >= subspace, 1);
        Vs = V(:, 1:k);
        w = Vs*(Vs'*w);
      end
      y = nChannels.*(X*conj(w));   % y_w = C * w^H x_w
      energies(p) = sum(y.^2);
    end

    if numel(sz) > 3
      energies = reshape(energies, [sz(3:end), 1]);
    end
  end
  process_signals = @process_;
end
