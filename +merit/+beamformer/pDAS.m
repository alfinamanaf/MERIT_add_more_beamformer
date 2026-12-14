function [process_signals] = pDAS(p)
% p-th root delay-and-sum (pDAS) beamformer.
%
%   img = merit.beamform(signals, axis_, points, delays, merit.beamformer.pDAS(2));
%
%   Each delayed channel is compressed by its p-th root while its sign
%   (time domain) or phase (frequency domain) is kept. The compressed
%   channels are summed, and the p-th power is applied to the sum to
%   restore the dimensionality before the energy is formed:
%
%     y = sign(s) .* |s|.^p,   s = sum_c sign(x_c) .* |x_c|.^(1/p)
%
%   p = 1 reduces to DAS. p = 2 behaves similarly to DMAS (it contains the
%   pairwise products) but costs O(C) instead of O(C^2). Larger p
%   suppresses incoherent clutter more strongly, at the cost of a reduced
%   dynamic range of weak targets.
%
%   Ref: M. Polichetti, F. Varray, J.-C. Bera, C. Cachard, B. Nicolas,
%   "A nonlinear beamformer based on p-th root compression - Application
%   to plane wave ultrasound imaging," Appl. Sci., vol. 8, no. 4, 599, 2018.
%
%   Assumes window x channel x points x ...
%   Added to MERIT (not part of the original toolbox).

  if nargin < 1 || isempty(p)
    p = 2;
  end
  validateattributes(p, {'numeric'}, {'scalar', 'real', '>=', 1});

  function [energies] = process_(dsig)
    % sign() returns x./|x| for complex input, so phase is kept.
    compressed = sign(dsig).*abs(dsig).^(1/p);
    s = sum(compressed, 2);
    s = sign(s).*abs(s).^p;
    energies = shiftdim(sum(s.^2, 1), 2);
  end
  process_signals = @process_;
end
