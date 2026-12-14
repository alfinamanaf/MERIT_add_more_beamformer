function [cf] = coherence_factor(dsig)
% Coherence factor of delayed signals (window x channel x points x ...).
%
%   cf = merit.beamformer.coherence_factor(dsig) returns an array of size
%   points x ... (same layout as the beamformer outputs) with
%
%     CF = sum_w |sum_c x_c|^2 / ( C * sum_w sum_c |x_c|^2 ).
%
%   NaN samples (e.g. padding after time-domain delays) are ignored.
%   Added to MERIT (not part of the original toolbox).

  nChannels = size(dsig, 2);
  dsig(isnan(dsig)) = 0;
  num = sum(abs(sum(dsig, 2)).^2, 1);
  den = nChannels.*sum(sum(abs(dsig).^2, 1), 2);
  cf = num./den;
  cf(den == 0) = 0;
  cf = shiftdim(cf, 2);
end
