function [process_signals] = PCF_DAS(gamma)
% Phasor-coherence-factor weighted delay-and-sum (PCF-DAS) beamformer.
%
%   img = merit.beamform(signals, axis_, points, delays, merit.beamformer.PCF_DAS(1));
%
%   For every sample (time sample or frequency bin) w, the coherence of the
%   C channel phasors is measured independently of their amplitudes:
%
%     PCF_w = |sum_c x_c| / sum_c |x_c|,   0 <= PCF_w <= 1
%
%   and averaged over the window. The DAS energy is weighted by PCF^gamma.
%   Because the weight ignores channel amplitudes, a few strong channels
%   (e.g. antennas close to a strong reflector such as bark or skin) cannot
%   dominate it, which is the main weakness of the amplitude-based CF.
%   gamma = 0 reduces to DAS; larger gamma gives stronger suppression.
%
%   Related: J. Camacho, M. Parrilla, C. Fritsch, "Phase coherence imaging,"
%   IEEE Trans. Ultrason. Ferroelectr. Freq. Control, vol. 56, no. 5,
%   pp. 958-974, 2009 (which uses the circular spread of the phases; the
%   form above is the resultant-length version of the same idea).
%
%   Assumes window x channel x points x ...
%   Added to MERIT (not part of the original toolbox).

  if nargin < 1 || isempty(gamma)
    gamma = 1;
  end
  validateattributes(gamma, {'numeric'}, {'scalar', 'real', '>=', 0});

  function [energies] = process_(dsig)
    dsig(isnan(dsig)) = 0;
    s = sum(dsig, 2);
    den = sum(abs(dsig), 2);
    pcf = abs(s)./den;
    pcf(den == 0) = 0;
    pcf = mean(pcf, 1);
    energies = shiftdim(sum(s.^2, 1).*pcf.^gamma, 2);
  end
  process_signals = @process_;
end
