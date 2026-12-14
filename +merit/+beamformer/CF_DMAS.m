function [process_signals] = CF_DMAS()
% Coherence-factor weighted delay-multiply-and-sum (CF-DMAS) beamformer.
%
%   img = merit.beamform(signals, axis_, points, delays, merit.beamformer.CF_DMAS);
%
%   The DMAS energy at each point is multiplied by the coherence factor
%
%     CF = sum_w |sum_c x_c|^2 / ( C * sum_w sum_c |x_c|^2 ),   0 <= CF <= 1
%
%   which is 1 when all C channels are perfectly aligned and tends to 1/C
%   for incoherent clutter. Unlike merit.beamformer.CDAS, the magnitudes
%   are used, so CF stays real and bounded for complex (frequency-domain)
%   signals.
%
%   Ref: R. Mallart and M. Fink, "Adaptive focusing in scattering media
%   through sound-speed inhomogeneities: The van Cittert Zernike approach
%   and focusing criterion," J. Acoust. Soc. Am., vol. 96, no. 6,
%   pp. 3721-3732, 1994 (coherence factor); combination with DMAS as
%   commonly used in microwave and ultrasound imaging.
%
%   Assumes window x channel x points x ...
%   Added to MERIT (not part of the original toolbox).

  dmas = merit.beamformer.DMAS();

  function [energies] = process_(dsig)
    energies = dmas(dsig);
    energies = energies.*merit.beamformer.coherence_factor(dsig);
  end
  process_signals = @process_;
end
