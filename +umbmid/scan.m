function [sc] = scan(data, k, options)
% Signals, antenna geometry and MERIT delay function for one UM-BMID scan.
%
%   data = umbmid.load('three');
%   sc = umbmid.scan(data, 1);
%   img = abs(merit.beamform(sc.signals, sc.frequencies, points, sc.delays, ...
%                            merit.beamformer.DAS));
%
%   Returned struct:
%     sc.signals            F x A (frequency x antenna position) monostatic S11
%     sc.frequencies        F x 1 (Hz)
%     sc.antenna_locations  A x 2 (m), phase-centre positions
%     sc.channel_names      A x 2, monostatic pairs [a a]
%     sc.relative_permittivity  effective permittivity used for the delays
%     sc.delays             MERIT delay function (includes antenna delay)
%     sc.tumour             [x y r] in m ([NaN NaN NaN] for healthy scans)
%     sc.adipose            [x y r] in m (r = NaN if shell not in table)
%     sc.md                 1-row metadata table
%
%   Options (defaults follow the UM-BMID / ORR-EPM conventions used by
%   MERIT's own UM-BMID test, +merit/+test/+from_list/+um_bmid):
%     'f_min'      lowest frequency kept (Hz), default 2e9
%     'f_step'     keep every n-th frequency, default 12
%     'eps_r'      fixed effective permittivity; default [] = estimated as
%                  the area-averaged wave speed inside the antenna circle
%                  (adipose eps 7.08, air 1). The tumour is NOT used in
%                  this estimate, so no ground truth leaks into imaging.
%     'phase_offset' antenna phase-centre offset added to ant_rad (m), or a
%                  function handle r_phase = f(ant_rad_m)
%     'ant_delay'  one-way antenna delay (s)
%     'start_angle' polar angle of the first antenna position (deg)
%     'direction'  'ccw' or 'cw' order of the 72 positions

  arguments
    data struct
    k (1,1) {mustBeInteger, mustBePositive}
    options.f_min (1,1) = 2e9
    options.f_step (1,1) {mustBeInteger, mustBePositive} = 12
    options.eps_r = []
    options.phase_offset = []
    options.ant_delay = []
    options.start_angle = []
    % 'cw' follows UM-BMID docs/scan_geometry.md and was confirmed on
    % gen-three: with tumour-only signals (scan minus its fib_ref_id scan)
    % DAS localisation error was 15 mm for 'cw' vs 32 mm for 'ccw'.
    options.direction {mustBeMember(options.direction, {'ccw', 'cw'})} = 'cw'
  end

  % Generation-specific defaults.
  switch data.gen
    case 'three'   % ORR-EPM (T. Reimer), as in MERIT's UM-BMID test
      d.phase_offset = 2.4e-2;  d.ant_delay = 0.19e-9;  d.start_angle = -130;
    case {'one', 'two'}
      % Start angles from UM-BMID docs/scan_geometry.md; phase-centre radius
      % from UM-BMID umbmid/antennas.py (Rodriguez-Herrera, M.Sc. 2016).
      % Antenna delay is not documented for these generations: 0 (unverified).
      d.phase_offset = @(r) 0.97*(r - 0.106) + 0.148;
      d.ant_delay = 0;
      if strcmp(data.gen, 'two'), d.start_angle = -130; else, d.start_angle = -102.5; end
  end
  fn = fieldnames(d);
  for f = 1:numel(fn)
    if isempty(options.(fn{f})), options.(fn{f}) = d.(fn{f}); end
  end

  md = data.md(k, :);

  %% Signals
  keep = find(data.frequencies >= options.f_min);
  keep = keep(1:options.f_step:end);
  sc.signals = reshape(data.signals(k, keep, :), numel(keep), []);
  sc.frequencies = data.frequencies(keep);

  %% Antennas
  nAnt = size(sc.signals, 2);
  if isa(options.phase_offset, 'function_handle')
    ant_r = options.phase_offset(md.ant_rad_m);
  else
    ant_r = md.ant_rad_m + options.phase_offset;
  end
  step = 2*pi/nAnt;
  if strcmp(options.direction, 'cw'), step = -step; end
  ang = deg2rad(options.start_angle) + (0:nAnt-1).'*step;
  sc.antenna_locations = ant_r*[cos(ang), sin(ang)];
  sc.channel_names = [(1:nAnt).', (1:nAnt).'];

  %% Phantom geometry and ground truth
  sc.adipose = [md.adi_x_m, md.adi_y_m, adipose_radius(md.phant_id)];
  if md.has_tumour
    sc.tumour = [md.tum_x_m, md.tum_y_m, md.tum_r_m];
  else
    sc.tumour = [NaN, NaN, NaN];
  end

  %% Effective permittivity and delays
  if isempty(options.eps_r)
    sc.relative_permittivity = effective_permittivity(ant_r, sc.adipose);
  else
    sc.relative_permittivity = options.eps_r;
  end
  base = merit.get_delay(sc.channel_names, sc.antenna_locations, ...
    'relative_permittivity', sc.relative_permittivity);
  ant_delay = options.ant_delay;
  sc.delays = @(points) base(points) - 2*ant_delay;
  sc.md = md;
  sc.options = options;
end

function [r] = adipose_radius(phant_id)
  % Adipose shell radii (m); not stored in the metadata. Values from
  % MERIT's UM-BMID test (verify_ummid_render.m).
  R = struct('A1', 3.87e-2, 'A2', 5e-2, 'A3', 5.66e-2, 'A11', 4.48e-2, ...
    'A12', 4.57e-2, 'A13', 4.84e-2, 'A14', 5.19e-2, 'A15', 5.53e-2, 'A16', 5.74e-2);
  id = char(phant_id);
  tok = regexp(id, '^(A\d+)', 'tokens', 'once');
  if ~isempty(tok) && isfield(R, tok{1})
    r = R.(tok{1});
  else
    r = NaN;
  end
end

function [eps_eff] = effective_permittivity(ant_r, adipose)
  % Area-averaged wave speed inside the antenna circle: adipose (7.08)
  % inside the shell, air (1) elsewhere. Same model as ORR-EPM /
  % MERIT's get_signal_speed, but without the tumour.
  eps_adi = 7.08;
  if isnan(adipose(3))
    eps_eff = 1;   % unknown shell: fall back to air
    warning('umbmid:scan', 'Unknown adipose shell; using eps_r = 1.');
    return
  end
  n = 400;
  [x, y] = meshgrid(linspace(-ant_r, ant_r, n));
  roi = x.^2 + y.^2 < ant_r^2;
  in_adi = (x - adipose(1)).^2 + (y - adipose(2)).^2 < adipose(3)^2;
  eps_map = ones(size(x));
  eps_map(in_adi) = eps_adi;
  speed = mean(1./sqrt(eps_map(roi)));     % relative to c0
  eps_eff = 1/speed^2;
end
