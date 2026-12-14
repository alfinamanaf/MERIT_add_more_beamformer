function [data] = load(gen, options)
% Load UM-BMID "clean" scans and metadata into MERIT-ready form.
%
%   data = umbmid.load('three');                       % s11, adipose reference
%   data = umbmid.load('three', 'ref', 'emp');
%   data = umbmid.load('three', 'download', true);     % fetch first if missing
%
%   Returned struct:
%     data.signals     N x F x A complex S-parameters (scan x frequency x
%                      antenna position), reference already subtracted
%     data.frequencies F x 1 (Hz)
%     data.md          N x K table of metadata (UM-BMID units: cm),
%                      plus columns in metres added by this loader:
%                        tum_x_m, tum_y_m, tum_r_m (NaN for healthy scans),
%                        adi_x_m, adi_y_m, ant_rad_m, has_tumour
%     data.gen, data.sparam, data.ref
%
%   Use umbmid.scan(data, k) to get signals, antenna geometry and delays
%   for a single scan k.

  arguments
    gen {mustBeMember(gen, {'one', 'two', 'three'})}
    options.sparam {mustBeMember(options.sparam, {'s11', 's21'})} = 's11'
    options.ref {mustBeMember(options.ref, {'adi', 'emp'})} = 'adi'
    options.dest = umbmid.default_dir()
    options.download (1,1) logical = false
  end

  folder = fullfile(options.dest, ['gen-', gen], 'clean');
  fd_file = fullfile(folder, sprintf('fd_data_%s_%s.mat', options.sparam, options.ref));
  md_file = fullfile(folder, sprintf('md_list_%s_%s.mat', options.sparam, options.ref));
  if ~isfile(fd_file) || ~isfile(md_file)
    if options.download
      umbmid.download(gen, 'sparam', options.sparam, 'ref', options.ref, 'dest', options.dest);
    else
      error('umbmid:load', ['UM-BMID files not found in %s.\n', ...
        'Run umbmid.download(''%s'', ''sparam'', ''%s'', ''ref'', ''%s'') first, ', ...
        'or call umbmid.load(..., ''download'', true).'], folder, gen, options.sparam, options.ref);
    end
  end

  s = builtin('load', fd_file);
  fn = fieldnames(s);
  data.signals = s.(fn{1});
  s = builtin('load', md_file);
  fn = fieldnames(s);
  data.md = md_to_table(s.(fn{1}));

  if size(data.signals, 1) ~= height(data.md)
    error('umbmid:load', 'Scan count (%d) does not match metadata (%d).', ...
      size(data.signals, 1), height(data.md));
  end

  % Frequency sweep of each generation (UM-BMID / ORR-EPM documentation).
  switch gen
    case {'one', 'two'}
      f_range = [1e9, 8e9];
    case 'three'
      f_range = [1e9, 9e9];
  end
  data.frequencies = linspace(f_range(1), f_range(2), size(data.signals, 2)).';
  data.gen = gen;
  data.sparam = options.sparam;
  data.ref = options.ref;
end

function [T] = md_to_table(md)
  % md is a 1 x N cell of structs whose fields can differ slightly
  % between generations; collect the union of field names.
  names = {};
  for k = 1:numel(md)
    names = union(names, fieldnames(md{k}), 'stable');
  end
  n = numel(md);
  T = table();
  for f = 1:numel(names)
    vals = cell(n, 1);
    for k = 1:n
      if isfield(md{k}, names{f})
        vals{k} = md{k}.(names{f});
      else
        vals{k} = NaN;
      end
    end
    if all(cellfun(@(v) isnumeric(v) && isscalar(v), vals))
      T.(names{f}) = cellfun(@double, vals);   % mixed int/double types occur
    else
      T.(names{f}) = cellfun(@to_text, vals, 'UniformOutput', false);
    end
  end

  cm = 1e-2;
  T.ant_rad_m = T.ant_rad*cm;
  T.adi_x_m = T.adi_x*cm;
  T.adi_y_m = T.adi_y*cm;
  if ismember('tum_diam', T.Properties.VariableNames)
    tum_r = T.tum_diam/2;
  else
    tum_r = T.tum_rad;          % gen one/two store the radius
  end
  T.tum_r_m = tum_r*cm;
  T.tum_x_m = T.tum_x*cm;
  T.tum_y_m = T.tum_y*cm;
  T.has_tumour = ~isnan(T.tum_r_m) & T.tum_r_m > 0;
end

function [s] = to_text(v)
  if ischar(v) || isstring(v)
    s = char(v);
  elseif isnumeric(v) && isscalar(v) && isnan(v)
    s = '';
  else
    s = char(string(v));
  end
end
