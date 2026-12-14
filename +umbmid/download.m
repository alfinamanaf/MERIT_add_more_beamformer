function [files] = download(gen, options)
% Download UM-BMID "clean" scan data and metadata from the public Google Drive.
%
%   files = umbmid.download('three');
%   files = umbmid.download('two', 'sparam', 's11', 'ref', 'emp');
%
%   gen      : 'one' | 'two' | 'three'   (dataset generation)
%   sparam   : 's11' (monostatic, default) | 's21' (gen two/three only)
%   ref      : 'adi' (adipose-only reference subtracted, default)
%              'emp' (empty-chamber reference subtracted; skin/adipose
%                     response is still present, more realistic)
%   dest     : root folder for the data (default: umbmid.default_dir())
%   overwrite: re-download existing files (default false)
%
%   Files are stored as <dest>/gen-<gen>/clean/{fd_data,md_list}_<sparam>_<ref>.mat,
%   the same layout as the UM-BMID Drive and the MERIT UM-BMID test.
%
%   Dataset: T. Reimer, J. Krenkevich, S. Pistorius, "An open-access
%   experimental dataset for breast microwave imaging," EuCAP 2020,
%   doi:10.23919/EuCAP48036.2020.9135659 (cite when the data are used).
%   Drive: https://bit.ly/UM-bmid   Code: https://github.com/UManitoba-BMS/UM-BMID
%
%   The Drive folder is read through its public "embeddedfolderview" page,
%   so no Google account or API key is needed. If Google changes that page,
%   download the two files by hand into the folder named above.

  arguments
    gen {mustBeMember(gen, {'one', 'two', 'three'})}
    options.sparam {mustBeMember(options.sparam, {'s11', 's21'})} = 's11'
    options.ref {mustBeMember(options.ref, {'adi', 'emp'})} = 'adi'
    options.dest = umbmid.default_dir()
    options.overwrite (1,1) logical = false
  end

  ROOT_ID = '1fFvVO5DAoNZOB5509NoY8l22kRWPktVH';   % https://bit.ly/UM-bmid

  wanted = {sprintf('fd_data_%s_%s.mat', options.sparam, options.ref), ...
            sprintf('md_list_%s_%s.mat', options.sparam, options.ref)};
  out_dir = fullfile(options.dest, ['gen-', gen], 'clean');
  files = fullfile(out_dir, wanted);

  todo = options.overwrite | ~cellfun(@isfile, files);
  if ~any(todo)
    fprintf('UM-BMID gen-%s %s/%s already present in %s\n', gen, options.sparam, options.ref, out_dir);
    return
  end

  % Walk root -> scan-data -> gen-<gen> -> clean
  entries = list_folder(ROOT_ID);
  entries = find_entry(entries, 'scan-data', true);
  entries = find_entry(list_folder(entries.id), ['gen-', gen], true);
  entries = list_folder(find_entry(list_folder(entries.id), 'clean', true).id);

  if ~isfolder(out_dir), mkdir(out_dir); end
  for k = find(todo)
    e = find_entry(entries, wanted{k}, false);
    url = sprintf('https://drive.usercontent.google.com/download?id=%s&export=download&confirm=t', e.id);
    fprintf('Downloading %s ... ', wanted{k});
    t = tic;
    tmp = [files{k}, '.part'];
    websave(tmp, url, weboptions('Timeout', 1800));
    check_mat(tmp, wanted{k});
    movefile(tmp, files{k}, 'f');
    d = dir(files{k});
    fprintf('%.1f MB in %.0f s\n', d.bytes/2^20, toc(t));
  end
end

function [entries] = list_folder(id)
  html = webread(['https://drive.google.com/embeddedfolderview?id=', id], ...
    weboptions('ContentType', 'text', 'Timeout', 60));
  tok = regexp(html, ['<a href="(https://drive\.google\.com/[^"]+)"[^>]*>.*?', ...
    '<div class="flip-entry-title">([^<]+)</div>'], 'tokens');
  entries = struct('name', {}, 'id', {}, 'is_dir', {});
  for t = 1:numel(tok)
    href = tok{t}{1};
    fid = regexp(href, '(?:folders/|/d/|id=)([\w-]+)', 'tokens', 'once');
    entries(end+1) = struct('name', strtrim(tok{t}{2}), 'id', fid{1}, ...
      'is_dir', contains(href, 'folders/')); %#ok<AGROW>
  end
  if isempty(entries)
    error('umbmid:download', ['Could not read the Drive folder listing (id %s). ', ...
      'Download the files by hand from https://bit.ly/UM-bmid.'], id);
  end
end

function [e] = find_entry(entries, name, is_dir)
  k = find(strcmp({entries.name}, name) & [entries.is_dir] == is_dir, 1);
  if isempty(k)
    error('umbmid:download', '"%s" not found on the UM-BMID Drive (available: %s).', ...
      name, strjoin({entries.name}, ', '));
  end
  e = entries(k);
end

function check_mat(path, name)
  fid = fopen(path, 'r');
  head = fread(fid, [1, 128], '*char');
  fclose(fid);
  if ~(startsWith(head, 'MATLAB') || contains(head, 'HDF'))
    delete(path);
    error('umbmid:download', ['%s: the server did not return a .mat file ', ...
      '(Drive quota or confirmation page). Try again later or download by hand.'], name);
  end
end
