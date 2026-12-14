function [d] = default_dir()
% Default UM-BMID data folder: <MERIT root>/../um_bmid/datasets
% (the location also expected by +merit/+test/+from_list/+um_bmid).
  here = fileparts(mfilename('fullpath'));          % .../MERIT-master/+umbmid
  merit_root = fileparts(here);
  d = fullfile(fileparts(merit_root), 'um_bmid', 'datasets');
end
