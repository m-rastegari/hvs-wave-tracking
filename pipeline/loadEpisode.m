function ep = loadEpisode(file)
% loads one hvs episode (.sig.mat) and puts the data in AP x ML x time order
%
%   ep = loadEpisode(file)
%
%   the file has data, fs, time and optionally dims, the order of the dimensions of data
%   (e.g. {'time','ML','AP'}). without dims the order is time x ML x AP.
%
%   ep.name   episode name, e.g. 'DH3-1_HVS001'
%   ep.data   16 x 16 x T (AP x ML x time)
%   ep.fs     sampling rate (Hz)
%   ep.time   T x 1, time of every sample (s)

S = load(file);
[~, name] = fileparts(file);                 % 'DH3-1_HVS001.sig'
ep.name = erase(name, '.sig');

if isfield(S, 'dims')
    dims = strtrim(cellstr(string(S.dims)));
else
    dims = {'time', 'ML', 'AP'};
end
order = zeros(1, 3);
want  = {'AP', 'ML', 'time'};
for d = 1:3
    k = find(strcmpi(dims, want{d}), 1);
    assert(~isempty(k), '%s: dims has no ''%s''', ep.name, want{d});
    order(d) = k;
end

ep.data = permute(S.data, order);
ep.fs   = double(S.fs);
ep.time = S.time(:);
end
