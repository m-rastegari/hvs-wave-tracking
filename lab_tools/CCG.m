function [ccg, t] = CCG(T, G, BinSize, HalfBins, SampleRate, GSubset, Normalization)
% cross-correlograms between groups of events
%
%   [ccg, t] = CCG(T, G, BinSize, HalfBins, SampleRate, GSubset, Normalization)
%
%   T             event times (samples)
%   G             group of every event
%   BinSize       bin width (samples)
%   HalfBins      number of bins on each side of zero
%   SampleRate    to give the lags in ms
%   GSubset       groups to use, in this order (default: all groups)
%   Normalization 'count' (default) or 'scale' (divided by what independent events would
%                 give, so 1 = chance level)
%
%   ccg(:, i, j)  how often an event of group GSubset(j) happens at each lag after an event
%                 of group GSubset(i). an event is never paired with itself.
%   t             lags (ms)

if nargin < 6 || isempty(GSubset), GSubset = unique(G); end
if nargin < 7, Normalization = 'count'; end

T = T(:);  G = G(:);
keep = ismember(G, GSubset);
T = T(keep);  G = G(keep);
[~, gi] = ismember(G, GSubset);
nG = numel(GSubset);
nBins = 2 * HalfBins + 1;
ccg = zeros(nBins, nG, nG);
t = 1000 * (-HalfBins:HalfBins)' * BinSize / SampleRate;
if numel(T) < 2, return; end

[T, order] = sort(T);
gi = gi(order);
maxLag = (HalfBins + 0.5) * BinSize;

% all pairs closer than maxLag: compare every event with the k-th next one
for k = 1:numel(T) - 1
    lag = T(1 + k:end) - T(1:end - k);
    near = lag < maxLag;
    if ~any(near), break; end
    a = find(near);                 % earlier event
    b = a + k;                      % later event
    bin = round(lag(near) / BinSize);
    % b comes |bin| after a, and a comes |bin| before b
    ccg = ccg + accumarray([HalfBins + 1 + bin, gi(a), gi(b)], 1, [nBins, nG, nG]);
    ccg = ccg + accumarray([HalfBins + 1 - bin, gi(b), gi(a)], 1, [nBins, nG, nG]);
end

if strcmpi(Normalization, 'scale')
    duration = T(end) - T(1);
    nEvents  = accumarray(gi, 1, [nG, 1]);
    for i = 1:nG
        for j = 1:nG
            expected = nEvents(i) * nEvents(j) * BinSize / duration;
            ccg(:, i, j) = ccg(:, i, j) / expected;
        end
    end
end
end
