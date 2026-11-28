function [P, A, N] = siteMaps(idx, amp)
% probability, amplitude and number of waves per electrode
%
%   [P, A, N] = siteMaps(idx, amp)
%
%   idx : site of every wave (from waveSites), NaN is ignored
%   amp : |amplitude range| of every wave
%
%   for every electrode with at least one wave (row, col on the 16 x 19 map, and val):
%   P  fraction of the waves at the electrode
%   A  median amplitude of these waves
%   N  number of waves

ok   = isfinite(idx);
idxv = idx(ok);
cnt  = accumarray(idxv, 1, [16 * 19, 1]);
med  = accumarray(idxv, amp(ok), [16 * 19, 1], @(x) median(x, 'omitnan'), NaN);
prob = cnt / max(1, sum(cnt));

used = find(cnt > 0);
[r, c] = ind2sub([16 19], used);
P = struct('row', r, 'col', c, 'val', prob(used));
A = struct('row', r, 'col', c, 'val', med(used));
N = struct('row', r, 'col', c, 'val', cnt(used));
end
