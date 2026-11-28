function report = testAmplitudeHierarchy(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
% is the amplitude range ordered stationary < local < global < bouncing over the animals?
% thesis table 6
%
%   report = testAmplitudeHierarchy(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
%
%   arguments as in plotAmplitudePanels, opts: PermB (10000), FDRAlpha (0.05), Seed (1)
%
% for every animal the median amplitude range of each wave group. then for every step
% (local > stationary, global > local, bouncing > global) the differences of these medians
% over the animals go into a one-sided sign-flip permutation test on their median.
% the three p values are benjamini-hochberg corrected.
%
%   report.medians  medians and number of tracks per animal and group
%   report.tests    one row per step

if nargin < 5 || isempty(animals), animals = {'DH1', 'DH2', 'DH3', 'SL4', 'SL5', 'SL8'}; end
if nargin < 6, opts = struct(); end
if ~isfield(opts, 'PermB'),    opts.PermB = 10000;   end
if ~isfield(opts, 'FDRAlpha'), opts.FDRAlpha = 0.05; end
if ~isfield(opts, 'Seed'),     opts.Seed = 1;        end
animals = cellstr(animals);
labels = {'s', 'l', 'g', 'b'};

S = load(masterFile, 'T_linear_all', 'T_nonlinear_all');
switch lower(char(trackType))
    case 'linear',    T = S.T_linear_all;
    case 'nonlinear', T = S.T_nonlinear_all;
    otherwise,        T = [S.T_linear_all; S.T_nonlinear_all];
end
T = T(ismember(string(T.Animal), string(animals)), :);
if ~isempty(edgeOuter), T = T(ismember(double(T.EdgeOuter), double(edgeOuter)), :); end
if ~isempty(alphaMax),  T = T(double(T.Alpha) < alphaMax, :); end

nA  = numel(animals);
med = nan(nA, 4);
n   = zeros(nA, 4);
for ai = 1:nA
    for gi = 1:4
        y = double(T.AmplitudeRangeSigned(string(T.Animal) == animals{ai} & string(T.WaveLabel) == labels{gi}));
        y = y(~isnan(y));
        n(ai, gi) = numel(y);
        if ~isempty(y), med(ai, gi) = median(y); end
    end
end
medians = table(categorical(animals(:)), med(:, 1), med(:, 2), med(:, 3), med(:, 4), ...
                n(:, 1), n(:, 2), n(:, 3), n(:, 4), ...
    'VariableNames', {'Animal', 'med_s', 'med_l', 'med_g', 'med_b', 'n_s', 'n_l', 'n_g', 'n_b'});

rng(opts.Seed);
steps = {'l_gt_s', 'g_gt_l', 'b_gt_g'};
[nUsed, nPos] = deal(zeros(3, 1));
[effect, pRaw] = deal(nan(3, 1));
for k = 1:3
    ok = ~isnan(med(:, k)) & ~isnan(med(:, k+1));
    d  = med(ok, k+1) - med(ok, k);
    nUsed(k) = numel(d);
    nPos(k)  = sum(d > 0);
    if isempty(d), continue; end
    effect(k) = median(d);
    pRaw(k)   = signFlipGreater(d, opts.PermB);
end
pAdj = fdrBH(pRaw);
tests = table(steps(:), nUsed, nPos, effect, pRaw, pAdj, pAdj <= opts.FDRAlpha, ...
    'VariableNames', {'Comparison', 'N_animals_used', 'N_positive', 'Effect_medianDiff', 'p_raw', 'p_adj', 'is_sig'});

report = struct('params', struct('trackType', char(trackType), 'edgeOuter', edgeOuter, 'alphaMax', alphaMax, ...
                                 'animals', {animals}, 'seed', opts.Seed, 'permB', opts.PermB, ...
                                 'fdrAlpha', opts.FDRAlpha), ...
                'medians', medians, 'tests', tests);

fprintf('\namplitude hierarchy over the animals (paired, one-sided sign-flip test on the medians)\n');
stepNames = {'l > s', 'g > l', 'b > g'};
for k = 1:3
    sig = 'ns';
    if tests.is_sig(k), sig = 'significant'; end
    fprintf('%-6s | N=%2d | positive=%2d | median difference=% .4f | p=%.4g | p_adj=%.4g | %s\n', ...
        stepNames{k}, nUsed(k), nPos(k), effect(k), pRaw(k), pAdj(k), sig);
end
fprintf('benjamini-hochberg over the three steps, alpha = %.3f\n\n', opts.FDRAlpha);
end


function p = signFlipGreater(d, nPerm)
% one-sided sign-flip test, H1: median(d) > 0
obs = median(d);
n = numel(d);
extreme = 0;
for b = 1:nPerm
    flips = (rand(n, 1) > 0.5) * 2 - 1;
    extreme = extreme + (median(d .* flips) >= obs);
end
p = (extreme + 1) / (nPerm + 1);
end
