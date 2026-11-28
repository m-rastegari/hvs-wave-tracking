function report = plotAlphaPanels(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
% alpha (peak time fraction) of the four wave groups in every animal, thesis figure 23 and table 7
%
%   report = plotAlphaPanels(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
%
%   arguments as in plotAmplitudePanels, opts: PermB (5000), PermMaxN (20000), FDRAlpha (0.05),
%   SESOI_Delta (0.015, the smallest difference that is meaningful), Seed (1), FontSize (11)
%
% the question is whether the apex comes earlier in bouncing than in stationary waves,
% i.e. alpha(stationary) > alpha(bouncing):
%   report.withinAnimals  in every animal, permutation tests on the medians,
%                         H1a: any difference, H1b: a difference of at least SESOI_Delta
%                         (benjamini-hochberg over all these tests)
%   report.acrossAnimals  the same over the animals, sign-flip test on the per-animal differences

if nargin < 5, animals = []; end
if nargin < 6, opts = struct(); end
opts = withDefaults(opts, struct('FigureName', 'Alpha (peak time fraction)', 'YLabel', 'Alpha', ...
    'YLim', [0 1], 'Seed', 1, 'FontSize', 11, 'PermB', 5000, 'PermMaxN', 20000, 'FDRAlpha', 0.05, ...
    'SESOI_Delta', 0.015));
delta = opts.SESOI_Delta;

d  = animalPanels(masterFile, 'Alpha', trackType, edgeOuter, alphaMax, animals, opts);
nA = numel(d.animals);

% stationary vs bouncing in every animal
[nS, nB, medS, medB, diffSB, pAny, pMeaning] = deal(nan(nA, 1));
for ai = 1:nA
    ys = d.values{ai, 1};
    yb = d.values{ai, 4};
    nS(ai) = numel(ys);
    nB(ai) = numel(yb);
    if isempty(ys) || isempty(yb), continue; end
    medS(ai)   = median(ys);
    medB(ai)   = median(yb);
    diffSB(ai) = medS(ai) - medB(ai);
    pAny(ai)     = permTestMedian(ys, yb, opts.PermB, opts.PermMaxN, 'less');
    pMeaning(ai) = permTestMedian(ys - delta, yb, opts.PermB, opts.PermMaxN, 'less');
end
pAdj = fdrBH([pAny; pMeaning]);
pAnyAdj     = pAdj(1:nA);
pMeaningAdj = pAdj(nA+1:end);
withinAnimals = table(string(d.animals(:)), nS, medS, nB, medB, diffSB, ...
    pAny, pAnyAdj, pAnyAdj <= opts.FDRAlpha, pMeaning, pMeaningAdj, pMeaningAdj <= opts.FDRAlpha, ...
    'VariableNames', {'Animal', 'n_s', 'median_s', 'n_b', 'median_b', 'delta_s_minus_b', ...
                      'H1a_p_raw', 'H1a_p_adj', 'H1a_is_sig', 'H1b_p_raw', 'H1b_p_adj', 'H1b_is_sig'});

% over the animals: sign-flip test on the per-animal differences
dd = diffSB(~isnan(diffSB));
hypothesis = ["S>B (any drop)"; sprintf("S>B (by at least %.3f)", delta)];
nUsed = [numel(dd); numel(dd)];
medDiff = nan(2, 1);
pRaw = nan(2, 1);
if ~isempty(dd)
    pRaw(1) = signFlipGreater(dd, opts.PermB);
    pRaw(2) = signFlipGreater(dd - delta, opts.PermB);
    medDiff(:) = median(dd);
end
pAdj = fdrBH(pRaw);
acrossAnimals = table(hypothesis, nUsed, medDiff, pRaw, pAdj, pAdj <= opts.FDRAlpha, ...
    'VariableNames', {'Hypothesis', 'n_animals_used', 'median_delta_across', 'p_raw', 'p_adj', 'is_sig'});

report = struct('params', struct('trackType', d.typeTxt, 'edgeOuter', edgeOuter, 'alphaMax', alphaMax, ...
                                 'animals', {d.animals}, 'seed', opts.Seed, 'permB', opts.PermB, ...
                                 'permMaxN', opts.PermMaxN, 'fdrAlpha', opts.FDRAlpha, 'sesoi_delta', delta), ...
                'counts', d.counts, 'labels', {d.labels}, 'perLabel', d.perLabel, ...
                'withinAnimals', withinAnimals, 'acrossAnimals', acrossAnimals);
end


function p = signFlipGreater(d, nPerm)
% one-sided sign-flip test, H1: median(d) > 0
obs = median(d);
n = numel(d);
extreme = 0;
for b = 1:nPerm
    flips = (rand(n, 1) < 0.5) * 2 - 1;
    extreme = extreme + (median(d .* flips) >= obs);
end
p = (extreme + 1) / (nPerm + 1);
end

function opts = withDefaults(opts, defaults)
for f = fieldnames(defaults)'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = defaults.(f{1}); end
end
end
