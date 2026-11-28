function report = plotAmplitudePanels(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
% amplitude range of the four wave groups in every animal, thesis figure 22
%
%   report = plotAmplitudePanels(masterFile, trackType, edgeOuter, alphaMax, animals, opts)
%
%   masterFile : file from buildMasterTables
%   trackType  : 'linear', 'nonlinear' or [] for both
%   edgeOuter  : [] or keep only these EdgeOuter values
%   alphaMax   : [] or keep only Alpha < alphaMax
%   animals    : [] for all six
%   opts       : PermB (1000), PermMaxN (20000), FDRAlpha (0.05), Seed (1), FontSize (11)
%
% the tests (permutation tests on the medians):
%   report.perLabel(g).pairs  every two animals, two-sided, benjamini-hochberg per group
%   report.hierarchy          in every animal: local > stationary, global > local,
%                             bouncing > global (one-sided)

if nargin < 5, animals = []; end
if nargin < 6, opts = struct(); end
opts = withDefaults(opts, struct('FigureName', 'p2p Amplitude range', 'YLabel', 'Amplitude range', ...
    'YLim', [], 'Seed', 1, 'FontSize', 11, 'PermB', 1000, 'PermMaxN', 20000, 'FDRAlpha', 0.05));

d  = animalPanels(masterFile, 'AmplitudeRangeSigned', trackType, edgeOuter, alphaMax, animals, opts);
nA = numel(d.animals);

% every two animals, per wave group
for gi = 1:4
    pairNames = strings(0, 1);
    rawP = zeros(0, 1);
    for a = 1:nA-1
        for b = a+1:nA
            yA = d.values{a, gi};  yB = d.values{b, gi};
            if isempty(yA) || isempty(yB), continue; end
            rawP(end+1, 1) = permTestMedian(yA, yB, opts.PermB, opts.PermMaxN, 'two-sided'); %#ok<AGROW>
            pairNames(end+1, 1) = sprintf('%s vs %s', d.animals{a}, d.animals{b}); %#ok<AGROW>
        end
    end
    pAdj = fdrBH(rawP);
    d.perLabel(gi).pairs = table(pairNames, rawP, pAdj, pAdj <= opts.FDRAlpha, ...
                                 'VariableNames', {'Pair', 'p_raw', 'p_adj', 'is_sig'});
end

% stationary < local < global < bouncing in every animal
hierarchy = table('Size', [0 16], 'VariableTypes', [{'string'}, repmat({'double'}, 1, 14), {'logical'}], ...
    'VariableNames', {'Animal', 'med_s', 'med_l', 'med_g', 'med_b', 'eff_l_gt_s', 'p_l_gt_s', ...
                      'eff_g_gt_l', 'p_g_gt_l', 'eff_b_gt_g', 'p_b_gt_g', 'n_s', 'n_l', 'n_g', 'n_b', 'AllPass'});
for ai = 1:nA
    y = d.values(ai, :);
    med = cellfun(@medianOrNaN, y);
    [p1, e1] = greaterTest(y{1}, y{2}, opts);
    [p2, e2] = greaterTest(y{2}, y{3}, opts);
    [p3, e3] = greaterTest(y{3}, y{4}, opts);
    allPass = p1 < opts.FDRAlpha && p2 < opts.FDRAlpha && p3 < opts.FDRAlpha;
    hierarchy(end+1, :) = {d.animals{ai}, med(1), med(2), med(3), med(4), e1, p1, e2, p2, e3, p3, ...
                           numel(y{1}), numel(y{2}), numel(y{3}), numel(y{4}), allPass}; %#ok<AGROW>
end

report = struct('params', struct('trackType', d.typeTxt, 'edgeOuter', edgeOuter, 'alphaMax', alphaMax, ...
                                 'animals', {d.animals}, 'seed', opts.Seed, 'permB', opts.PermB, ...
                                 'permMaxN', opts.PermMaxN, 'fdrAlpha', opts.FDRAlpha), ...
                'counts', d.counts, 'labels', {d.labels}, 'perLabel', d.perLabel, 'hierarchy', hierarchy);
end


function [p, effect] = greaterTest(yA, yB, opts)
% median(yB) > median(yA), one-sided
p = NaN;  effect = NaN;
if isempty(yA) || isempty(yB), return; end
p = permTestMedian(yA, yB, opts.PermB, opts.PermMaxN, 'greater');
effect = median(yB) - median(yA);
end

function m = medianOrNaN(y)
if isempty(y), m = NaN; else, m = median(y); end
end

function opts = withDefaults(opts, defaults)
for f = fieldnames(defaults)'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = defaults.(f{1}); end
end
end
