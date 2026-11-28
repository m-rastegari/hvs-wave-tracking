function [APC, figScatter, figCompare, Compare] = computeAPC(merged, varargin)
% amplitude-probability coupling (APC) of one animal, thesis figure 26
%
%   [APC, figScatter, figCompare, Compare] = computeAPC(merged, 'Name', value, ...)
%
% for every wave group (s, l, g, b) and stage (start, apex, end), and for every electrode i:
%   P(i)  fraction of the waves of the group that are at electrode i in this stage
%   A(i)  median |amplitude range| of these waves
%   N(i)  number of these waves
% APC is the spearman correlation of P and A over the electrodes with N(i) >= kMin.
% the p value comes from permutations: the amplitudes are shuffled over the waves, so P
% stays the same. Compare has the APC difference of every two conditions (upper triangle)
% with a permutation p value (paired for two stages of the same group).
%
% options
%   'groupname'  [] (both), 'linearTracks' or 'nonlinearTracks'
%   'edgeOuter'  [] or keep only this EdgeOuter (0 / 1)
%   'alphaMax'   [] or keep only Alpha < alphaMax
%   'kMin'       3      min number of waves at an electrode
%   'nPerm'      1000
%   'rngSeed'    []     to get the same p values again
%   'makePlots'  true
%
%   APC.(group).(stage): rho, p_perm, nSites, kMin, waves, and the maps P, A, N

p = inputParser;
addParameter(p, 'groupname', []);
addParameter(p, 'edgeOuter', []);
addParameter(p, 'alphaMax', []);
addParameter(p, 'kMin', 3);
addParameter(p, 'nPerm', 1000);
addParameter(p, 'rngSeed', []);
addParameter(p, 'makePlots', true);
parse(p, varargin{:});
opt = p.Results;
if ~isempty(opt.rngSeed), rng(opt.rngSeed); end

if isempty(opt.groupname)
    T = [merged.linearTracks.TrackFeatRealSusp; merged.nonlinearTracks.TrackFeatRealSusp];
else
    T = merged.(opt.groupname).TrackFeatRealSusp;
end
if ~isempty(opt.edgeOuter), T = T(T.EdgeOuter == opt.edgeOuter, :); end
if ~isempty(opt.alphaMax),  T = T(T.Alpha < opt.alphaMax, :);       end

groups     = {'s', 'l', 'g', 'b'};
groupNames = {'Stationary', 'Local', 'Global', 'Bouncing'};
stages     = {'start', 'apex', 'end'};
stageNames = {'Start', 'Apex', 'End'};
emptyMap   = struct('row', [], 'col', [], 'val', []);
WL = string(T.WaveLabel);

APC  = struct();
cond = struct('label', {}, 'group', {}, 'rho', {}, 'p', {}, 'idx', {}, 'amp', {}, 'P', {}, 'N', {});
for gi = 1:4
    g  = groups{gi};
    TG = T(WL == g & ~cellfun(@isempty, T.Position), :);
    nW = height(TG);
    amp = abs(TG.AmplitudeRangeSigned);
    for si = 1:3
        label = sprintf('%s-%s', stageNames{si}, groupNames{gi});
        R = struct('rho', NaN, 'p_perm', NaN, 'nSites', 0, 'kMin', opt.kMin, 'waves', nW, ...
                   'P', emptyMap, 'A', emptyMap, 'N', emptyMap);
        idx = NaN;
        if nW > 0
            idx = waveSites(TG.Position, TG.AmplitudeProfile, stages{si});
        end
        if any(isfinite(idx))
            [R.P, R.A, R.N] = siteMaps(idx, amp);
            keep = R.N.val >= opt.kMin;
            R.nSites = nnz(keep);
            if R.nSites >= 3
                R.rho = corr(R.P.val(keep), R.A.val(keep), 'Type', 'Spearman', 'Rows', 'complete');
                if opt.nPerm > 0
                    R.p_perm = permutationP(idx, amp, R.P, R.N, R.rho, opt);
                end
            end
        end
        APC.(g).(stages{si}) = R;
        cond(end+1) = struct('label', label, 'group', gi, 'rho', R.rho, 'p', R.p_perm, ...
                             'idx', idx, 'amp', amp, 'P', R.P, 'N', R.N); %#ok<AGROW>
    end
end

%% scatter of A against P, the color scale of N is the same for the stages of a group
figScatter = [];
if opt.makePlots
    figScatter = figure('Color', 'w', 'Name', 'APC, P vs A', 'NumberTitle', 'off');
    tl = tiledlayout(figScatter, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    nMax = zeros(1, 4);
    for gi = 1:4
        for si = 1:3
            R = APC.(groups{gi}).(stages{si});
            n = R.N.val(R.N.val >= R.kMin);
            if ~isempty(n), nMax(gi) = max(nMax(gi), max(n)); end
        end
    end
    for si = 1:3
        for gi = 1:4
            R  = APC.(groups{gi}).(stages{si});
            ax = nexttile(tl, (si - 1) * 4 + gi);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
            keep = R.N.val >= R.kMin;
            if any(keep)
                n = R.N.val(keep);
                scatter(ax, R.P.val(keep), R.A.val(keep), 10 + 30 * (n / max(n)), n, 'filled', ...
                    'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.85);
                colormap(ax, parula);
                cb = colorbar(ax);  cb.Label.String = 'N(i)';
                set(ax, 'CLim', [0 max(1, nMax(gi))]);
            end
            xlabel(ax, 'Probability P(i)');  ylabel(ax, 'Amplitude (median) \muV');
            title(ax, sprintf('%s, %s\n\\rho=%.3f  p_{perm}=%.3f', stageNames{si}, groupNames{gi}, ...
                R.rho, R.p_perm));
            hold(ax, 'off');
        end
    end
    title(tl, 'Amplitude-probability coupling', 'FontWeight', 'bold');
end

%% every condition against every other one
labels = {cond.label}';
C      = numel(cond);
rhoVec = [cond.rho];
delta  = nan(C);
pairP  = nan(C);
[II, JJ] = find(triu(true(C), 1));
for t = 1:numel(II)
    delta(II(t), JJ(t)) = rhoVec(II(t)) - rhoVec(JJ(t));
end
if opt.nPerm > 0
    for t = 1:numel(II)
        pairP(II(t), JJ(t)) = pairPermutationP(cond(II(t)), cond(JJ(t)), opt);
    end
end

figCompare = figure('Color', 'w', 'Name', 'APC, pairwise comparison', 'NumberTitle', 'off');
imagesc(delta);  axis image;  colormap(parula);  colorbar;  hold on
set(gca, 'XTick', 1:C, 'XTickLabel', labels, 'XTickLabelRotation', 45, 'YTick', 1:C, 'YTickLabel', labels);
title('\Delta\rho = \rho_i - \rho_j (upper triangle), dot = significant (two-sided permutation)', ...
    'FontWeight', 'bold');
for t = 1:numel(II)
    i = II(t);  j = JJ(t);
    if ~isfinite(delta(i, j)), continue; end
    if delta(i, j) < 0, sign = '<'; else, sign = '>'; end
    text(j, i, sign, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', 'w');
    if pairP(i, j) <= 0.05
        plot(j, i, 'w.', 'MarkerSize', 18);
    end
end
for i = 2:C            % gray lower triangle
    for j = 1:i-1
        rectangle('Position', [j-0.5 i-0.5 1 1], 'FaceColor', [0.95 0.95 0.95], 'EdgeColor', 'none');
    end
end
box on;  hold off

Compare = struct('order', {labels}, 'rho', rhoVec, 'p', [cond.p], 'delta', delta, 'pairP', pairP);
end


function p = permutationP(idx, amp, P, N, rhoObs, opt)
% two-sided permutation p value: shuffle the amplitudes over the waves, P stays fixed
valid = find(isfinite(idx));
ampValid = amp(valid);
keep = N.val >= opt.kMin;
ge = 0;
for q = 1:opt.nPerm
    ampPerm = nan(size(idx));
    ampPerm(valid) = ampValid(randperm(numel(ampValid)));
    [~, Aq] = siteMaps(idx, ampPerm);
    r = corr(P.val(keep), Aq.val(keep), 'Type', 'Spearman', 'Rows', 'complete');
    if isfinite(r) && abs(r) >= abs(rhoObs), ge = ge + 1; end
end
p = (ge + 1) / (opt.nPerm + 1);
end

function p = pairPermutationP(ci, cj, opt)
% permutation p value of the difference between two APC values. two stages of the same
% group have the same waves, so they get the same shuffle (paired)
if ~isfinite(ci.rho) || ~isfinite(cj.rho), p = NaN; return; end
dObs   = ci.rho - cj.rho;
vi     = find(isfinite(ci.idx));
vj     = find(isfinite(cj.idx));
paired = ci.group == cj.group;
ge = 0;
for q = 1:opt.nPerm
    if paired
        ampAll = ci.amp(randperm(numel(ci.amp)));
        ampI = nan(size(ci.idx));  ampI(vi) = ampAll(vi);
        ampJ = nan(size(cj.idx));  ampJ(vj) = ampAll(vj);
    else
        permI = randperm(numel(vi));
        permJ = randperm(numel(vj));
        ampI = nan(size(ci.idx));  ampI(vi) = ci.amp(vi(permI));
        ampJ = nan(size(cj.idx));  ampJ(vj) = cj.amp(vj(permJ));
    end
    ri = permutedRho(ci, ampI, opt.kMin);
    rj = permutedRho(cj, ampJ, opt.kMin);
    if isfinite(ri) && isfinite(rj)
        ge = ge + (abs(ri - rj) >= abs(dObs));
    end
end
p = (ge + 1) / (opt.nPerm + 1);
end

function r = permutedRho(c, ampPerm, kMin)
[~, Aq] = siteMaps(c.idx, ampPerm);
keep = c.N.val >= kMin;
r = NaN;
if nnz(keep) >= 3
    r = corr(c.P.val(keep), Aq.val(keep), 'Type', 'Spearman', 'Rows', 'complete');
end
end
