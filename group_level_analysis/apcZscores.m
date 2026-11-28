function [Z, figZ, Ztable] = apcZscores(apc, varargin)
% z-scored site probability (zP) against z-scored site amplitude (zA), thesis figures 27 and 29
%
%   [Z, figZ, Ztable] = apcZscores(APC)      one animal, from computeAPC
%   [Z, figZ, Ztable] = apcZscores(APCA)     all animals together, from runAPCAllAnimals
%   ... = apcZscores(..., 'Robust', tf, 'MakePlots', tf)
%
% z-scores are mean/SD for one animal and median/MAD (x1.4826) for all animals by default
% ('Robust' changes it). every electrode is put in one of four groups:
%   1 hub        frequent and strong   (zP > 0, zA > 0)
%   2 corridor   frequent but weak     (zP > 0, zA <= 0)
%   3 amplifier  rare but strong       (zP <= 0, zA > 0)
%   4 quiet      rare and weak         (zP <= 0, zA <= 0)
%
%   Z.(group).(stage)  P, A, N, zP, zA and quadrant of the electrodes with N >= kMin
%   Ztable             number and fraction of electrodes in each quadrant, per panel

allAnimals = isfield(apc, 'perAG');
p = inputParser;
addParameter(p, 'Robust', allAnimals);
addParameter(p, 'MakePlots', true);
parse(p, varargin{:});
robust = p.Results.Robust;

groups     = {'s', 'l', 'g', 'b'};
groupNames = {'Stationary', 'Local', 'Global', 'Bouncing'};
stages     = {'start', 'apex', 'end'};
stageNames = {'Start', 'Apex', 'End'};
quadrants  = {'Hub', 'Corridor', 'Amplifier', 'Quiet'};

Z = struct();
rows = struct('Group', {}, 'Stage', {}, 'Nsites', {}, 'Hub_n', {}, 'Corridor_n', {}, ...
              'Amplifier_n', {}, 'Quiet_n', {}, 'Hub_pct', {}, 'Corridor_pct', {}, ...
              'Amplifier_pct', {}, 'Quiet_pct', {});
for gi = 1:4
    for si = 1:3
        [P, A, N] = panelSites(apc, allAnimals, gi, groups{gi}, stages{si});
        z = struct('P', P, 'A', A, 'N', N, 'zP', [], 'zA', [], 'quadrant', [], 'labels', {quadrants});
        counts = zeros(1, 4);
        if ~isempty(P)
            z.zP = zscoreOf(P, robust);
            z.zA = zscoreOf(A, robust);
            q = zeros(size(P));
            q(z.zP <= 0 & z.zA <= 0) = 4;
            q(z.zP <= 0 & z.zA > 0) = 3;
            q(z.zP > 0 & z.zA <= 0) = 2;
            q(z.zP > 0 & z.zA > 0)  = 1;
            z.quadrant = q;
            counts = histcounts(q, 0.5:1:4.5);
        end
        Z.(groups{gi}).(stages{si}) = z;
        pct = counts / max(1, numel(P));
        rows(end+1) = struct('Group', groupNames{gi}, 'Stage', stageNames{si}, 'Nsites', numel(P), ...
            'Hub_n', counts(1), 'Corridor_n', counts(2), 'Amplifier_n', counts(3), 'Quiet_n', counts(4), ...
            'Hub_pct', pct(1), 'Corridor_pct', pct(2), 'Amplifier_pct', pct(3), 'Quiet_pct', pct(4)); %#ok<AGROW>
    end
end
Ztable = struct2table(rows);

figZ = [];
if ~p.Results.MakePlots, return; end
if allAnimals
    figTitle = 'Z-scored probability vs amplitude, all animals (median/MAD)';
else
    figTitle = 'Z-scored probability vs amplitude';
end
figZ = figure('Color', 'w', 'Name', figTitle, 'NumberTitle', 'off');
tl = tiledlayout(figZ, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
nMax = zeros(1, 4);                      % the same color scale for the stages of a group
for gi = 1:4
    for si = 1:3
        n = Z.(groups{gi}).(stages{si}).N;
        if ~isempty(n), nMax(gi) = max(nMax(gi), max(n)); end
    end
end
for si = 1:3
    for gi = 1:4
        z  = Z.(groups{gi}).(stages{si});
        ax = nexttile(tl, (si - 1) * 4 + gi);  hold(ax, 'on');  box(ax, 'on');
        if ~isempty(z.P)
            scatter(ax, z.zP, z.zA, 10 + 30 * (z.N / max(z.N)), z.N, 'filled', ...
                'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.85);
            colormap(ax, parula);
            cb = colorbar(ax);  cb.Label.String = 'N(i)';
            set(ax, 'CLim', [0 max(1, nMax(gi))]);
        end
        xl = xlim(ax);  yl = ylim(ax);
        plot(ax, xl, [0 0], 'k-', 'LineWidth', 0.75);
        plot(ax, [0 0], yl, 'k-', 'LineWidth', 0.75);
        xlabel(ax, 'zP');  ylabel(ax, 'zA');
        title(ax, sprintf('%s, %s', stageNames{si}, groupNames{gi}));
        hold(ax, 'off');
    end
end
title(tl, figTitle, 'FontWeight', 'bold');
end


function [P, A, N] = panelSites(apc, allAnimals, gi, g, stage)
% P, A, N of the electrodes with at least kMin waves (for all animals: one after the other)
P = [];  A = [];  N = [];
if ~allAnimals
    R = apc.(g).(stage);
    keep = R.N.val >= R.kMin;
    P = R.P.val(keep);  A = R.A.val(keep);  N = R.N.val(keep);
    return
end
for ai = 1:numel(apc.animals)
    st = apc.perAG{ai, gi};
    if isempty(st) || all(~isfinite(st.idx.(stage))), continue; end
    [Pa, Aa, Na] = siteMaps(st.idx.(stage), st.featAll);
    keep = Na.val >= apc.settings.kMin;
    P = [P; Pa.val(keep)];  A = [A; Aa.val(keep)];  N = [N; Na.val(keep)]; %#ok<AGROW>
end
end

function z = zscoreOf(x, robust)
if robust
    mu = median(x);
    sd = 1.4826 * median(abs(x - mu));
else
    mu = mean(x);
    sd = std(x, 0);
end
if sd == 0, sd = eps; end
z = (x - mu) ./ sd;
end
