function [figProb, figAmp] = plotSiteMaps(merged, groupname, edgeOuter, alphaMax)
% where the waves start, peak and end on the array, thesis figures 24 and 25
%
%   [figProb, figAmp] = plotSiteMaps(merged, groupname, edgeOuter, alphaMax)
%
%   merged    : one animal, from mergeSessions
%   groupname : 'nonlinearTracks', 'linearTracks' or [] for both
%   edgeOuter : [] all tracks, 0 or 1 to keep only tracks with this EdgeOuter
%   alphaMax  : [] or keep only tracks with Alpha < alphaMax
%
%   figProb  for every electrode, the fraction of the waves of a group that start /
%            peak / end there (rows: start, apex, end, columns: s, l, g, b)
%   figAmp   the median |amplitude range| of these waves at every electrode, shown as a
%            percentile within the panel, so groups with different amplitudes can be compared
%
% the apex is the frame farthest from the first amplitude. the maps are 16 x 19: the
% three empty columns in the middle are the gap between the two hemispheres.

if nargin < 2, groupname = []; end
if nargin < 3, edgeOuter = []; end
if nargin < 4, alphaMax = []; end

if isempty(groupname)
    T = [merged.linearTracks.TrackFeatRealSusp; merged.nonlinearTracks.TrackFeatRealSusp];
    groupTitle = sprintf('monotonic n=%d, nonmonotonic n=%d', height(merged.linearTracks.TrackFeatRealSusp), ...
                         height(merged.nonlinearTracks.TrackFeatRealSusp));
else
    T = merged.(groupname).TrackFeatRealSusp;
    if strcmp(groupname, 'linearTracks'), kind = 'monotonic'; else, kind = 'nonmonotonic'; end
    groupTitle = sprintf('%s, n=%d', kind, height(T));
end
filterTxt = "";
if ~isempty(edgeOuter)
    T = T(T.EdgeOuter == edgeOuter, :);
    filterTxt = filterTxt + " | edgeOuter=" + edgeOuter;
end
if ~isempty(alphaMax)
    T = T(T.Alpha < alphaMax, :);
    filterTxt = filterTxt + " | Alpha<" + alphaMax;
end
titleEnd = " | " + groupTitle + filterTxt + " | " + merged.meta.animal;

labels = {'s', 'l', 'g', 'b'};
names  = {'Stationary', 'Local', 'Global', 'Bouncing'};
stages = {'start', 'apex', 'end'};
stageNames = {'Start', 'Apex', 'End'};
cmap   = darkTop(parula(256), [0.40 0.00 0.50], 0.15);
ampAbs = abs(T.AmplitudeRangeSigned);

% counts and median amplitude per electrode, for every stage and group
[sites, counts, medAmp] = deal(cell(3, 4));
nWaves = zeros(3, 4);
for s = 1:3
    for c = 1:4
        m = string(T.WaveLabel) == labels{c} & ~cellfun(@isempty, T.Position);
        [sites{s, c}, counts{s, c}, medAmp{s, c}] = siteValues(T.Position(m), ...
            T.AmplitudeProfile(m), ampAbs(m), stages{s});
        nWaves(s, c) = nnz(m);
    end
end

%% figure 24: probability maps, the same color scale in a row (5th-98th percentile)
figProb = figure('Color', 'w', 'Name', 'Site probability maps', 'NumberTitle', 'off');
tl = tiledlayout(figProb, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:3
    p = [];
    for c = 1:4
        p = [p; counts{s, c} / max(1, nWaves(s, c))]; %#ok<AGROW>
    end
    p = p(p > 0);
    cLim = [0 1];
    if ~isempty(p)
        cLim = prctile(p, [5 98]);
        if cLim(1) == cLim(2), cLim(2) = cLim(1) + eps; end
        cLim = [max(0, cLim(1)), min(1, cLim(2))];
    end
    for c = 1:4
        ax = nexttile(tl, (s - 1) * 4 + c);
        prob = counts{s, c} / max(1, nWaves(s, c));
        keep = prob > 0;
        mapPanel(ax, sites{s, c}(keep, :), prob(keep), cmap, cLim, 'Probability');
        title(ax, sprintf('%s, %s (n=%d)', stageNames{s}, names{c}, nWaves(s, c)));
    end
end
title(tl, "Start | Apex | End probability maps" + titleEnd, 'FontWeight', 'bold');

%% figure 25: relative amplitude maps (percentile rank within the panel)
figAmp = figure('Color', 'w', 'Name', 'Site amplitude maps', 'NumberTitle', 'off');
tl = tiledlayout(figAmp, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:3
    for c = 1:4
        ax = nexttile(tl, (s - 1) * 4 + c);
        v = medAmp{s, c};
        if isscalar(v)
            rel = 1;
        else
            rel = (tiedrank(v) - 1) ./ (numel(v) - 1);
        end
        cb = mapPanel(ax, sites{s, c}, rel, cmap, [0 1], 'Relative amplitude (percentile)');
        cb.Ticks = 0:0.25:1;
        cb.TickLabels = {'0', '25', '50', '75', '100'};
        title(ax, sprintf('%s, %s (n=%d)', stageNames{s}, names{c}, nWaves(s, c)));
    end
end
title(tl, "Start | Apex | End relative amplitude maps" + titleEnd, 'FontWeight', 'bold');
end


function [rc, counts, medAmp] = siteValues(positions, amplitudes, ampAbs, stage)
% electrodes where the waves are at the start, apex or end (16 x 19 map), with the number
% of waves and their median |amplitude range| at each of them
idx = waveSites(positions, amplitudes, stage);
ok  = ~isnan(idx);
[u, ~, ic] = unique(idx(ok));
counts = accumarray(ic, 1);
medAmp = accumarray(ic, ampAbs(ok), [], @(x) median(x, 'omitnan'));
[r, c] = ind2sub([16 19], u);
rc = [r c];
end


function cb = mapPanel(ax, rc, values, cmap, cLim, cLabel)
% gray dots for all electrodes, colored tiles where there are values
hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
[r, c] = ndgrid(1:16, 1:16);
c = c + 3 * (c > 8);
scatter(ax, c(:), r(:), 22, repmat([0.92 0.92 0.92], 256, 1), 's', 'filled', 'MarkerEdgeColor', 'none');
if ~isempty(rc)
    G = nan(16, 19);
    G(sub2ind([16 19], rc(:, 1), rc(:, 2))) = values;
    im = imagesc(ax, G, 'AlphaData', ~isnan(G));
    uistack(im, 'top');
end
colormap(ax, cmap);
set(ax, 'CLim', cLim);
cb = colorbar(ax);
cb.Label.String = cLabel;

% the gap and the border between top and bottom quadrants
plot(ax, [8.5 8.5],   [0.5 16.5], 'k:', 'LineWidth', 2);
plot(ax, [11.5 11.5], [0.5 16.5], 'k:', 'LineWidth', 2);
plot(ax, [0.5 19.5],  [8.5 8.5],  'k:', 'LineWidth', 2);
set(ax, 'XTick', [1:8 12:19], 'XTickLabel', string(1:16), 'YTick', 1:2:16, ...
    'XLim', [0.5 19.5], 'YLim', [0.5 16.5], 'YDir', 'reverse', ...
    'LineWidth', 0.75, 'FontSize', 10, 'GridAlpha', 0.15);
axis(ax, 'square');
xlabel(ax, 'ML');  ylabel(ax, 'AP');
hold(ax, 'off');
end

function cmap = darkTop(cmap, topColor, topFrac)
% blends the top of the colormap into topColor instead of yellow
n  = size(cmap, 1);
k0 = max(1, round((1 - topFrac) * n));
w  = linspace(0, 1, n - k0 + 1)';
cmap(k0:n, :) = (1 - w) .* cmap(k0:n, :) + w .* topColor;
cmap = min(max(cmap, 0), 1);
end
