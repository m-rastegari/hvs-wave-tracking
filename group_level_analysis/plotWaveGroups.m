function [figSlopes, figEnvelope, figSpatial, figJoint] = plotWaveGroups(merged, groupname, edgeOuter, alphaMax, betaMin)
% features of the four wave groups (stationary, local, global, bouncing), thesis figures 18-21
%
%   [figSlopes, figEnvelope, figSpatial, figJoint] = plotWaveGroups(merged, groupname, edgeOuter, alphaMax, betaMin)
%
%   merged    : one animal, from mergeSessions
%   groupname : 'nonlinearTracks', 'linearTracks' or [] for both
%   edgeOuter : [] all tracks, 0 or 1 to keep only tracks with this EdgeOuter
%   alphaMax  : [] or keep only tracks with Alpha < alphaMax
%   betaMin   : [] or show only Beta >= betaMin in the beta histograms
%
%   figSlopes   rise and decay slope against the trend slope (hourglass / butterfly), fig 18
%   figEnvelope alpha, beta and amplitude range distributions, fig 19
%   figSpatial  direction roses, speed and straightness (no stationary waves), fig 20
%   figJoint    amplitude, duration, speed, straightness and alpha against each other, fig 21
%
% histograms are probability normalized with the same bins and height in a row,
% and the red dashed line is the median.

if nargin < 2, groupname = []; end
if nargin < 3, edgeOuter = []; end
if nargin < 4, alphaMax = []; end
if nargin < 5, betaMin = []; end

[T, groupTitle] = groupTable(merged, groupname);
if ~isempty(edgeOuter), T = T(T.EdgeOuter == edgeOuter, :); end
if ~isempty(alphaMax),  T = T(isfinite(T.Alpha) & T.Alpha < alphaMax, :); end

Alpha    = T.Alpha;
Beta     = T.Beta;
Trend    = T.TrendSlope;
Rise     = T.RiseSlope;
Decay    = T.DecaySlope;
Dur      = T.Duration;
ThetaD   = T.StartEndDirection_deg_360;
Amp      = T.AmplitudeRangeSigned;
Speed    = T.Speed_mm_s;
Straight = T.Straightness;

labels = {'s', 'l', 'g', 'b'};
names  = {'Stationary', 'Local', 'Global', 'Bouncing'};
inGroup = cellfun(@(s) string(T.WaveLabel) == s, labels, 'UniformOutput', false);
moving  = 2:4;                  % figures 20 and 21 leave the stationary waves out

titleEnd = sprintf(' | %s | edge=%s | alpha%s | %s', groupTitle, valueText(edgeOuter), ...
                   limitText(alphaMax), merged.meta.animal);

% color limits
ampCLim   = prctileLimits(Amp);
alphaCLim = prctileLimits(Alpha);
durCLim   = prctileLimits(Dur);
spdCLim   = [0 1];              % speed from 0 to the fastest wave
if any(isfinite(Speed)), spdCLim = [0 max(Speed(isfinite(Speed)))]; end
ptSz = 28;

% colors
colAlpha    = [0.16 0.50 0.73];
colBeta     = [0.55 0.22 0.71];
colAmp      = [0.95 0.43 0.12];
colSpeed    = [0.20 0.63 0.17];
colStraight = [0.84 0.15 0.16];
roseCols    = [0.204 0.467 0.737; 0.203 0.633 0.173; 0.890 0.467 0.200; 0.843 0.149 0.157];

% the same bins for all panels of a row
betaOk = isfinite(Beta);
if ~isempty(betaMin), betaOk = betaOk & Beta >= betaMin; end
edgesAlpha    = binEdges(Alpha, 25);
edgesBeta     = binEdges(Beta(betaOk), 25);
edgesAmp      = binEdges(Amp, 30);
edgesSpeed    = binEdges(Speed, 25);
edgesStraight = binEdges(Straight, 25);
yMaxAlpha    = maxProbability(Alpha,    inGroup, 1:4,    edgesAlpha);
yMaxBeta     = maxProbability(Beta,     cellfun(@(m) m & betaOk, inGroup, 'UniformOutput', false), 1:4, edgesBeta);
yMaxAmp      = maxProbability(Amp,      inGroup, 1:4,    edgesAmp);
yMaxSpeed    = maxProbability(Speed,    inGroup, moving, edgesSpeed);
yMaxStraight = maxProbability(Straight, inGroup, moving, edgesStraight);

%% figure 18: slope geometry
figSlopes = figure('Color', 'w', 'Name', 'Wave groups - slopes', 'NumberTitle', 'off');
tl = tiledlayout(figSlopes, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
cmap = brightTop(parula(256), [0.82 0.17 0.31], 0.12);
limTrend = finiteRange(Trend);
for row = 1:2
    if row == 1, Y = Rise; yName = 'Rise'; else, Y = Decay; yName = 'Decay'; end
    limY = finiteRange(Y);
    for c = 1:4
        ax = nexttile(tl, (row - 1) * 4 + c);  hold(ax, 'on');  box(ax, 'on');
        m = inGroup{c} & isfinite(Trend) & isfinite(Y) & isfinite(Amp);
        scatter(ax, Trend(m), Y(m), ptSz, Amp(m), 'filled', 'MarkerFaceAlpha', 0.80, ...
            'MarkerEdgeAlpha', 0.15, 'LineWidth', 0.20);
        colormap(ax, cmap);
        xlabel(ax, 'Trend slope (\muV/frame)');
        ylabel(ax, sprintf('%s slope (\\muV/frame)', yName));
        title(ax, sprintf('%s slope vs Trend slope, %s (n=%d)', yName, names{c}, nnz(m)));
        xlim(ax, limTrend);  ylim(ax, limY);
        set(ax, 'CLim', ampCLim);
        cb = colorbar(ax);  cb.Label.String = 'Amplitude (\muV)';
        hold(ax, 'off');
    end
end
title(tl, "Temporal slope geometry of HVS envelopes" + titleEnd, 'FontWeight', 'bold');

%% figure 19: envelope geometry
figEnvelope = figure('Color', 'w', 'Name', 'Wave groups - envelope', 'NumberTitle', 'off');
tl = tiledlayout(figEnvelope, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for c = 1:4
    m = inGroup{c} & isfinite(Alpha);
    histogramPanel(nexttile(tl, c), Alpha(m), edgesAlpha, yMaxAlpha, colAlpha, 'Alpha', ...
        sprintf('Alpha, %s (n=%d)', names{c}, nnz(m)));
end
for c = 1:4
    m = inGroup{c} & betaOk;
    histogramPanel(nexttile(tl, 4 + c), Beta(m), edgesBeta, yMaxBeta, colBeta, 'Beta', ...
        sprintf('Beta, %s (n=%d)', names{c}, nnz(m)));
end
for c = 1:4
    m = inGroup{c} & isfinite(Amp);
    histogramPanel(nexttile(tl, 8 + c), Amp(m), edgesAmp, yMaxAmp, colAmp, 'Amplitude (\muV)', ...
        sprintf('Amplitude, %s (n=%d)', names{c}, nnz(m)));
end
title(tl, "Envelope geometry" + titleEnd, 'FontWeight', 'bold');

%% figure 20: direction, speed, straightness
figSpatial = figure('Color', 'w', 'Name', 'Wave groups - propagation', 'NumberTitle', 'off');
tl = tiledlayout(figSpatial, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:3
    c = moving(i);
    pax = polaraxes(tl);  pax.Layout.Tile = i;  hold(pax, 'on');
    m  = inGroup{c} & isfinite(ThetaD);
    if any(m)
        h = polarhistogram(pax, deg2rad(mod(ThetaD(m), 360)), 24, 'FaceColor', roseCols(c, :), ...
            'EdgeColor', 0.75 * roseCols(c, :), 'FaceAlpha', 0.9);
        pax.RLim = [0, 1.12 * max(h.Values)];
    end
    % 0 deg = towards higher columns (right), 90 deg = towards higher rows (down)
    pax.ThetaZeroLocation = 'right';  pax.ThetaDir = 'clockwise';
    pax.ThetaTick = [0 90 180 270];   pax.RTickLabel = [];
    title(pax, sprintf('Direction, %s (n=%d)', names{c}, nnz(m)));
    hold(pax, 'off');
end
for i = 1:3
    c = moving(i);
    m = inGroup{c} & isfinite(Speed);
    histogramPanel(nexttile(tl, 3 + i), Speed(m), edgesSpeed, yMaxSpeed, colSpeed, 'Speed (mm/s)', ...
        sprintf('Speed, %s (n=%d)', names{c}, nnz(m)));
end
for i = 1:3
    c = moving(i);
    m = inGroup{c} & isfinite(Straight);
    histogramPanel(nexttile(tl, 6 + i), Straight(m), edgesStraight, yMaxStraight, colStraight, ...
        'Straightness', sprintf('Straightness, %s (n=%d)', names{c}, nnz(m)));
end
title(tl, "Spatial propagation and trajectory features of HVS" + titleEnd, 'FontWeight', 'bold');

%% figure 21: joint relations, the y axis is the same in a row
figJoint = figure('Color', 'w', 'Name', 'Wave groups - joint', 'NumberTitle', 'off', ...
                  'Units', 'normalized', 'Position', [0.04 0.05 0.92 0.88]);
tl = tiledlayout(figJoint, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ok = @(varargin) all(isfinite([varargin{:}]), 2);
rows = {
    % x      y         color  clim       x label                        y label            color label     title
    Amp,     Dur,      Speed, spdCLim,   'Amplitude range (\muV)',      'Duration (frame)', 'Speed (mm/s)', 'Amplitude range vs Duration (color: speed';
    Dur,     Straight, Speed, spdCLim,   'Duration',                    'Straightness',     'Speed (mm/s)', 'Duration vs Straightness (color: speed';
    Amp,     Speed,    Alpha, alphaCLim, 'Amplitude (\muV)',            'Speed (mm/s)',     'Alpha',        'Amplitude vs Speed (color: \alpha';
    Amp,     Straight, Dur,   durCLim,   'Amplitude range (\muV)',      'Straightness',     'Duration',     'Amplitude range vs Straightness (color: duration'};
for r = 1:4
    [X, Y, C, cl, xl, yl, cbl, ttl] = rows{r, :};
    used = false(size(X));
    for i = 1:3, used = used | (inGroup{moving(i)} & ok(X, Y, C)); end
    if r == 2 || r == 4, yLim = [0 1]; else, yLim = paddedRange(Y(used)); end
    for i = 1:3
        c = moving(i);
        ax = nexttile(tl, (r - 1) * 3 + i);  hold(ax, 'on');  box(ax, 'on');
        m = inGroup{c} & ok(X, Y, C);
        scatter(ax, X(m), Y(m), ptSz, C(m), 'filled', 'MarkerFaceAlpha', 0.85, ...
            'MarkerEdgeAlpha', 0.20, 'LineWidth', 0.20);
        colormap(ax, 'turbo');  set(ax, 'CLim', cl);
        xlabel(ax, xl);  ylabel(ax, yl);  ylim(ax, yLim);
        title(ax, sprintf('%s, %s, n=%d)', ttl, names{c}, nnz(m)));
        cb = colorbar(ax);  cb.Label.String = cbl;
        hold(ax, 'off');
    end
end
title(tl, "Spatiotemporal coordination of HVSs" + titleEnd, 'FontWeight', 'bold');

end


function [T, label] = groupTable(merged, groupname)
if isempty(groupname)
    T = [merged.linearTracks.TrackFeatRealSusp; merged.nonlinearTracks.TrackFeatRealSusp];
    label = sprintf('Monotonic n=%d, Nonmonotonic n=%d', height(merged.linearTracks.TrackFeatRealSusp), ...
                    height(merged.nonlinearTracks.TrackFeatRealSusp));
else
    T = merged.(groupname).TrackFeatRealSusp;
    if strcmp(groupname, 'linearTracks'), kind = 'Monotonic'; else, kind = 'Nonmonotonic'; end
    label = sprintf('%s tracks, n=%d (without filters)', kind, height(T));
end
end

function histogramPanel(ax, v, edges, yMax, color, xLabel, ttl)
% probability histogram with its median
hold(ax, 'on');  box(ax, 'on');
v = v(isfinite(v));
xlim(ax, [edges(1) edges(end)]);
ylim(ax, [0 1.05 * yMax]);
if isempty(v)
    histogram(ax, nan);
else
    histogram(ax, v, 'BinEdges', edges, 'Normalization', 'probability', ...
        'FaceColor', color, 'EdgeColor', 0.8 * color);
    med = median(v);
    xline(ax, med, 'r--', 'LineWidth', 1.3);
    xText = min(max(med, edges(1) + 0.02 * (edges(end) - edges(1))), edges(1) + 0.75 * (edges(end) - edges(1)));
    text(ax, xText, 0.98 * 1.05 * yMax, sprintf(' median=%.3g', med), 'VerticalAlignment', 'top', ...
        'Color', 'r', 'FontSize', 9, 'FontWeight', 'bold');
end
xlabel(ax, xLabel);  ylabel(ax, 'Probability');
title(ax, ttl);
hold(ax, 'off');
end

function yMax = maxProbability(v, inGroup, cols, edges)
% highest bin over the panels of a row, so all panels get the same y axis
yMax = 0;
for c = cols
    x = v(inGroup{c} & isfinite(v));
    if ~isempty(x)
        yMax = max(yMax, max(histcounts(x, edges, 'Normalization', 'probability')));
    end
end
if yMax <= 0, yMax = 1; end
end

function edges = binEdges(v, nBins)
v = v(isfinite(v));
if isempty(v), edges = linspace(0, 1, nBins + 1); return; end
lo = min(v);  hi = max(v);
if lo == hi
    pad = max(1e-12, max(1, abs(lo)) * 1e-6);
    lo = lo - pad;  hi = hi + pad;
end
edges = linspace(lo, hi, nBins + 1);
end

function lim = prctileLimits(v)
% 2nd to 98th percentile, for the color scales
v = v(isfinite(v));
if isempty(v), lim = [0 1]; return; end
lim = prctile(v, [2 98]);
if lim(2) <= lim(1), lim(2) = lim(1) + max(1e-12, abs(lim(1)) * 1e-6); end
end

function lim = finiteRange(v)
v = v(isfinite(v));
if isempty(v), lim = [0 1]; return; end
lim = [min(v) max(v)];
if lim(2) == lim(1), lim = lim + [-1 1] * max(1e-12, max(1, abs(lim(1))) * 1e-6); end
end

function lim = paddedRange(v)
% min and max with 5% space on both sides
v = v(isfinite(v));
if isempty(v), lim = [0 1]; return; end
a = min(v);  b = max(v);
if a == b
    pad = max(1e-12, max(1, abs(a)) * 1e-6);
else
    pad = 0.05 * (b - a);
end
lim = [a - pad, b + pad];
end

function cmap = brightTop(cmap, topColor, topFrac)
% blends the top of the colormap into topColor, so the highest values are not yellow
n  = size(cmap, 1);
k0 = max(1, round((1 - topFrac) * n));
w  = linspace(0, 1, n - k0 + 1)';
cmap(k0:n, :) = (1 - w) .* cmap(k0:n, :) + w .* topColor;
cmap = min(max(cmap, 0), 1);
end

function s = valueText(v)
if isempty(v), s = 'all'; else, s = num2str(v); end
end

function s = limitText(v)
if isempty(v), s = '=all'; else, s = sprintf('<%g', v); end
end
