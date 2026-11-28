function plotFeatureScatter(merged, groupname, varargin)
% relations between the track features, thesis figures 14 and 15
%
%   plotFeatureScatter(merged)
%   plotFeatureScatter(merged, groupname)
%   plotFeatureScatter(merged, groupname, 'IsMoving', 1, 'QStart', [1 2], ...)
%
%   merged    : one animal, from mergeSessions
%   groupname : 'nonlinearTracks', 'linearTracks' or [] for both together
%   filters   : any column of the track table with the values to keep
%
% one figure with 3 rows (all tracks, peaks, troughs) and 5 columns:
%   distance vs duration (color: speed), amplitude range vs speed (color: distance),
%   trend vs rise slope, trend vs decay slope, alpha vs trend slope (color: amplitude range)
% and three single figures for all tracks (rise, decay, and distance vs duration).
% the color limits are the same in each column (2nd to 98th percentile).

if nargin < 2, groupname = []; end
[T, groupLabel] = trackTable(merged, groupname);
filterTxt = "none";
if ~isempty(varargin)
    parts = strings(0);
    for k = 1:2:numel(varargin)
        T = T(ismember(T.(varargin{k}), varargin{k+1}), :);
        parts(end+1) = sprintf('%s=%s', varargin{k}, mat2str(varargin{k+1})); %#ok<AGROW>
    end
    filterTxt = strjoin(parts, ', ');
end

rows     = {T, T(T.Type == 1, :), T(T.Type == -1, :)};
rowNames = {'Combined (\pm1)', 'Positive (1)', 'Negative (-1)'};

%         x                       y              color                   x label            y label        title
panels = {'TravelDistance_mm',    'Duration',    'Speed_mm_s',           'Travel distance', 'Duration',    'Dist vs Duration';
          'AmplitudeRangeSigned', 'Speed_mm_s',  'TravelDistance_mm',    'Amplitude range', 'Speed',       'Amp vs Speed';
          'TrendSlope',           'RiseSlope',   'AmplitudeRangeSigned', 'Trend slope',     'Rise slope',  'Trend slope vs Rise slope';
          'TrendSlope',           'DecaySlope',  'AmplitudeRangeSigned', 'Trend slope',     'Decay slope', 'Trend slope vs Decay slope';
          'Alpha',                'TrendSlope',  'AmplitudeRangeSigned', 'Alpha',           'Trend slope', 'Alpha vs Trend slope'};
nCols = size(panels, 1);
cLim  = cell(1, nCols);
for c = 1:nCols
    cLim{c} = percentileLimits(T.(panels{c, 3}));
end

fig = figure('Name', sprintf('%s - track features', groupLabel), 'NumberTitle', 'off', ...
             'Position', [80 80 1900 900], 'Color', 'w');
colormap(fig, turbo(256));
sgtitle(fig, sprintf('%s | %s | filters: %s\nN(\\pm1)=%d | N(+)=%d | N(-)=%d', merged.meta.animal, ...
    groupLabel, filterTxt, height(rows{1}), height(rows{2}), height(rows{3})));

for r = 1:3
    for c = 1:nCols
        ax = subplot(3, nCols, (r - 1) * nCols + c, 'Parent', fig);
        yLabel = withUnits(panels{c, 5}, panels{c, 2});
        if c == 1, yLabel = rowNames{r}; end
        scatterPanel(ax, rows{r}, panels(c, :), yLabel, cLim{c});
    end
end

% all tracks only, one figure each
for c = [3 4 1]
    figure('Name', sprintf('%s - all tracks: %s', groupLabel, panels{c, 6}), 'NumberTitle', 'off', ...
           'Color', 'w', 'Position', [120 120 900 700]);
    colormap(gcf, turbo(256));
    scatterPanel(axes, rows{1}, panels(c, :), withUnits(panels{c, 5}, panels{c, 2}), cLim{c});
end
end


function [T, label] = trackTable(merged, groupname)
if isempty(groupname)
    T = [merged.linearTracks.TrackFeatRealSusp; merged.nonlinearTracks.TrackFeatRealSusp];
    label = 'linear + nonlinear';
else
    T = merged.(groupname).TrackFeatRealSusp;
    if strcmp(groupname, 'linearTracks'), label = 'Monotonic'; else, label = 'Nonmonotonic'; end
end
end

function scatterPanel(ax, T, spec, yLabel, cLim)
% filled circles with a thin edge. discrete x values get a small jitter so the points
% do not hide each other (never for alpha, which lives between 0 and 1)
[xName, yName, cName, xLab, ~, ttl] = spec{:};
x = T.(xName);  y = T.(yName);  c = T.(cName);
xf = x(isfinite(x));
jitter = ~strcmp(xName, 'Alpha') && ~isempty(xf) && numel(unique(xf)) <= max(10, round(0.02 * numel(xf)));
ok = isfinite(x) & isfinite(y) & isfinite(c);
x = x(ok);  y = y(ok);  c = c(ok);
if numel(x) > 50000                     % keep the figure light
    idx = randperm(numel(x), 50000);
    x = x(idx);  y = y(idx);  c = c(idx);
end
if isempty(x)
    text(ax, 0.5, 0.5, 'No data', 'HorizontalAlignment', 'center');
    axis(ax, 'off');  title(ax, ttl);
    return
end
if jitter
    x = x + 0.1 * randn(size(x));
end
if strcmp(xName, 'Alpha')
    x = min(max(x, 0), 1);
end

scatter(ax, x, y, 18, c, 'o', 'filled', 'MarkerEdgeColor', [0 0 0], 'LineWidth', 0.3);
xlabel(ax, withUnits(xLab, xName));
ylabel(ax, yLabel);
title(ax, ttl);
cb = colorbar(ax);
cb.Label.String = withUnits(colorLabel(cName), cName);
if ~isempty(cLim), set(ax, 'CLim', cLim); end
if strcmp(cName, 'AmplitudeRangeSigned') && max(abs(c)) >= 1e3
    cb.Ruler.Exponent = 3;
    cb.Ruler.TickLabelFormat = '%.0f';
end
grid(ax, 'on');
axis(ax, 'tight');
if strcmp(xName, 'Alpha'), xlim(ax, [0 1]); end
end

function lim = percentileLimits(v)
v = sort(v(isfinite(v)));
n = numel(v);
if n == 0, lim = []; return; end
if n >= 20
    lim = [v(max(1, floor(0.02 * n))), v(min(n, ceil(0.98 * n)))];
else
    lim = [v(1), v(end)];
end
if lim(2) == lim(1), lim(2) = lim(1) + eps; end
end

function s = colorLabel(name)
switch name
    case 'Speed_mm_s',           s = 'Speed';
    case 'TravelDistance_mm',    s = 'Travel distance';
    case 'AmplitudeRangeSigned', s = 'Amplitude';
    otherwise,                   s = name;
end
end

function s = withUnits(label, name)
switch name
    case 'TravelDistance_mm',                       u = 'mm';
    case 'Duration',                                u = 'frames';
    case 'Speed_mm_s',                              u = 'mm/s';
    case 'AmplitudeRangeSigned',                    u = '\muV';
    case {'RiseSlope', 'DecaySlope', 'TrendSlope'}, u = '\muV/frame';
    otherwise,                                      u = '';
end
if isempty(u), s = label; else, s = sprintf('%s (%s)', label, u); end
end
