function d = animalPanels(masterFile, feature, trackType, edgeOuter, alphaMax, animals, opts)
% one feature of the four wave groups, per animal: violin, points and box (median, IQR,
% 10th-90th percentile), plus a figure with the median and IQR of every animal.
% used by plotAmplitudePanels and plotAlphaPanels
%
%   d = animalPanels(masterFile, feature, trackType, edgeOuter, alphaMax, animals, opts)
%
%   feature   : column of the master tables, e.g. 'AmplitudeRangeSigned' or 'Alpha'
%   trackType : 'linear', 'nonlinear' or [] for both
%   edgeOuter : [] or keep only these EdgeOuter values
%   alphaMax  : [] or keep only Alpha < alphaMax
%   animals   : [] for all six
%   opts      : FigureName, YLabel, YLim ([] = 1st to 99th percentile), Seed, FontSize
%
%   d.values{animal, group}  values of the feature, d.perLabel(group).perAnimal  median and
%   IQR per animal, d.counts  number of tracks per animal before and after the filters

labels    = {'s', 'l', 'g', 'b'};
names     = {'stationary', 'local', 'global', 'bouncing'};
allAnimal = {'DH1', 'DH2', 'DH3', 'SL4', 'SL5', 'SL8'};
colors    = [0.18 0.49 0.81; 0.89 0.43 0.18; 0.20 0.63 0.17; 0.60 0.31 0.64; 0.95 0.77 0.06; 0.40 0.40 0.40];
if isempty(animals), animals = allAnimal; end
animals = cellstr(animals);
nA = numel(animals);

S = load(masterFile, 'T_linear_all', 'T_nonlinear_all');
switch lower(char(trackType))
    case 'linear',    T = S.T_linear_all;    typeTxt = 'monotonic';
    case 'nonlinear', T = S.T_nonlinear_all; typeTxt = 'nonmonotonic';
    otherwise,        T = [S.T_linear_all; S.T_nonlinear_all]; typeTxt = 'pooled';
end
T = T(ismember(string(T.Animal), string(animals)), :);
nBefore = countsPerAnimal(T, animals);
if ~isempty(edgeOuter), T = T(ismember(double(T.EdgeOuter), double(edgeOuter)), :); end
if ~isempty(alphaMax),  T = T(double(T.Alpha) < alphaMax, :); end
counts = table(categorical(animals(:)), nBefore, countsPerAnimal(T, animals), ...
               'VariableNames', {'Animal', 'PreCount', 'PostCount'});

values = cell(nA, 4);
for gi = 1:4
    for ai = 1:nA
        y = double(T.(feature)(string(T.Animal) == animals{ai} & string(T.WaveLabel) == labels{gi}));
        values{ai, gi} = y(~isnan(y));
    end
end
yl = opts.YLim;
if isempty(yl), yl = percentileLimits(double(T.(feature))); end
filterTxt = sprintf('Track type: %s   |   EdgeOuter: %s   |   Alpha < %s', typeTxt, ...
    listText(edgeOuter), listText(alphaMax));

%% per-animal distributions
rng(opts.Seed);
fig = figure('Color', 'w', 'Name', opts.FigureName, ...
             'Units', 'pixels', 'Position', [80 80 1600 1100]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
title(tl, opts.FigureName, 'FontWeight', 'bold', 'FontSize', opts.FontSize + 2);
subtitle(tl, filterTxt, 'Interpreter', 'none', 'FontSize', opts.FontSize);
xPos = (1:nA) * 1.8;
for gi = 1:4
    ax = nexttile(gi);  hold(ax, 'on');  box(ax, 'on');
    set(ax, 'FontSize', opts.FontSize, 'YGrid', 'on', 'XGrid', 'off', 'TickLabelInterpreter', 'none');
    for ai = 1:nA
        y = values{ai, gi};
        if isempty(y), continue; end
        c = colors(strcmp(allAnimal, animals{ai}), :);
        yViolin = y;
        if numel(yViolin) > 20000, yViolin = yViolin(randperm(numel(yViolin), 20000)); end
        violin(ax, xPos(ai), yViolin, c + (1 - c) * 0.25);
        nPts = min(1000, max(200, round(0.005 * numel(y))));      % points shown
        yPts = y;
        if numel(y) > nPts, yPts = y(randperm(numel(y), nPts)); end
        scatter(ax, xPos(ai) + (rand(size(yPts)) - 0.5) * 2 * 0.08, yPts, 8, 'filled', ...
            'MarkerFaceColor', c, 'MarkerFaceAlpha', 0.20, 'MarkerEdgeColor', 'none');
        boxWithWhiskers(ax, xPos(ai), y, c);
    end
    xticks(ax, xPos);  xticklabels(ax, animals);
    xlim(ax, [xPos(1) - 0.63, xPos(end) + 0.63]);
    ylim(ax, yl);
    ylabel(ax, opts.YLabel);
    title(ax, names{gi}, 'FontWeight', 'bold');
end
legendHandles = gobjects(nA, 1);
legendText = strings(nA, 1);
for ai = 1:nA
    c = colors(strcmp(allAnimal, animals{ai}), :);
    legendHandles(ai) = plot(NaN, NaN, 's', 'MarkerFaceColor', c, 'MarkerEdgeColor', c, 'MarkerSize', 8);
    legendText(ai) = sprintf('%s: %d -> %d', animals{ai}, counts.PreCount(ai), counts.PostCount(ai));
end
lg = legend(legendHandles, legendText, 'NumColumns', 3, 'Location', 'southoutside');
lg.Box = 'off';  lg.FontSize = opts.FontSize;

%% median and IQR of every animal
summaryFig = figure('Color', 'w', 'Name', [opts.FigureName ', per animal'], 'Units', 'pixels', ...
                    'Position', [100 100 1200 850]);
tl = tiledlayout(summaryFig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
title(tl, [opts.FigureName ', per animal'], 'FontWeight', 'bold', 'FontSize', opts.FontSize + 2);
subtitle(tl, filterTxt, 'Interpreter', 'none', 'FontSize', opts.FontSize);
perLabel = struct('label', labels, 'perAnimal', []);
for gi = 1:4
    ax = nexttile(tl, gi);  axis(ax, 'off');  hold(ax, 'on');
    xlim(ax, [0 1]);  ylim(ax, [0 1]);
    text(ax, 0.02, 0.98, names{gi}, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top', 'FontSize', opts.FontSize + 1);
    tab = table('Size', [nA 5], 'VariableTypes', {'string', 'double', 'double', 'double', 'double'}, ...
                'VariableNames', {'Animal', 'n', 'median', 'q1', 'q3'});
    for ai = 1:nA
        y = values{ai, gi};
        q = nan(1, 3);
        if ~isempty(y), q = quantile(y, [0.25 0.5 0.75]); end
        tab(ai, :) = {animals{ai}, numel(y), q(2), q(1), q(3)};
        line = sprintf('%s: median = %.3f, IQR = [%.3f, %.3f], n = %d', animals{ai}, q(2), q(1), q(3), numel(y));
        if isempty(y), line = sprintf('%s: n = 0', animals{ai}); end
        text(ax, 0.02, 0.90 - (ai - 1) * 0.05, line, 'FontName', 'Courier', ...
            'FontSize', opts.FontSize, 'Interpreter', 'none');
    end
    perLabel(gi).perAnimal = tab;
end

d = struct('values', {values}, 'perLabel', perLabel, 'counts', counts, 'animals', {animals}, ...
           'labels', {labels}, 'typeTxt', typeTxt, 'fig', fig, 'summaryFig', summaryFig);
end


function n = countsPerAnimal(T, animals)
n = zeros(numel(animals), 1);
for ai = 1:numel(animals)
    n(ai) = nnz(string(T.Animal) == animals{ai});
end
end

function yl = percentileLimits(y)
y = y(~isnan(y));
if isempty(y), yl = [0 1]; return; end
a = prctile(y, [1 99]);
if a(1) == a(2)
    yl = a + [-1 1] * max(1, abs(a(1)) * 0.1);
else
    yl = a + [-1 1] * 0.05 * (a(2) - a(1));
end
end

function violin(ax, x0, y, color)
% half violin on the left side of x0, from a kernel density estimate
if numel(y) < 5, return; end
[f, yy] = ksdensity(y, 'NumPoints', 128);
if max(f) <= 0, return; end
xv = x0 - 0.15 * f / max(f);
patch(ax, [xv fliplr(repmat(x0, 1, numel(yy)))], [yy fliplr(yy)], color, ...
      'FaceAlpha', 0.12, 'EdgeColor', 'none');
end

function boxWithWhiskers(ax, x0, y, color)
% IQR box, median line, 10th-90th percentile whiskers and small ticks at q1 and q3
q = quantile(y, [0.25 0.5 0.75]);
w = 0.18;
patch('Parent', ax, 'XData', x0 + [-1 1 1 -1] * w / 2, 'YData', [q(1) q(1) q(3) q(3)], ...
      'FaceColor', [1 1 1], 'FaceAlpha', 0.90, 'EdgeColor', color, 'LineWidth', 1.8);
plot(ax, x0 + [-1 1] * w / 2, [q(2) q(2)], '-', 'Color', color, 'LineWidth', 2.4);
p = prctile(y, [10 90]);
plot(ax, [x0 x0], p, '-', 'Color', color, 'LineWidth', 1.5);
plot(ax, x0 + [-1 1] * 0.12, [p(1) p(1)], '-', 'Color', color, 'LineWidth', 1.8);
plot(ax, x0 + [-1 1] * 0.12, [p(2) p(2)], '-', 'Color', color, 'LineWidth', 1.8);
tx = x0 + w / 2 + 0.03;
plot(ax, [tx tx + 0.03], [q(1) q(1)], '-', 'Color', color, 'LineWidth', 1.0);
plot(ax, [tx tx + 0.03], [q(3) q(3)], '-', 'Color', color, 'LineWidth', 1.0);
end

function s = listText(v)
if isempty(v), s = 'all'; else, s = strjoin(string(v), ','); end
end
