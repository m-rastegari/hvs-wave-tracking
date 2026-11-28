function statsTbl = plotTrackFeatureHistograms(merged, trackType, varargin)
% distributions of the track features for waves that stay in their start quadrant
% (QStart = QEnd) and waves that end in another quadrant (QStart ~= QEnd). thesis figure 13
%
%   statsTbl = plotTrackFeatureHistograms(merged)
%   statsTbl = plotTrackFeatureHistograms(merged, trackType, 'Name', value, ...)
%
%   merged    : one animal, from mergeSessions
%   trackType : 'nonlinear' (default) or 'linear'
%   options   : 'Features'      columns to plot (default: the ones of the thesis figure)
%               'EdgeFlag'      0, 1 or [0 1] (default, all tracks)
%               'NumBins'       30
%               'Normalization' 'probability' (any histogram normalization)
%
% every panel shows both histograms with their medians, the rank-sum p value
% (benjamini-hochberg corrected over the features) and cliff's delta.
% statsTbl has these numbers for every feature.

if nargin < 2 || isempty(trackType), trackType = 'nonlinear'; end
p = inputParser;
addParameter(p, 'Features', {'Duration', 'AmplitudeRangeSigned', 'TravelDistance_mm', 'Speed_mm_s', ...
    'Alpha', 'RiseSlope', 'DecaySlope', 'Straightness', 'StartEndDirection_deg_360'});
addParameter(p, 'EdgeFlag', [0 1]);
addParameter(p, 'NumBins', 30);
addParameter(p, 'Normalization', 'probability');
parse(p, varargin{:});
features = p.Results.Features;
nBins    = p.Results.NumBins;
normType = p.Results.Normalization;
edgeSel  = unique(p.Results.EdgeFlag(:))';

T = merged.([lower(trackType) 'Tracks']).TrackFeatRealSusp;
if ~isequal(edgeSel, [0 1])
    T = T(ismember(T.EdgeFlag, edgeSel), :);
end
same = T.QStart == T.QEnd;

% values of the two groups and the statistics, per feature
nFeat = numel(features);
x = cell(nFeat, 1);  y = cell(nFeat, 1);
[pRaw, delta, medSame, medDiff, nSame, nDiff] = deal(nan(nFeat, 1));
deltaMag = strings(nFeat, 1);
for k = 1:nFeat
    v = double(T.(features{k}));
    x{k} = v(same  & isfinite(v));
    y{k} = v(~same & isfinite(v));
    nSame(k) = numel(x{k});
    nDiff(k) = numel(y{k});
    if nSame(k) < 2 || nDiff(k) < 2, continue; end
    medSame(k) = median(x{k});
    medDiff(k) = median(y{k});
    pRaw(k)    = ranksum(x{k}, y{k});
    [delta(k), deltaMag(k)] = cliffsDelta(x{k}, y{k});
end
pFDR = fdrBH(pRaw);

statsTbl = table(string(features(:)), nSame, nDiff, medSame, medDiff, pRaw, pFDR, delta, deltaMag, ...
    'VariableNames', {'Feature', 'nSame', 'nDiff', 'MedianSame', 'MedianDiff', 'p_raw', 'p_FDR', ...
                      'Effect', 'EffectMagnitude'});
statsTbl = statsTbl(isfinite(pRaw), :);

% figure
nCols = ceil(sqrt(nFeat));
nRows = ceil(nFeat / nCols);
fig = figure('Color', 'w', 'Name', 'Track feature histograms', 'Units', 'normalized', ...
             'Position', [0.06 0.06 0.88 0.86]);
tl = tiledlayout(fig, nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');
edgeTxt = 'all';
if isscalar(edgeSel), edgeTxt = num2str(edgeSel); end
title(tl, sprintf('%s tracks (EdgeFlag: %s), QStart = QEnd vs QStart ~= QEnd', ...
    trackLabel(trackType), edgeTxt), 'FontWeight', 'bold', 'FontSize', 14);
colors = get(groot, 'defaultAxesColorOrder');

for k = 1:nFeat
    nexttile;  hold on;  grid on;
    name = strrep(features{k}, '_', '\_');
    if isnan(pRaw(k))
        title(sprintf('%s\n(not enough data)', name));
        axis off;
        continue
    end
    allVals = [x{k}; y{k}];
    if all(allVals == allVals(1))
        edges = linspace(allVals(1) - 0.5, allVals(1) + 0.5, nBins + 1);
    else
        edges = linspace(min(allVals), max(allVals), nBins + 1);
    end
    histogram(x{k}, 'BinEdges', edges, 'Normalization', normType, 'FaceColor', colors(1, :), ...
        'FaceAlpha', 0.45, 'EdgeColor', 'none', 'DisplayName', sprintf('QStart = QEnd (n=%d)', nSame(k)));
    histogram(y{k}, 'BinEdges', edges, 'Normalization', normType, 'FaceColor', colors(2, :), ...
        'FaceAlpha', 0.45, 'EdgeColor', 'none', 'DisplayName', sprintf('QStart ~= QEnd (n=%d)', nDiff(k)));
    xline(medSame(k), '-',  'Color', colors(1, :), 'LineWidth', 1.25, 'HandleVisibility', 'off');
    xline(medDiff(k), '--', 'Color', colors(2, :), 'LineWidth', 1.25, 'HandleVisibility', 'off');

    xlabel(name);
    if strcmpi(normType, 'probability'), ylabel('Probability'); else, ylabel(normType); end
    title(name);

    txt = sprintf('n = %d | %d\n\\Delta = %.3f (%s)\nFDR p = %.3g %s', nSame(k), nDiff(k), ...
        delta(k), deltaMag(k), pFDR(k), stars(pFDR(k)));
    xl = xlim;  yl = ylim;
    text(xl(1) + 0.98 * diff(xl), yl(1) + 0.98 * diff(yl), txt, 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 3, ...
        'EdgeColor', [0.8 0.8 0.8], 'FontSize', 9);
    legend('Location', 'best');
    hold off;
end
end


function s = trackLabel(trackType)
if strcmpi(trackType, 'linear'), s = 'Monotonic'; else, s = 'Nonmonotonic'; end
end

function s = stars(p)
if isnan(p),      s = '';
elseif p < 0.001, s = '***';
elseif p < 0.01,  s = '**';
elseif p < 0.05,  s = '*';
else,             s = '';
end
end

function [d, magnitude] = cliffsDelta(x, y)
% P(x > y) - P(x < y), from the counts of the sorted values
n = numel(x);  m = numel(y);
[u, ~, ix] = unique([x(:); y(:)]);
cntX = accumarray(ix(1:n), 1, [numel(u), 1]);
cntY = accumarray(ix(n+1:end), 1, [numel(u), 1]);
cumX = cumsum(cntX);
d = sum(cntY .* ((n - cumX) - [0; cumX(1:end-1)])) / (n * m);
ad = abs(d);                    % thresholds of romano et al. (2006)
if ad < 0.147,     magnitude = "negligible";
elseif ad < 0.33,  magnitude = "small";
elseif ad < 0.474, magnitude = "medium";
else,              magnitude = "large";
end
end
