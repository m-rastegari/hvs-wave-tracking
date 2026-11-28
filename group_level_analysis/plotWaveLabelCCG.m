function [ccg4, lagAxis_ms, Spec, LagMs, Fpeak] = plotWaveLabelCCG(merged, varargin)
% cross-correlograms between the wave groups and their spectra, thesis figures 30 and 31
%
%   [ccg4, lagAxis_ms, Spec, LagMs, Fpeak] = plotWaveLabelCCG(merged, 'Name', value, ...)
%
%   merged  : one animal, from mergeSessions
%   options : 'Phase'      'peak' (default), 'start' or 'end': which time of the tracks is used
%             'TrackType'  'nonlinear' (default), 'linear' or 'both'
%             'EdgeFlag'   [] (all), 0 or 1
%             'AlphaMax'   [] or keep only Alpha < AlphaMax
%             'Polarity'   'both' (default), 'positive' or 'negative' (PeakPolarity)
%             'PolarityOverlay'  false, true adds the auto-CCG power of peaks and troughs
%             'Fs'         651.0417 Hz, 'fBand' [5 25] Hz
%
% the events of every group (s, l, g, b) are binned in 10 ms bins, CCG lags are +-300 ms,
% scaled so that 1 is chance (lab_tools/CCG). the spectrum of each CCG (hann window, mean
% removed, the zero-lag bin replaced by its neighbours) gives the main frequency f* in the
% band, and the phase at f* gives the lag between the two groups.
%
%   ccg4(:, i, j)  CCG of group j relative to group i, NaN if a group has no events
%   Spec{i, j}     spectrum (f, mag, phi, fpk, lag_ms), LagMs and Fpeak: lag and f* per pair

p = inputParser;
addParameter(p, 'Phase', 'peak');
addParameter(p, 'TrackType', 'nonlinear');
addParameter(p, 'EdgeFlag', []);
addParameter(p, 'AlphaMax', []);
addParameter(p, 'Polarity', 'both');
addParameter(p, 'PolarityOverlay', false);
addParameter(p, 'Fs', 651.0417);
addParameter(p, 'fBand', [5 25]);
parse(p, varargin{:});
opt = p.Results;
Fs  = opt.Fs;

labels = {'s', 'l', 'g', 'b'};
nG = 4;
binSize  = round(0.01 * Fs);       % ~10 ms
halfBins = 30;                     % +-300 ms

% the tracks and the selected time of each one
switch opt.TrackType
    case 'nonlinear', T = merged.nonlinearTracks.TrackFeatRealSusp;
    case 'linear',    T = merged.linearTracks.TrackFeatRealSusp;
    case 'both',      T = [merged.nonlinearTracks.TrackFeatRealSusp; merged.linearTracks.TrackFeatRealSusp];
end
if ~isempty(opt.EdgeFlag), T = T(T.EdgeFlag == opt.EdgeFlag, :); end
if ~isempty(opt.AlphaMax), T = T(T.Alpha < opt.AlphaMax, :); end
switch opt.Polarity
    case 'positive', T = T(T.PeakPolarity == 1, :);
    case 'negative', T = T(T.PeakPolarity == -1, :);
end
switch opt.Phase
    case 'start', times = T.StartTime;
    case 'peak',  times = T.PeakTime;
    case 'end',   times = T.EndTime;
end
[~, group] = ismember(string(T.WaveLabel), labels);
keep = group > 0 & isfinite(times);
times = times(keep);
group = group(keep);
polarity = T.PeakPolarity(keep);

% CCG of the groups that have events, NaN for the others
lagAxis_ms = 1000 * (-halfBins:halfBins)' * binSize / Fs;
ccg4 = nan(2 * halfBins + 1, nG, nG);
present = unique(group)';
if ~isempty(present)
    c = CCG(round(times * Fs), group, binSize, halfBins, Fs, present, 'scale');
    ccg4(:, present, present) = c;
end

% spectra
nBin = numel(lagAxis_ms);
dt   = mean(diff(lagAxis_ms)) / 1000;
fAll = (0:nBin-1) / (nBin * dt);
iPos = 1:floor(nBin / 2) + 1;
f    = fAll(iPos);
win  = 0.5 - 0.5 * cos(2 * pi * (0:nBin-1)' / (nBin - 1));      % hann
Spec  = cell(nG, nG);
LagMs = nan(nG, nG);
Fpeak = nan(nG, nG);
relation = repmat({''}, nG, nG);
for i = 1:nG
    for j = 1:nG
        if any(isnan(ccg4(:, i, j)))
            Spec{i, j} = struct('f', f, 'mag', nan(size(f)), 'phi', nan(size(f)), 'fpk', NaN, ...
                                'phipk', NaN, 'lag_ms', NaN, 'ok', false);
            relation{i, j} = 'no data for this pair';
            continue
        end
        Spec{i, j} = ccgSpectrum(ccg4(:, i, j), lagAxis_ms, f, iPos, opt.fBand, win);
        Fpeak(i, j) = Spec{i, j}.fpk;
        LagMs(i, j) = Spec{i, j}.lag_ms;
        relation{i, j} = lagText(labels{i}, labels{j}, Spec{i, j});
    end
end

titleTag = sprintf('Alpha<%s, EdgeFlag=%s, Linear=%s, Polarity=%s', numText(opt.AlphaMax, '%.3g', 'Inf'), ...
    numText(opt.EdgeFlag, '%d', 'both'), opt.TrackType, opt.Polarity);
animal = merged.meta.animal;

%% figure 30: CCG of every pair of groups
fig = figure('Color', 'w', 'Name', [animal ' - CCG by wave label'], 'Position', [100 100 1100 900]);
tl = tiledlayout(fig, nG, nG, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s | CCG by WaveLabel (%s only) | %s', animal, opt.Phase, titleTag), 'FontWeight', 'bold');
for i = 1:nG
    for j = 1:nG
        ax = nexttile;  hold(ax, 'on');  grid(ax, 'on');
        if any(isnan(ccg4(:, i, j)))
            xlim(ax, [0 1]);  ylim(ax, [0 1]);
            text(ax, 0.5, 0.5, 'no data', 'HorizontalAlignment', 'center');
            axis(ax, 'off');
            continue
        end
        plot(ax, lagAxis_ms, ccg4(:, i, j), 'LineWidth', 1.2);
        xline(ax, 0, ':');
        if i == nG, xlabel(ax, 'Lag (ms)'); end
        if j == 1,  ylabel(ax, 'Scaled coincidence (x chance)'); end
        title(ax, pairTitle(labels, i, j, Fpeak, LagMs), 'Interpreter', 'none', 'FontSize', 9);
        legend(ax, {'CCG', relation{i, j}}, 'Location', 'best', 'Box', 'off');
    end
end

%% figure 31: spectrum of every CCG
fig = figure('Color', 'w', 'Name', [animal ' - CCG spectra'], 'Position', [150 150 1100 900]);
tl = tiledlayout(fig, nG, nG, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s | Spectrum of CCG (%s only) | %s', animal, opt.Phase, titleTag), 'FontWeight', 'bold');
for i = 1:nG
    for j = 1:nG
        ax = nexttile;  hold(ax, 'on');  grid(ax, 'on');
        S = Spec{i, j};
        plot(ax, S.f, S.mag, 'LineWidth', 1.2);
        xline(ax, opt.fBand(1), ':');  xline(ax, opt.fBand(2), ':');
        leg = {'Spectrum', sprintf('Band %g-%g Hz', opt.fBand)};
        if isfinite(S.fpk)
            xline(ax, S.fpk, '--');
            leg{end+1} = 'peak f*'; %#ok<AGROW>
        end
        xlim(ax, [0, min(50, max(S.f))]);
        if i == nG, xlabel(ax, 'Frequency (Hz)'); end
        if j == 1,  ylabel(ax, 'CCG spectrum amplitude (a.u.)'); end
        title(ax, pairTitle(labels, i, j, Fpeak, LagMs), 'Interpreter', 'none', 'FontSize', 9);
        leg{end+1} = relation{i, j}; %#ok<AGROW>
        legend(ax, leg, 'Location', 'best', 'Box', 'off');
    end
end

%% power of the auto-CCGs
figure('Color', 'w', 'Name', [animal ' - auto-CCG power'], 'Position', [200 200 850 520]);
hold on;  grid on;
title(sprintf('%s | Power spectra of auto-CCGs (%s only) | %s', animal, opt.Phase, titleTag), 'FontWeight', 'bold');
leg = {};
for k = 1:nG
    plot(Spec{k, k}.f, Spec{k, k}.mag.^2, 'LineWidth', 1.6);
    leg{end+1} = sprintf('%s (f* %s Hz)', labels{k}, numText(Fpeak(k, k), '%.1f', '-')); %#ok<AGROW>
end
xline(opt.fBand(1), ':');  xline(opt.fBand(2), ':');
xlim([0, min(50, max(f))]);
xlabel('Frequency (Hz)');  ylabel('Power (a.u.)');
if ~isempty(leg), legend(leg, 'Location', 'best', 'Box', 'off'); end

%% optional: auto-CCG power of peaks and troughs separately
if opt.PolarityOverlay
    figure('Color', 'w', 'Name', [animal ' - auto-CCG power by polarity'], 'Position', [240 240 950 720]);
    tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s | Auto-CCG power by polarity (%s only)', animal, opt.Phase), 'FontWeight', 'bold');
    polColor = [0 0.4470 0.7410; 0.8500 0.3250 0.0980];
    polName  = {'Positive (+1)', 'Negative (-1)'};
    for k = 1:nG
        ax = nexttile;  hold(ax, 'on');  grid(ax, 'on');
        leg = {};
        for pp = 1:2
            sel = group == k & polarity == 3 - 2 * pp;     % +1, then -1
            if ~any(sel), continue; end
            c = CCG(round(times(sel) * Fs), k * ones(nnz(sel), 1), binSize, halfBins, Fs, k, 'scale');
            S = ccgSpectrum(c, lagAxis_ms, f, iPos, opt.fBand, win);
            plot(ax, S.f, S.mag.^2, 'LineWidth', 1.5, 'Color', polColor(pp, :));
            leg{end+1} = polName{pp}; %#ok<AGROW>
        end
        xline(ax, opt.fBand(1), ':');  xline(ax, opt.fBand(2), ':');
        xlim(ax, [0 min(50, max(f))]);
        xlabel(ax, 'Frequency (Hz)');  ylabel(ax, 'Power (a.u.)');
        title(ax, sprintf('Label %s', labels{k}), 'Interpreter', 'none');
        if ~isempty(leg), legend(ax, leg, 'Location', 'best', 'Box', 'off'); end
    end
end
end


function S = ccgSpectrum(c, lagAxis_ms, f, iPos, fBand, win)
% one-sided spectrum of a CCG, the strongest frequency in the band and the lag from its phase
c = c(:);
[~, i0] = min(abs(lagAxis_ms));
if i0 > 1 && i0 < numel(c)
    c(i0) = mean(c([i0 - 1, i0 + 1]));     % the zero-lag bin has the coincident events
end
X   = fft((c - mean(c)) .* win);
X   = X(iPos);
mag = abs(X);
phi = angle(X);
inBand = f >= fBand(1) & f <= fBand(2);
S = struct('f', f, 'mag', mag, 'phi', phi, 'fpk', NaN, 'phipk', NaN, 'lag_ms', NaN, 'ok', any(inBand));
if S.ok
    m = mag;
    m(~inBand) = -inf;
    [~, k] = max(m);
    S.fpk   = f(k);
    S.phipk = phi(k);
    if S.fpk > 0
        S.lag_ms = -S.phipk / (2 * pi * S.fpk) * 1000;
    end
end
end

function s = lagText(a, b, S)
if ~S.ok || ~isfinite(S.lag_ms)
    s = 'no spindle-band peak';
elseif S.lag_ms > 0
    s = sprintf('%s lags %s (+%.1f ms)', b, a, S.lag_ms);
elseif S.lag_ms < 0
    s = sprintf('%s leads %s (%.1f ms)', b, a, S.lag_ms);
else
    s = '0 ms (instantaneous)';
end
end

function s = pairTitle(labels, i, j, Fpeak, LagMs)
s = sprintf('%s -> %s | f* %s Hz, lag %s', labels{i}, labels{j}, numText(Fpeak(i, j), '%.1f', '-'), ...
            numText(LagMs(i, j), '%+.1f ms', '-'));
end

function s = numText(x, fmt, alt)
if isempty(x) || ~isfinite(x), s = alt; else, s = sprintf(fmt, x); end
end
