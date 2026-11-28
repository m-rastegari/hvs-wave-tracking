function results = addFeatures(cleaned, tracking, Fs)
% adds the per-frame and per-track features to the output of groupAndFilterTrajectories
%
%   results = addFeatures(cleaned, tracking, Fs)
%
%   cleaned  : output of groupAndFilterTrajectories
%   tracking : output of processExtremas (only kalmanTracks is used)
%   Fs       : sampling rate (Hz)
%
% for nonlinearTracks and linearTracks:
%   - tracks shorter than 5 frames are moved to shortwaves_dur (too short to be part of an hvs)
%   - the per-frame tables (statsCombined, statsPos, statsNeg, realStats, fakeStats, suspStats)
%     get the derivatives of the amplitude and some of the track features
%   - TrackFeatCombined: one row per track with all the features, and its subsets
%     TrackFeatPos/Neg (polarity), TrackFeatReal/Fake/Susp and TrackFeatRealSusp (real + suspicious)
%
% the features (see chapter 2.6 of the thesis)
%   amplitude   AmplitudeProfile, MeanAmplitude, AmplitudeRangeSigned (max - min), derivatives,
%               Slope and R2 of a line fit, RiseSlope/DecaySlope/TrendSlope around the apex,
%               Alpha (peak time fraction: where the apex is, 0 = first frame, 1 = last),
%               Beta = 1 - Alpha, NumCycles, IsMonotonic
%   kinematics  TravelDistance (electrodes) and TravelDistance_mm from start to end,
%               Speed_mm_s = TravelDistance_mm / ((Duration-1)/Fs), StartEndDirection_deg_360,
%               PathLen_mm, Straightness (net displacement / path length), IsMoving, ActiveElectrodes
%   location    EdgeFlag (start or end on the border), EdgeOuter (start on the border), EdgeGap
%               (start next to the gap), QStart/QEnd (quadrant 1..4), StayedSingleQuadrant,
%               TBCrossings (crossings between top and bottom quadrants)
%   WaveLabel   s = stationary (one electrode), l = local (same start and end quadrant),
%               g = global (different quadrants), b = bouncing (goes to the other quadrant
%               and comes back, i.e. more than one top/bottom crossing)
%
% tracks never cross between the hemispheres (the kalman tracking does not allow it),
% so there are no left/right crossings to count.

minDur = 5;                 % frames, shorter tracks go to shortwaves_dur

for grp = {'nonlinearTracks', 'linearTracks'}
    cleaned.(grp{1}) = groupFeatures(cleaned.(grp{1}), tracking.kalmanTracks, Fs, minDur);
end
results = cleaned;

fprintf('\n');
for grp = {'nonlinearTracks', 'linearTracks'}
    g = results.(grp{1});
    fprintf('%s: %d real, %d suspicious, %d fake detections, duration %d-%d frames (median %.1f), %d monotonic / %d non-monotonic tracks\n', ...
        grp{1}, height(g.realStats), height(g.suspStats), height(g.fakeStats), ...
        min(g.statsCombined.Duration), max(g.statsCombined.Duration), median(g.statsCombined.Duration), ...
        sum(g.TrackFeatCombined.IsMonotonic == 1), sum(g.TrackFeatCombined.IsMonotonic == 0));
end
end


function g = groupFeatures(g, kalmanTracks, Fs, minDur)
frameTables = {'statsCombined', 'statsPos', 'statsNeg', 'realStats', 'fakeStats', 'suspStats'};
trackTables = {'TrackFeatCombined', 'TrackFeatPos', 'TrackFeatNeg', 'TrackFeatReal', ...
               'TrackFeatFake', 'TrackFeatSusp', 'TrackFeatRealSusp'};

%% 1. features that come straight from the kalman tracks
trackIDs = unique(g.statsCombined.TrackID);
tf = trackLevelFeatures(kalmanTracks(trackIDs));

%% 2. too short tracks are kept apart
[~, ~, ic]  = unique(g.statsCombined.TrackID);
nFrames     = accumarray(ic, 1);
shortIDs    = trackIDs(nFrames < minDur);
if ~isempty(shortIDs)
    sw.tracksCombined = kalmanTracks(shortIDs);
    for name = frameTables
        T = g.(name{1});
        sw.(name{1}) = T(ismember(T.TrackID, shortIDs), :);
        g.(name{1})  = T(~ismember(T.TrackID, shortIDs), :);
    end
    for name = trackTables
        sw.(name{1}) = table();
    end
    g.shortwaves_dur = sw;
end
keep     = ~ismember(trackIDs, shortIDs);
trackIDs = trackIDs(keep);
tf       = structfun(@(x) x(keep), tf, 'UniformOutput', false);

%% 3. per-frame tables: amplitude derivatives and some track features on every row
for name = frameTables
    g.(name{1}) = addFrameColumns(g.(name{1}), trackIDs, tf);
end

%% 4. one row per track
T = trackTable(g.statsCombined, kalmanTracks, trackIDs, tf);
elapsed_s = (T.Duration - 1) / Fs;
elapsed_s(elapsed_s <= 0) = NaN;     % no speed for a single frame
T.Speed_mm_s = T.TravelDistance_mm ./ elapsed_s;

%% 5. the per-frame features that are constant within a track
T = addTrackConstants(T, g.statsCombined);

g.TrackFeatCombined = T;
g.TrackFeatPos      = T(T.Type == 1, :);
g.TrackFeatNeg      = T(T.Type == -1, :);
realIDs = unique(g.realStats.TrackID);
fakeIDs = unique(g.fakeStats.TrackID);
suspIDs = unique(g.suspStats.TrackID);
g.TrackFeatReal     = T(ismember(T.TrackID, realIDs), :);
g.TrackFeatFake     = T(ismember(T.TrackID, fakeIDs), :);
g.TrackFeatSusp     = T(ismember(T.TrackID, suspIDs), :);
g.TrackFeatRealSusp = T(ismember(T.TrackID, union(realIDs, suspIDs)), :);
g.realSuspStats     = [g.realStats; g.suspStats];

% the per-track tables were made from statsCombined, keep the empty ones as they are
for name = trackTables(2:end)
    if isempty(g.(name{1}))
        g.(name{1}) = T([], 1:width(T) - numel(trackConstantNames()));
    end
end
end


function tf = trackLevelFeatures(tracks)
n = numel(tracks);
tf.EdgeFlag             = zeros(n, 1);
tf.AmplitudeRangeSigned = nan(n, 1);
tf.TravelDistance       = nan(n, 1);     % in electrodes
tf.TravelDistance_mm    = nan(n, 1);
tf.IsMoving             = zeros(n, 1);
tf.NumCycles            = nan(n, 1);
tf.IsMonotonic          = zeros(n, 1);
tf.QStart               = nan(n, 1);
tf.QEnd                 = nan(n, 1);
tf.StayedSingleQuadrant = false(n, 1);
tf.QStay                = nan(n, 1);
tf.TBCrossings          = zeros(n, 1);
tf.FirstTB_Q            = strings(n, 1);
tf.PrimaryJump_Q        = strings(n, 1);
tf.ActiveElectrodes     = nan(n, 1);

for k = 1:n
    tr  = tracks{k};
    amp = tr.amplitude(:);
    pos = tr.positions;

    % start / end on the border of the array
    ends = pos([1 end], :);
    tf.EdgeFlag(k) = any(ends(:) == 1 | ends(:) == 16);

    tf.QStart(k) = quadrant(pos(1, :));
    tf.QEnd(k)   = quadrant(pos(end, :));
    q = quadrantCrossings(pos);
    for f = fieldnames(q)'
        tf.(f{1})(k) = q.(f{1});
    end

    tf.TravelDistance(k)    = sqrt((pos(end, 1) - pos(1, 1))^2 + (pos(end, 2) - pos(1, 2))^2);
    tf.IsMoving(k)          = tf.TravelDistance(k) > 0;
    d_mm                    = tr.positions_mm(end, :) - tr.positions_mm(1, :);
    tf.TravelDistance_mm(k) = hypot(d_mm(1), d_mm(2));
    tf.ActiveElectrodes(k)  = size(unique(pos, 'rows'), 1);
    tf.AmplitudeRangeSigned(k) = max(amp) - min(amp);

    % monotonic amplitude, otherwise count the cycles (peaks of a peak track, troughs of a trough track)
    dAmp = diff(amp);
    if all(dAmp >= 0) || all(dAmp <= 0)
        tf.IsMonotonic(k) = 1;
    else
        [~, locs] = findpeaks(tr.type * amp);
        tf.NumCycles(k) = numel(locs);
    end
end
end


function T = addFrameColumns(T, trackIDs, tf)
% amplitude derivatives (within each track) and the track features on every row
n = height(T);
[~, loc] = ismember(T.TrackID, trackIDs);
d1 = nan(n, 1);
d2 = nan(n, 1);
[~, first] = unique(T.TrackID);
last = [first(2:end) - 1; n];
for b = 1:numel(first)
    rows = first(b):last(b);
    amp  = T.Amplitude(rows);
    if numel(rows) >= 2, d1(rows) = [NaN; diff(amp)]; end
    if numel(rows) >= 3, d2(rows) = [NaN; NaN; diff(amp, 2)]; end
end
T.FirstDerivative      = d1;
T.SecondDerivative     = d2;
T.EdgeFlag             = tf.EdgeFlag(loc);
T.AmplitudeRangeSigned = tf.AmplitudeRangeSigned(loc);
T.TravelDistance       = tf.TravelDistance(loc);
T.IsMoving             = tf.IsMoving(loc);
T.NumCycles            = tf.NumCycles(loc);
T.IsMonotonic          = tf.IsMonotonic(loc);
T.QStart               = tf.QStart(loc);
T.QEnd                 = tf.QEnd(loc);
end


function T = trackTable(stats, kalmanTracks, trackIDs, tf)
% one row per track, from the per-frame table (rows of a track are consecutive)
assert(issorted(stats.TrackID), 'statsCombined has to be sorted by TrackID');
M = numel(trackIDs);
[~, first] = unique(stats.TrackID);
last = [first(2:end) - 1; height(stats)];

[Type, Duration, MeanAmplitude, MeanFirstDeriv, MeanSecondDeriv, Slope, R2, Direction, ...
    Alpha, PeakFrame, PeakPolarity, PeakTimeMax_frac, PeakFrameMax, ...
    PeakTimeMin_frac, PeakFrameMin] = deal(nan(M, 1));
[Frame, AmplitudeProfile, Position, FirstDerivative, SecondDerivative] = deal(cell(M, 1));

for i = 1:M
    rows = first(i):last(i);
    amp  = stats.Amplitude(rows);
    N    = numel(amp);
    AmplitudeProfile{i} = amp;
    Position{i}         = [stats.RowVals(rows), stats.ColVals(rows)];
    Frame{i}            = kalmanTracks{trackIDs(i)}.frames(:);
    Type(i)             = stats.Type(rows(1));
    Duration(i)         = N;

    % apex = frame farthest from the first amplitude (peak of a positive wave, trough of a
    % negative one, whatever the label). Alpha is where it is in the track, from 0 to 1
    den = max(N - 1, 1);
    [~, iMax]  = max(amp);
    [~, iMin]  = min(amp);
    [~, iApex] = max(abs(amp - amp(1)));
    PeakTimeMax_frac(i) = (iMax - 1) / den;   PeakFrameMax(i) = Frame{i}(iMax);
    PeakTimeMin_frac(i) = (iMin - 1) / den;   PeakFrameMin(i) = Frame{i}(iMin);
    Alpha(i)            = (iApex - 1) / den;  PeakFrame(i)    = Frame{i}(iApex);
    [~, iAbs] = max(abs(amp));
    PeakPolarity(i) = sign(amp(iAbs));

    % start -> end direction, 0 deg = towards higher column, 90 deg = towards higher row
    pos  = Position{i};
    dRow = pos(end, 1) - pos(1, 1);
    dCol = pos(end, 2) - pos(1, 2);
    if dRow ~= 0 || dCol ~= 0
        Direction(i) = mod(rad2deg(atan2(dRow, dCol)), 360);
    end

    fd = [NaN; diff(amp)];
    sd = [NaN; NaN; diff(amp, 2)];
    FirstDerivative{i}  = fd;
    SecondDerivative{i} = sd;
    MeanFirstDeriv(i)   = mean(fd, 'omitnan');
    MeanSecondDeriv(i)  = mean(sd, 'omitnan');
    MeanAmplitude(i)    = mean(amp, 'omitnan');

    if N > 1
        x = (1:N)';
        p = polyfit(x, amp, 1);
        Slope(i) = p(1);
        SSres = sum((amp - polyval(p, x)).^2);
        SStot = sum((amp - mean(amp)).^2);
        if SStot > 0, R2(i) = 1 - SSres / SStot; end
    end
end

Beta = 1 - Alpha;

T = table(trackIDs, Type, Duration, Frame, AmplitudeProfile, Position, ...
          FirstDerivative, SecondDerivative, MeanAmplitude, MeanFirstDeriv, MeanSecondDeriv, ...
          Slope, R2, tf.EdgeFlag, tf.AmplitudeRangeSigned, tf.TravelDistance, tf.IsMoving, ...
          tf.NumCycles, tf.IsMonotonic, tf.QStart, tf.QEnd, tf.StayedSingleQuadrant, tf.QStay, ...
          tf.TBCrossings, tf.FirstTB_Q, tf.PrimaryJump_Q, tf.ActiveElectrodes, Direction, ...
          Alpha, Beta, PeakFrame, PeakPolarity, PeakTimeMax_frac, PeakFrameMax, ...
          PeakTimeMin_frac, PeakFrameMin, tf.TravelDistance_mm, ...
    'VariableNames', {'TrackID', 'Type', 'Duration', 'Frame', 'AmplitudeProfile', 'Position', ...
          'FirstDerivative', 'SecondDerivative', 'MeanAmplitude', 'MeanFirstDeriv', 'MeanSecondDeriv', ...
          'Slope', 'R2', 'EdgeFlag', 'AmplitudeRangeSigned', 'TravelDistance', 'IsMoving', ...
          'NumCycles', 'IsMonotonic', 'QStart', 'QEnd', 'StayedSingleQuadrant', 'QStay', ...
          'TBCrossings', 'FirstTB_Q', 'PrimaryJump_Q', 'ActiveElectrodes', 'StartEndDirection_deg_360', ...
          'Alpha', 'Beta', 'PeakFrame', 'PeakPolarity', 'PeakTimeMax_frac', 'PeakFrameMax', ...
          'PeakTimeMin_frac', 'PeakFrameMin', 'TravelDistance_mm'});

% wave groups from where the track starts and ends (the order matters: a bouncing wave
% also starts and ends in the same quadrant)
label = repmat("g", M, 1);
label(T.QStart == T.QEnd)        = "l";
label(T.ActiveElectrodes == 1)   = "s";
label(ismember(T.PrimaryJump_Q, ["Q1<->Q3", "Q2<->Q4"])) = "b";
T.WaveLabel = label;
end


function names = trackConstantNames()
names = {'EdgeOuter', 'EdgeGap', 'TrendSlope', 'RiseSlope', 'DecaySlope', ...
         'PathLen_mm', 'Straightness'};
end


function T = addTrackConstants(T, stats)
% features from processExtremas that are the same on every frame of a track
[~, first] = unique(stats.TrackID);
[~, loc]   = ismember(T.TrackID, stats.TrackID(first));
for v = trackConstantNames()
    vals = stats.(v{1})(first);
    T.(v{1}) = vals(loc);
end
end


%% quadrants

function q = quadrant(rc)
% 1 = top left, 2 = top right, 3 = bottom left, 4 = bottom right (rows/columns 1-8 and 9-16)
r = rc(1);  c = rc(2);
if     r <= 8 && c <= 8, q = 1;
elseif r <= 8,           q = 2;
elseif c <= 8,           q = 3;
else,                    q = 4;
end
end

function info = quadrantCrossings(pos)
% how a track moves between the quadrants. tracks stay on one hemisphere, so the only
% crossings are between the top (rows 1-8) and the bottom (rows 9-16) quadrants
info = struct('StayedSingleQuadrant', false, 'QStay', 0, 'TBCrossings', 0, ...
              'FirstTB_Q', "none", 'PrimaryJump_Q', "none");

qs     = arrayfun(@(i) quadrant(pos(i, :)), 1:size(pos, 1));
qStart = qs(1);
if all(qs == qStart)
    info.StayedSingleQuadrant = true;
    info.QStay         = qStart;
    info.PrimaryJump_Q = "Q" + qStart;
    return
end

onTop = pos(:, 1) <= 8;
info.TBCrossings = sum(onTop(1:end-1) ~= onTop(2:end));

% first crossing, named by the quadrants
qOther = qStart + 2 * (qStart <= 2) - 2 * (qStart >= 3);   % the quadrant above / below
info.FirstTB_Q = "Q" + qStart + "->Q" + qOther;

% one crossing: a jump to the other quadrant, more than one: back and forth (bouncing)
if info.TBCrossings == 1
    info.PrimaryJump_Q = info.FirstTB_Q;
else
    info.PrimaryJump_Q = "Q" + min(qStart, qOther) + "<->Q" + max(qStart, qOther);
end
end
