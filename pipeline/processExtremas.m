function results = processExtremas(signal, Fs)
% detects the peaks and troughs on every frame and follows them over time with a kalman filter
%
%   results = processExtremas(signal, Fs)
%
%   signal : 16 x 16 x T band-passed lfp (AP x ML x time), every sample is one frame
%   Fs     : sampling rate (Hz)
%
%   results.signal         the input signal
%   results.displaySignal  16 x 19 x T, same signal with 3 NaN columns for the gap between
%                          the hemispheres (only for plotting)
%   results.kalmanTracks   one struct per track: frames, positions (row, col), positions_mm,
%                          states (kalman posterior), P, type (1 peak, -1 trough), amplitude, bankLeft
%   results.allFeatures    one row per track and frame (amplitude, position, start on the edge /
%                          next to the gap, slopes, path length, straightness), track level
%                          values are repeated on every row of the track
%
% steps
%   1. extrema detection on each frame (detectExtrema at the bottom)
%   2. kalman tracking with a constant velocity model on the real array geometry
%      (0.4 mm pitch, 1.2 mm gap between the hemispheres). a detection can only join a track
%      with the same polarity and on the same hemisphere, inside the 95% mahalanobis gate.
%      detections and tracks are matched one to one with the hungarian method (matchpairs)
%   3. every track is labeled accepted / rejected (length, smoothness of the amplitude, spatial contrast)
%   4. per frame and per track features

% settings
stride     = 32;    % kalman time step is dt = stride/Fs (~49 ms). frames are still every sample
maxLink_mm = 2.2;   % a detection farther than this from the predicted position is never linked
minLen     = 5;     % tracks shorter than this (frames) are rejected
corrThr    = 0.7;   % min correlation between the amplitude and its moving average
contThr    = 0.05;  % min spatial contrast (amplitude vs. the neighbours)
smoothWin  = 3;     % moving average window for the amplitude (frames)
halfWin    = 1;     % neighbourhood radius for the contrast (electrodes)

[nRows, nCols, T] = size(signal);
assert(nRows == 16 && nCols == 16, 'signal must be 16 x 16 x T');
dt  = stride / Fs;
geo = arrayGeometry(dt);

%% 1. extrema on every frame, as [row col type] and as [AP_mm ML_mm type]
ext    = cell(T, 1);
ext_mm = cell(T, 1);
for t = 1:T
    ext{t}    = detectExtrema(signal(:, :, t));
    ext_mm{t} = toMillimeter(ext{t}, geo);
end

%% 2. kalman tracking
tracks = {};
for d = 1:size(ext{1}, 1)
    tracks{end+1} = newTrack(ext_mm{1}(d, :), ext{1}(d, 1:2), 1, geo, signal); %#ok<AGROW>
end
for t = 2:T
    tracks = updateTracks(tracks, ext_mm{t}, ext{t}(:, 1:2), t, geo, maxLink_mm, signal);
end

%% 3. accepted / rejected tracks
[accepted, rejected, accID, rejID] = labelTracks(tracks, minLen, corrThr, contThr, ...
                                                 smoothWin, halfWin, signal);

%% 4. features
allFeatures = [featureTable(accepted, accID, true); featureTable(rejected, rejID, false)];

results.signal        = signal;
results.displaySignal = [signal(:, 1:8, :), NaN(nRows, 3, T), signal(:, 9:16, :)];   % 3 blank columns = 1.2 mm gap
results.kalmanTracks  = tracks;
results.allFeatures   = allFeatures;
end


%% detection

function ext = detectExtrema(frame)
% peaks and troughs of one frame as [row col type], type 1 = peak, -1 = trough
% a candidate has to be beyond 15% of the frame max (min), be the extreme one in its
% 8-neighbourhood, and be at least 4 electrodes away from a stronger one of the same type.
% the global max and min of the frame are always kept, so every frame has something to track.
peaks   = LocalMinimaN_euclid(-frame, -0.15 * max(frame(:)), 4, 1, 2);
troughs = LocalMinimaN_euclid( frame,  0.15 * min(frame(:)), 4, 1, 2);

[~, iMax] = max(frame(:));
[~, iMin] = min(frame(:));
[rMax, cMax] = ind2sub(size(frame), iMax);
[rMin, cMin] = ind2sub(size(frame), iMin);
if ~ismember([rMax, cMax], peaks, 'rows'),   peaks   = [peaks;   rMax, cMax]; end
if ~ismember([rMin, cMin], troughs, 'rows'), troughs = [troughs; rMin, cMin]; end

ext = [peaks,   ones(size(peaks, 1), 1);
       troughs, -ones(size(troughs, 1), 1)];
end

function geo = arrayGeometry(dt)
% electrode positions in mm and the kalman matrices for a constant velocity model
pitch  = 0.40;   % mm between electrodes
gap    = 1.20;   % mm between the two hemispheres (columns 8 and 9)
maxVel = 40;     % mm/s, sets the process noise
measSD = 0.30;   % mm, position noise of one detection

% electrode (row, col) -> (AP, ML) in mm, in linear index order of a 16 x 16 grid
[ML, AP] = meshgrid([(0:7) * pitch, (0:7) * pitch + 8 * pitch + gap], (0:15) * pitch);
geo.coords_mm = [AP(:) ML(:)];

% state = [AP ML vAP vML]
geo.F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
sv  = maxVel / 3;
q11 = dt^4 / 4;  q13 = dt^3 / 2;  q33 = dt^2;
geo.Q = sv^2 * [q11 0 q13 0; 0 q11 0 q13; q13 0 q33 0; 0 q13 0 q33];
geo.R = (measSD^2) * eye(2);
geo.pitch_mm = pitch;
geo.gap_mm   = gap;
end

function ext_mm = toMillimeter(ext, geo)
% [row col type] -> [AP_mm ML_mm type]
if isempty(ext)
    ext_mm = [];
    return
end
lin    = sub2ind([16 16], ext(:, 1), ext(:, 2));
ext_mm = [geo.coords_mm(lin, :), ext(:, 3)];
end


%% kalman tracking

function tr = newTrack(det_mm, det_rc, t0, geo, signal)
tr.frames       = t0;
tr.positions_mm = det_mm(1:2);
tr.positions    = det_rc;
tr.states       = [det_mm(1:2) 0 0];       % starts with zero velocity
tr.P            = blkdiag(geo.R, eye(2));
tr.type         = det_mm(3);
tr.amplitude    = signal(det_rc(1), det_rc(2), t0);
tr.bankLeft     = det_rc(2) <= 8;          % the track stays on the hemisphere it started on
end

function tracks = updateTracks(tracks, dets_mm, dets_rc, t, geo, maxLink_mm, signal)
% links the detections of frame t to the tracks that were seen in frame t-1.
% unmatched detections start new tracks, tracks without a match just end.
H       = [1 0 0 0; 0 1 0 0];
chi2Thr = 5.991;     % 95% of a chi-square with 2 dof
nDet    = size(dets_mm, 1);

lastFrame = cellfun(@(tr) tr.frames(end), tracks);
active    = find(t - lastFrame <= 1);

if isempty(active)
    tracks = [tracks, spawnTracks(dets_mm, dets_rc, 1:nDet, t, geo, signal)];
    return
end

% prediction for every active track
nA   = numel(active);
xp   = cell(nA, 1);
Pp   = cell(nA, 1);
pred = zeros(nA, 2);
for a = 1:nA
    tr = tracks{active(a)};
    [xp{a}, Pp{a}] = kfPredict(tr.states(end, :)', tr.P, geo);
    pred(a, :) = xp{a}(1:2)';
end

% cost = squared mahalanobis distance, only for allowed pairs inside the gate
detType = dets_mm(:, 3);
detLeft = dets_rc(:, 2) <= 8;
cost    = inf(nA, nDet);
for a = 1:nA
    tr   = tracks{active(a)};
    cand = find(detType == tr.type & detLeft == tr.bankLeft);
    if isempty(cand), continue; end

    dE   = vecnorm(dets_mm(cand, 1:2) - pred(a, :), 2, 2);
    cand = cand(dE <= maxLink_mm);
    if isempty(cand), continue; end

    S = H * Pp{a} * H' + geo.R;           % innovation covariance
    for j = cand(:)'
        dz = dets_mm(j, 1:2) - pred(a, :);
        m2 = dz / S * dz';                 % squared mahalanobis distance
        if m2 <= chi2Thr
            cost(a, j) = m2;
        end
    end
end

if ~any(isfinite(cost), 'all')
    tracks = [tracks, spawnTracks(dets_mm, dets_rc, 1:nDet, t, geo, signal)];
    return
end

% one to one assignment, pairs outside the gate are never used
bigCost = 1e6;
C = cost;
C(~isfinite(cost)) = bigCost;
pairs = matchpairs(C, bigCost);

assigned = false(nDet, 1);
for p = 1:size(pairs, 1)
    a = pairs(p, 1);
    j = pairs(p, 2);
    if ~isfinite(cost(a, j)), continue; end
    k = active(a);
    [xu, Pu] = kfUpdate(xp{a}, Pp{a}, dets_mm(j, 1:2)', geo);

    tr = tracks{k};
    tr.states(end+1, :)       = xu';
    tr.P                      = Pu;
    tr.frames(end+1)          = t;
    tr.positions_mm(end+1, :) = dets_mm(j, 1:2);
    tr.positions(end+1, :)    = dets_rc(j, :);
    tr.amplitude(end+1)       = signal(dets_rc(j, 1), dets_rc(j, 2), t);
    tracks{k} = tr;
    assigned(j) = true;
end

tracks = [tracks, spawnTracks(dets_mm, dets_rc, find(~assigned)', t, geo, signal)];
end

function newTracks = spawnTracks(dets_mm, dets_rc, idx, t, geo, signal)
newTracks = cell(1, numel(idx));
for n = 1:numel(idx)
    j = idx(n);
    newTracks{n} = newTrack(dets_mm(j, :), dets_rc(j, :), t, geo, signal);
end
end

function [xp, Pp] = kfPredict(x, P, geo)
xp = geo.F * x;
Pp = geo.F * P * geo.F' + geo.Q;
end

function [xu, Pu] = kfUpdate(xp, Pp, z, geo)
H  = [1 0 0 0; 0 1 0 0];
K  = Pp * H' / (H * Pp * H' + geo.R);
xu = xp + K * (z - H * xp);
Pu = (eye(4) - K * H) * Pp;
end


%% accepted / rejected

function [acc, rej, accID, rejID] = labelTracks(tracks, minLen, corrThr, contThr, smoothWin, halfWin, signal)
% a track is accepted if it is long enough, its amplitude is smooth (high correlation
% with its own moving average) and it stands out from its neighbours
acc = {};  rej = {};  accID = [];  rejID = [];
for i = 1:numel(tracks)
    tr = tracks{i};
    ok = false;
    if numel(tr.frames) >= minLen
        amp = tr.amplitude(:);
        r   = corrcoef(amp, movmean(amp, smoothWin));
        ok  = r(1, 2) >= corrThr && spatialContrast(tr, signal, halfWin) >= contThr;
    end
    if ok
        acc{end+1} = tr;  accID(end+1) = i; %#ok<AGROW>
    else
        rej{end+1} = tr;  rejID(end+1) = i; %#ok<AGROW>
    end
end
end

function c = spatialContrast(tr, signal, halfWin)
% mean difference between the track amplitude and its neighbours over the frames,
% signed so that it is positive when a peak is higher (or a trough lower) than the neighbours
[nR, nC, ~] = size(signal);
s = 0;
for j = 1:numel(tr.frames)
    r = tr.positions(j, 1);  c = tr.positions(j, 2);  f = tr.frames(j);
    r0 = max(1, r - halfWin);  r1 = min(nR, r + halfWin);
    c0 = max(1, c - halfWin);  c1 = min(nC, c + halfWin);
    win = signal(r0:r1, c0:c1, f);
    win(r - r0 + 1, c - c0 + 1) = NaN;     % leave the electrode itself out
    nbr = mean(win(:), 'omitnan');
    a   = tr.amplitude(j);
    s   = s + ((tr.type == 1) * (a - nbr) + (tr.type == -1) * (nbr - a));
end
c = s / numel(tr.frames);
end


%% features

function tbl = featureTable(tracks, trackIDs, isAccepted)
% one row per frame of every track
nT = numel(tracks);
[TrackID, Frame, Row, Col, Amplitude, Duration, Type, ...
    EdgeOuter, EdgeGap, Trend, Rise, Decay, PathLen, Straight] = deal(cell(nT, 1));

for k = 1:nT
    tr = tracks{k};
    n  = numel(tr.frames);
    if n == 0, continue; end
    rep = @(x) repmat(x, n, 1);

    TrackID{k}   = rep(trackIDs(k));
    Frame{k}     = tr.frames(:);
    Row{k}       = tr.positions(:, 1);
    Col{k}       = tr.positions(:, 2);
    Amplitude{k} = tr.amplitude(:);
    Duration{k}  = rep(n);
    Type{k}      = rep(tr.type);

    % where the track starts
    r1 = tr.positions(1, 1);  c1 = tr.positions(1, 2);
    EdgeOuter{k} = rep(r1 == 1 || r1 == 16 || c1 == 1 || c1 == 16);
    EdgeGap{k}   = rep(c1 == 8 || c1 == 9);

    % rise, decay and trend slopes (amplitude per frame) around the apex, i.e. the frame
    % farthest from the first amplitude. this does not depend on the polarity of the wave
    a = tr.amplitude(:);
    m = numel(a);
    if m <= 1
        rise = 0;  decay = 0;  trend = 0;
    else
        [~, apex] = max(abs(a - a(1)));
        rise  = (a(apex) - a(1))    / max(apex - 1, 1);
        decay = (a(m)    - a(apex)) / max(m - apex, 1);
        trend = (a(m)    - a(1))    / max(m - 1, 1);
    end
    Rise{k}  = rep(rise);
    Decay{k} = rep(decay);
    Trend{k} = rep(trend);

    % path length and straightness (net displacement / path length)
    pathLen = sum(vecnorm(diff(tr.positions_mm, 1, 1), 2, 2));
    direct  = norm(tr.positions_mm(end, :) - tr.positions_mm(1, :));
    if pathLen < eps && direct < eps
        straight = 1;
    else
        straight = direct / max(pathLen, eps);
    end
    PathLen{k}  = rep(pathLen);
    Straight{k} = rep(straight);
end

col = @(c) vertcat([], c{:});
tbl = table(col(TrackID), col(Frame), col(Amplitude), col(Duration), col(Type), ...
            'VariableNames', {'TrackID', 'Frame', 'Amplitude', 'Duration', 'Type'});
tbl.Accepted     = repmat(isAccepted, height(tbl), 1);
tbl.RowVals      = col(Row);
tbl.ColVals      = col(Col);
tbl.EdgeOuter    = col(EdgeOuter);
tbl.EdgeGap      = col(EdgeGap);
tbl.TrendSlope   = col(Trend);
tbl.RiseSlope    = col(Rise);
tbl.DecaySlope   = col(Decay);
tbl.PathLen_mm   = col(PathLen);
tbl.Straightness = col(Straight);
end
