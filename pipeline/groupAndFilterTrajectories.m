function cleaned = groupAndFilterTrajectories(results, opts)
% splits the kalman tracks into linear and nonlinear ones and labels every track
% as real, suspicious or fake
%
%   cleaned = groupAndFilterTrajectories(results)
%   cleaned = groupAndFilterTrajectories(results, opts)
%
%   results : output of processExtremas
%   opts    : .R2thresh   (0.95) a track is linear if a line fits its amplitude profile with R2 >= this
%             .corrThresh (0.7)  amplitude correlation above which an overlapping track is fake
%
%   cleaned.nonlinearTracks / cleaned.linearTracks, each with
%       tracksCombined, statsCombined          all tracks of the group and their per-frame table
%       tracksPos/Neg, statsPos/Neg            same, split by polarity
%       realwaves, fakewaves, suspiciouswaves  tracks of each label
%       realStats, fakeStats, suspStats        per-frame tables of each label
%       trackIdx                               index of the tracks in results.kalmanTracks
%   cleaned.signal, cleaned.displaySignal      copied from results
%
% the labels (per group and per polarity):
%   small tracks (mean |amplitude| below the 25th percentile) that overlap in time with a track
%   of the opposite polarity are fake if the two amplitudes correlate (>= corrThresh), because
%   then they are most likely a filtering artifact of the other wave, and suspicious otherwise.
%   large tracks (above the 75th percentile) are also suspicious. everything else is real.

if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'R2thresh'),   opts.R2thresh   = 0.95; end
if ~isfield(opts, 'corrThresh'), opts.corrThresh = 0.7;  end

tracks = results.kalmanTracks;
feat   = sortrows(results.allFeatures, {'TrackID', 'Frame'});
N      = numel(tracks);

% linear = amplitude profile close to a straight line
R2      = cellfun(@(tr) linearFitR2(tr.amplitude(:)), tracks);
linIdx  = find(R2(:) >= opts.R2thresh);
keepIdx = setdiff(1:N, linIdx);

cleaned.nonlinearTracks = classifyGroup(tracks(keepIdx), keepIdx, ...
    feat(ismember(feat.TrackID, keepIdx), :), opts.corrThresh);
cleaned.linearTracks = classifyGroup(tracks(linIdx), linIdx, ...
    feat(ismember(feat.TrackID, linIdx), :), opts.corrThresh);

fprintf('\nnonlinear tracks: %d real, %d suspicious, %d fake\n', ...
    numel(cleaned.nonlinearTracks.realwaves), numel(cleaned.nonlinearTracks.suspiciouswaves), ...
    numel(cleaned.nonlinearTracks.fakewaves));
fprintf('linear tracks:    %d real, %d suspicious, %d fake\n', ...
    numel(cleaned.linearTracks.realwaves), numel(cleaned.linearTracks.suspiciouswaves), ...
    numel(cleaned.linearTracks.fakewaves));

cleaned.signal        = results.signal;
cleaned.displaySignal = results.displaySignal;
end


function g = classifyGroup(tracks, trackIdx, feat, corrThresh)
M       = numel(tracks);
types   = cellfun(@(t) t.type, tracks)';
meanAmp = cellfun(@(t) mean(abs(t.amplitude)), tracks)';

% small and large tracks, separately for peaks and troughs
smallPos = prctile(meanAmp(types == 1), 25);   largePos = prctile(meanAmp(types == 1), 75);
smallNeg = prctile(meanAmp(types == -1), 25);  largeNeg = prctile(meanAmp(types == -1), 75);
isPeak  = types == 1;
isSmall = (isPeak & meanAmp < smallPos) | (~isPeak & meanAmp < smallNeg);
isLarge = (isPeak & meanAmp >= largePos) | (~isPeak & meanAmp >= largeNeg);
isSmall = reshape(isSmall, M, 1);
isLarge = reshape(isLarge, M, 1);

% small tracks against every overlapping track of the opposite polarity
isFake = false(M, 1);
isSusp = false(M, 1);
for i = find(isSmall)'
    for j = find(types == -types(i))'
        [ov, i1, i2] = overlap(tracks{i}.frames, tracks{j}.frames);
        if ~ov, continue; end
        a1 = tracks{i}.amplitude(i1);
        a2 = tracks{j}.amplitude(i2);
        r  = NaN;
        if numel(a1) > 1 && numel(a2) > 1
            C = corrcoef(a1, a2);
            r = C(1, 2);
        end
        if r >= corrThresh
            isFake(i) = true;
        else
            isSusp(i) = true;
        end
    end
end
isSusp   = (isSusp | isLarge) & ~isFake;
fakeI    = find(isFake);
suspI    = find(isSusp);
realOnly = find(~isFake & ~isSusp);

% label column of the per-frame table
label = repmat("Real", M, 1);
label(fakeI) = "Fake";
label(suspI) = "Suspicious";
[~, loc] = ismember(feat.TrackID, trackIdx);
feat.Label = label(loc);

g.tracksCombined  = tracks;
g.statsCombined   = feat;
g.tracksPos       = tracks(types == 1);
g.tracksNeg       = tracks(types == -1);
g.statsPos        = feat(feat.Type == 1, :);
g.statsNeg        = feat(feat.Type == -1, :);
g.realwaves       = tracks(realOnly);
g.fakewaves       = tracks(fakeI);
g.suspiciouswaves = tracks(suspI);
g.realStats       = feat(ismember(feat.TrackID, trackIdx(realOnly)), :);
g.fakeStats       = feat(ismember(feat.TrackID, trackIdx(fakeI)), :);
g.suspStats       = feat(ismember(feat.TrackID, trackIdx(suspI)), :);
g.trackIdx        = trackIdx;
end


function [ov, i1, i2] = overlap(f1, f2)
% frames two tracks have in common, as masks on each track
common = intersect(f1, f2);
ov = ~isempty(common);
i1 = ismember(f1, common);
i2 = ismember(f2, common);
end


function R2 = linearFitR2(amp)
% goodness of a straight line fit to the amplitude profile (NaN for one frame)
if numel(amp) < 2
    R2 = NaN;
    return
end
x     = (1:numel(amp))';
p     = polyfit(x, amp, 1);
SSres = sum((amp - polyval(p, x)).^2);
SStot = sum((amp - mean(amp)).^2);
R2    = 1 - SSres / SStot;
end
