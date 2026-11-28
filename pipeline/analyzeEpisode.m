function results = analyzeEpisode(ep)
% the full analysis of one hvs episode
%
%   results = analyzeEpisode(ep)      ep from loadEpisode
%
% preprocessing -> extrema + kalman tracking -> linear/nonlinear and real/suspicious/fake
% -> features. the per-track tables also get the start, apex and end time of every track.

X        = preprocessEpisode(ep.data, ep.fs);
tracking = processExtremas(X, ep.fs);
cleaned  = groupAndFilterTrajectories(tracking);
results  = addFeatures(cleaned, tracking, ep.fs);
results.fs = ep.fs;

for grp = {'nonlinearTracks', 'linearTracks'}
    results.(grp{1}) = addEventTimes(results.(grp{1}), ep.time, ep.name);
end
end


function g = addEventTimes(g, time, name)
% StartTime, PeakTime and EndTime (s) of every track: the time of its first frame,
% of the apex frame and of its last frame
T = g.TrackFeatCombined;
firstFrame = cellfun(@(f) f(1),   T.Frame);
lastFrame  = cellfun(@(f) f(end), T.Frame);
assert(all(firstFrame >= 1 & lastFrame <= numel(time)), '%s: track frames outside the time vector', name);

start_s = time(firstFrame);
peak_s  = time(T.PeakFrame);
end_s   = time(lastFrame);
g.TrackFeatCombined.StartTime = start_s(:);
g.TrackFeatCombined.PeakTime  = peak_s(:);
g.TrackFeatCombined.EndTime   = end_s(:);

for tn = {'TrackFeatPos', 'TrackFeatNeg', 'TrackFeatReal', 'TrackFeatFake', 'TrackFeatSusp', 'TrackFeatRealSusp'}
    TT = g.(tn{1});
    if isempty(TT), continue; end
    [~, loc] = ismember(TT.TrackID, T.TrackID);
    TT.StartTime = start_s(loc);
    TT.PeakTime  = peak_s(loc);
    TT.EndTime   = end_s(loc);
    g.(tn{1}) = TT;
end
end
