function [T_linear_all, T_nonlinear_all] = buildMasterTables(mergedDir, animals, outFile)
% one table with the real + suspicious tracks of all animals, for linear (monotonic)
% and for nonlinear (nonmonotonic) tracks. the group level figures start from these.
%
%   [T_linear_all, T_nonlinear_all] = buildMasterTables(mergedDir, animals)
%   [T_linear_all, T_nonlinear_all] = buildMasterTables(mergedDir, animals, outFile)
%
%   mergedDir : folder with the <animal>_merged.mat files (from mergeSessions)
%   animals   : e.g. {'DH1','DH2','DH3','SL4','SL5','SL8'}
%   outFile   : if given, both tables are saved there
%
% only the columns used in the figures are kept, plus Animal and TrackType.

cols = {'AmplitudeRangeSigned', 'Speed_mm_s', 'StartEndDirection_deg_360', 'Straightness', ...
        'Alpha', 'Duration', 'AmplitudeProfile', 'Position', 'QStart', 'QEnd', 'StartTime', ...
        'EndTime', 'WaveLabel', 'Type', 'TrackID', 'SessionNum', 'EdgeOuter'};

lin = cell(numel(animals), 1);
non = cell(numel(animals), 1);
for a = 1:numel(animals)
    S = load(fullfile(mergedDir, [animals{a} '_merged.mat']), 'merged');
    lin{a} = selectColumns(S.merged.linearTracks.TrackFeatRealSusp,    cols, animals{a}, 'monotonic');
    non{a} = selectColumns(S.merged.nonlinearTracks.TrackFeatRealSusp, cols, animals{a}, 'nonmonotonic');
end
T_linear_all    = vertcat(lin{:});
T_nonlinear_all = vertcat(non{:});
fprintf('master tables: %d linear and %d nonlinear tracks\n', height(T_linear_all), height(T_nonlinear_all));

if nargin > 2
    save(outFile, 'T_linear_all', 'T_nonlinear_all', '-v7.3');
end
end


function T = selectColumns(T, cols, animal, trackType)
missing = setdiff(cols, T.Properties.VariableNames);
assert(isempty(missing), '%s: missing column(s) %s', animal, strjoin(missing, ', '));
T = T(:, ismember(T.Properties.VariableNames, cols));     % same column order as the input
T.WaveLabel = categorical(T.WaveLabel);
T.Type      = categorical(T.Type);
T.Animal    = categorical(repmat({animal}, height(T), 1));
T.TrackType = categorical(repmat({trackType}, height(T), 1));
end
