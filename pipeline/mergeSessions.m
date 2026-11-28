function merged = mergeSessions(episodeDir, animal, outFile)
% puts the real + suspicious tracks of all episodes of one animal in one table
%
%   merged = mergeSessions(episodeDir, animal)
%   merged = mergeSessions(episodeDir, animal, outFile)    also saves it
%
%   episodeDir : folder with the <animal>-<session>_HVS<nnn>_results.mat files
%
%   merged.nonlinearTracks.TrackFeatRealSusp, merged.linearTracks.TrackFeatRealSusp
%       all episodes one after the other, sorted by session and hvs number, with the
%       columns SessionNum, HVSNum, SessionLabel (episode name) and MouseName at the end
%   merged.meta  animal, episode names, session and hvs numbers

files = dir(fullfile(episodeDir, [animal '-*_results.mat']));
assert(~isempty(files), 'no results for %s in %s', animal, episodeDir);

% episode names like 'DH3-1_HVS001' -> session 1, hvs 1
names = erase({files.name}', '_results.mat');
tok   = regexp(names, '^[^-]+-(\d+)_HVS(\d+)', 'tokens', 'once');
nums  = str2double(vertcat(tok{:}));
[nums, order] = sortrows(nums, [1 2]);
names = names(order);
files = files(order);

fprintf('merging %d episodes of %s\n', numel(files), animal);
for grp = {'nonlinearTracks', 'linearTracks'}
    parts = cell(numel(files), 1);
    for i = 1:numel(files)
        S = load(fullfile(files(i).folder, files(i).name), 'results');
        T = S.results.(grp{1}).TrackFeatRealSusp;
        n = height(T);
        T.SessionNum   = repmat(nums(i, 1), n, 1);
        T.HVSNum       = repmat(nums(i, 2), n, 1);
        T.SessionLabel = repmat(names(i), n, 1);
        T.MouseName    = repmat({animal}, n, 1);
        parts{i} = T;
    end
    merged.(grp{1}).TrackFeatRealSusp = vertcat(parts{:});
end

merged.meta.animal     = animal;
merged.meta.episodes   = names;
merged.meta.sessionNum = nums(:, 1);
merged.meta.hvsNum     = nums(:, 2);

if nargin > 2
    save(outFile, 'merged', '-v7.3');
end
end
