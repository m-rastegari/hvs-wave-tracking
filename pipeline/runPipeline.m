function failed = runPipeline(dataDir, resultDir, animals, overwrite)
% runs analyzeEpisode on every episode file and merges the results per animal
%
%   failed = runPipeline(dataDir, resultDir, animals)
%   failed = runPipeline(dataDir, resultDir, animals, overwrite)
%
%   dataDir   : folder with the <animal>-<session>_HVS<nnn>.sig.mat files
%   resultDir : results go to resultDir/episodes (one file per episode)
%               and resultDir/merged (one file per animal)
%   animals   : e.g. {'DH1','DH3'}, other files in dataDir are ignored
%   overwrite : false (default) skips episodes that already have a result file,
%               so a stopped run can just be started again
%
%   failed    : episodes that gave an error (the run goes on with the next one)

if nargin < 4, overwrite = false; end
episodeDir = fullfile(resultDir, 'episodes');
mergedDir  = fullfile(resultDir, 'merged');
if ~exist(episodeDir, 'dir'), mkdir(episodeDir); end
if ~exist(mergedDir, 'dir'),  mkdir(mergedDir);  end

files = dir(fullfile(dataDir, '*.sig.mat'));
files = files(startsWith({files.name}, strcat(animals, '-')));
[~, order] = sort({files.name});
files = files(order);
fprintf('%d episodes in %s\n', numel(files), dataDir);

failed = {};
for i = 1:numel(files)
    name    = erase(files(i).name, '.sig.mat');
    outFile = fullfile(episodeDir, [name '_results.mat']);
    if isfile(outFile) && ~overwrite
        fprintf('[%d/%d] %s already done\n', i, numel(files), name);
        continue
    end
    fprintf('[%d/%d] %s\n', i, numel(files), name);
    tStart = tic;
    try
        ep = loadEpisode(fullfile(files(i).folder, files(i).name));
        results = analyzeEpisode(ep);
        save(outFile, 'results', '-v7.3');
        fprintf('        done in %.0f s\n', toc(tStart));
    catch err
        fprintf(2, '        failed: %s\n', err.message);
        failed{end+1} = name; %#ok<AGROW>
    end
end

for a = 1:numel(animals)
    if isempty(dir(fullfile(episodeDir, [animals{a} '-*_results.mat']))), continue; end
    mergeSessions(episodeDir, animals{a}, fullfile(mergedDir, [animals{a} '_merged.mat']));
end

if ~isempty(failed)
    fprintf(2, '%d episode(s) failed: %s\n', numel(failed), strjoin(failed, ', '));
end
end
