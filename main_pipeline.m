%% main pipeline: from the hvs episodes to one table of tracks per animal
%
% every episode file (<animal>-<session>_HVS<nnn>.sig.mat, 16 x 16 graphene ecog array) goes through
%   1. preprocessing   bad channels, interpolation and median filter per hemisphere,
%                      5-25 Hz band-pass                                    (preprocessEpisode)
%   2. tracking        peaks and troughs on every frame + kalman tracking   (processExtremas)
%   3. grouping        linear / nonlinear, real / suspicious / fake         (groupAndFilterTrajectories)
%   4. features        amplitude, speed, direction, quadrants, wave labels  (addFeatures)
% the results are saved for every episode, and the real + suspicious tracks of each animal
% are merged into one table (mergeSessions). the group level figures start from these tables.

here      = fileparts(mfilename('fullpath'));
dataDir   = fullfile(here, 'data');       % *.sig.mat episode files
resultDir = fullfile(here, 'results');
animals   = {'DH1', 'DH2', 'DH3', 'SL4', 'SL5', 'SL8'};

addpath(genpath(here));
failed = runPipeline(dataDir, resultDir, animals);
