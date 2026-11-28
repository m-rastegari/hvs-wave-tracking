%% group level analysis: the figures and tests of the thesis (chapter 3)
%
% starts from the merged tables of main_pipeline (results/merged/<animal>_merged.mat).
% the figures of a single animal show DH3. as in the thesis, most figures use the
% nonmonotonic (nonlinear) tracks, without the tracks that start on the border of the
% array (EdgeOuter = 0) and the ones with the apex at the very end (Alpha < 0.9).

here      = fileparts(mfilename('fullpath'));
resultDir = fullfile(here, 'results');    % from main_pipeline
animals   = {'DH1', 'DH2', 'DH3', 'SL4', 'SL5', 'SL8'};
example   = 'DH3';

addpath(genpath(here));
masterFile = fullfile(resultDir, 'masterTables.mat');
buildMasterTables(fullfile(resultDir, 'merged'), animals, masterFile);
S = load(fullfile(resultDir, 'merged', [example '_merged.mat']));
R = S.merged;

%% 3.1 distributions of the features, waves that stay in their quadrant or not (figure 13)
features = plotTrackFeatureHistograms(R, 'nonlinear');

%% 3.2 relations between the features (figures 14 and 15)
plotFeatureScatter(R, 'nonlinearTracks');

%% 3.3 the four wave groups: slopes, envelope, propagation, joint relations (figures 18-21)
plotWaveGroups(R, 'nonlinearTracks', 0, 0.9);

%% 3.3.5 amplitude hierarchy of the wave groups over the animals (figure 22, table 6)
for type = {'linear', 'nonlinear'}
    amplitude.(type{1}) = plotAmplitudePanels(masterFile, type{1}, [], [], animals);
    hierarchy.(type{1}) = testAmplitudeHierarchy(masterFile, type{1}, [], [], animals);
end

%% alpha of stationary and bouncing waves (figure 23, table 7)
alpha = plotAlphaPanels(masterFile, 'nonlinear', 0, 0.9, animals);

%% 3.4 where the waves start, peak and end (figures 24 and 25)
plotSiteMaps(R, 'nonlinearTracks', 0, 0.9);

%% amplitude-probability coupling: one animal, z-scores, all animals (figures 26-29)
APC  = computeAPC(R, 'groupname', 'nonlinearTracks', 'edgeOuter', 0, 'alphaMax', 0.9, 'rngSeed', 1);
apcZscores(APC);
APCA = runAPCAllAnimals(masterFile, 'nonlinear', 0, 0.9, 'animals', animals, 'rngSeed', 1);
apcZscores(APCA);

%% 3.5 timing between the wave groups, cross-correlograms and their spectra (figures 30 and 31)
plotWaveLabelCCG(R, 'Phase', 'peak', 'EdgeFlag', 0, 'TrackType', 'nonlinear', 'AlphaMax', 0.9);
