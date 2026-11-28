# Spatiotemporal waves in large-scale ECoG recordings of rats

MATLAB code of my master's thesis. High-voltage spindles (HVSs), a rodent model of absence
epilepsy, were recorded with 256-channel graphene ECoG arrays (16 x 16 electrodes, 0.4 mm pitch,
1.2 mm gap between the hemispheres). On every frame the peaks and troughs of the field are
detected, followed over time with a Kalman filter that knows the geometry of the array, and
described by a set of temporal, spatial and kinematic features. The group level part compares
these waves between wave types and animals.

## Pipeline

![pipeline](images/pipeline.png)

For every HVS episode (`main_pipeline.m`):

1. Preprocessing (`preprocessEpisode`): bad channels are detected on the whole array and
   interpolated from good channels of the same hemisphere only, then a 3x3 median filter is
   applied per hemisphere and the signal is band-passed between 5 and 25 Hz (4th order
   Butterworth, zero phase).
2. Detection and tracking (`processExtremas`): local maxima and minima of every frame
   (beyond 15% of the frame range, extreme in their 8-neighbourhood, at least 4 electrodes
   apart). A constant-velocity Kalman filter links them over frames: same polarity, same
   hemisphere, inside the 95% Mahalanobis gate, one-to-one assignment with the Hungarian method.
3. Grouping (`groupAndFilterTrajectories`): tracks whose amplitude profile is close to a line
   (R2 >= 0.95) are linear, the others nonlinear. Small tracks that overlap in time with a track
   of the opposite polarity and follow its amplitude are labeled fake (filtering artifacts).
4. Features (`addFeatures`): amplitude profile and slopes around the apex, peak time
   fraction (alpha), speed and direction from start to end, path length and straightness,
   quadrants, and the wave type: stationary, local, global or bouncing.

The real and suspicious tracks of all episodes of an animal are then merged into one table
(`mergeSessions`).

The tracking works on a model of the array in mm, so the gap between the hemispheres is part of
the geometry and no track can jump over it. The quadrants are used for the wave types.

![array](images/array.png)

An example of the tracks found in one frame (simulated data):

<p align="center"><img src="images/tracks.png" width="520"></p>

## Group level analysis

`main_group_analysis.m` makes the figures and tests of the thesis from the merged tables:
feature distributions, relations between features, the four wave types, the amplitude hierarchy
and the peak time fraction across animals (permutation tests), maps of where waves start, peak
and end, the coupling between how often an electrode is used and how strong the waves are there,
and cross-correlograms between the wave types with their spectra.

## Folders

```
main_pipeline.m           episodes -> results/episodes, results/merged
main_group_analysis.m     merged tables -> figures and tests
pipeline/                 one episode: loading, preprocessing, tracking, features, merging
group_level_analysis/     figures and statistics
gui/waveViewer.m          browse the tracks of one episode frame by frame
lab_tools/                shared code of the lab (bad channel detection, interpolation,
                          local extrema) and small helpers it needs, e.g. CCG
```

## Looking at the tracks

`gui/waveViewer.m` opens the result file of one episode (`results/episodes/*_results.mat`) and
plays it frame by frame: the signal on the array with the active tracks, the amplitude profile of
the selected track as it builds up, and the same track in mm with the Kalman posterior path and
velocity. Click on a track to select it.

## Running it

MATLAB R2024b with the Signal Processing, Image Processing and Statistics and Machine Learning
toolboxes (Parallel Computing is optional, for the permutation tests).

Every episode is a file `<animal>-<session>_HVS<nnn>.sig.mat` with

- `data`: the signal, time x ML x AP (or any order given in `dims`, e.g. `{'AP','ML','time'}`)
- `fs`: sampling rate in Hz
- `time`: time of every sample in s

Put the episode files in `data/` (or change the folders at the top of `main_pipeline.m`) and run
`main_pipeline.m`, then `main_group_analysis.m`. The results go to `results/`. The recordings belong to the lab and are not part of this repository.
