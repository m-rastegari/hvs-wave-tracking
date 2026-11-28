function APCA = runAPCAllAnimals(masterFile, trackType, edgeOuter, alphaMax, varargin)
% amplitude-probability coupling (APC) of every animal and the tests across animals,
% thesis figure 28
%
%   APCA = runAPCAllAnimals(masterFile, trackType, edgeOuter, alphaMax, 'Name', value, ...)
%
%   masterFile : file from buildMasterTables
%   trackType  : 'linear', 'nonlinear' or [] for both
%   edgeOuter  : [] or keep only this EdgeOuter (0 / 1)
%   alphaMax   : [] or keep only Alpha < alphaMax
%   options    : 'animals'     {'DH1','DH2','DH3','SL4','SL5','SL8'}
%                'kMin'        3     min number of waves at an electrode
%                'nPermWithin' 1000  permutations for the p value of every animal
%                'nPermGroup'  5000  permutations for the test over all animals
%                'nPermPair'   5000  permutations for the pairwise comparisons
%                'useParallel' true
%                'rngSeed'     []    to get the same p values again
%
% APC is the spearman correlation between the site probability P(i) and the median site
% amplitude A(i) (see computeAPC). the tests:
%   within an animal   amplitudes are shuffled over the waves, P stays fixed
%   over all animals   mean fisher z (atanh) of the animal APCs against the same mean
%                      with shuffled amplitudes in every animal
%   pairwise           mean difference of the APCs of two stages of a group (paired:
%                      shuffled with the same random stream) or of two groups in a stage
% every permutation has its own random stream (seed from rngSeed, the replicate and the
% condition), so the results are the same with and without the parallel pool.
%
%   APCA.rho / p_perm / nSites / waves .(group): animals x stages
%   APCA.across.(group).(stage): median_rho, mean_z, p_perm_group, n_animals
%   APCA.pairwise.within_group / across_group: tables of the pairwise tests

p = inputParser;
addParameter(p, 'animals', {'DH1', 'DH2', 'DH3', 'SL4', 'SL5', 'SL8'});
addParameter(p, 'kMin', 3);
addParameter(p, 'nPermWithin', 1000);
addParameter(p, 'nPermGroup', 5000);
addParameter(p, 'nPermPair', 5000);
addParameter(p, 'useParallel', true);
addParameter(p, 'rngSeed', []);
parse(p, varargin{:});
opt = p.Results;
if isempty(opt.rngSeed)
    seed = randi(2^31 - 1);            % a new base seed, otherwise every replicate would be the same
else
    seed = opt.rngSeed;
    rng(seed);
end
workers = startPool(opt.useParallel);

S = load(masterFile, 'T_linear_all', 'T_nonlinear_all');
switch lower(char(trackType))
    case 'linear',    T = S.T_linear_all;
    case 'nonlinear', T = S.T_nonlinear_all;
    otherwise,        T = [S.T_linear_all; S.T_nonlinear_all];
end
T = T(ismember(string(T.Animal), string(opt.animals)), :);
if ~isempty(edgeOuter), T = T(ismember(double(T.EdgeOuter), double(edgeOuter)), :); end
if ~isempty(alphaMax),  T = T(double(T.Alpha) < alphaMax, :); end

groups     = {'s', 'l', 'g', 'b'};
groupNames = {'Stationary', 'Local', 'Global', 'Bouncing'};
stages     = {'start', 'apex', 'end'};
stageNames = {'Start', 'Apex', 'End'};
nA   = numel(opt.animals);
kMin = opt.kMin;

for gi = 1:4
    [rho.(groups{gi}), p_perm.(groups{gi}), nSites.(groups{gi}), waves.(groups{gi})] = deal(nan(nA, 3));
end

%% APC of every animal, group and stage, with its own permutation p value
perAG = cell(nA, 4);        % per animal and group: amplitudes, sites, and the fixed P and N maps
for ai = 1:nA
    Ta = T(string(T.Animal) == opt.animals{ai} & ~cellfun(@isempty, T.Position), :);
    for gi = 1:4
        g  = groups{gi};
        Tg = Ta(string(Ta.WaveLabel) == g, :);
        if isempty(Tg), continue; end
        st.featAll = abs(Tg.AmplitudeRangeSigned);
        for si = 1:3
            st.idx.(stages{si}) = waveSites(Tg.Position, Tg.AmplitudeProfile, stages{si});
        end
        st.Pfixed = struct();
        st.Nfixed = struct();

        for si = 1:3
            stage = stages{si};
            idx = st.idx.(stage);
            waves.(g)(ai, si) = height(Tg);
            if ~any(isfinite(idx))
                nSites.(g)(ai, si) = 0;
                continue
            end
            [P, A, N] = siteMaps(idx, st.featAll);
            st.Pfixed.(stage) = P;
            st.Nfixed.(stage) = N;
            keep = N.val >= kMin;
            nSites.(g)(ai, si) = nnz(keep);
            if nnz(keep) < 3, continue; end

            rObs = corr(P.val(keep), A.val(keep), 'Type', 'Spearman', 'Rows', 'complete');
            rho.(g)(ai, si) = rObs;
            if opt.nPermWithin > 0
                ge = zeros(opt.nPermWithin, 1);
                parfor (b = 1:opt.nPermWithin, workers)
                    s  = RandStream('Threefry', 'Seed', seed + 10000*b + ai*37 + gi*11 + si);
                    rb = permutedRho(st, stage, s, kMin);
                    ge(b) = abs(rb) >= abs(rObs);
                end
                p_perm.(g)(ai, si) = (sum(ge) + 1) / (opt.nPermWithin + 1);
            end
        end
        perAG{ai, gi} = st;
        clear st
    end
end

%% over all animals: mean fisher z of the APCs
across = struct();
for gi = 1:4
    g = groups{gi};
    for si = 1:3
        stage = stages{si};
        r = rho.(g)(:, si);
        used = find(isfinite(r))';
        pGroup = NaN;
        if numel(used) >= 3 && opt.nPermGroup > 0
            zObs = mean(atanh(r(used)));
            ge = zeros(opt.nPermGroup, 1);
            parfor (b = 1:opt.nPermGroup, workers)
                zb = [];
                for ai = used
                    s  = RandStream('Threefry', 'Seed', seed + 20000*b + ai*41 + gi*19 + si);
                    rb = permutedRho(perAG{ai, gi}, stage, s, kMin); %#ok<PFBNS>
                    if isfinite(rb), zb(end+1) = atanh(rb); end %#ok<AGROW>
                end
                zb = zb(isfinite(zb));         % atanh(+-1) is infinite
                ge(b) = ~isempty(zb) && abs(mean(zb)) >= abs(zObs);
            end
            pGroup = (sum(ge) + 1) / (opt.nPermGroup + 1);
        end
        across.(g).(stage) = struct('median_rho', median(r, 'omitnan'), 'mean_z', mean(atanh(r(isfinite(r)))), ...
                                    'p_perm_group', pGroup, 'n_animals', numel(used));
    end
end

%% pairwise: two stages of a group (paired), two groups in a stage
rows = {};
for gi = 1:4
    g = groups{gi};
    for pr = [1 2; 1 3; 2 3]'
        si = pr(1);  sj = pr(2);
        [dObs, pPair, nUse] = pairTest(rho.(g)(:, si), rho.(g)(:, sj), opt.nPermPair, workers, ...
            @(ai, b) pairedDiff(perAG{ai, gi}, stages{si}, stages{sj}, ...
                RandStream('Threefry', 'Seed', seed + 30000*b + ai*43 + gi*29 + si*3 + sj), kMin));
        rows(end+1, :) = {sprintf('%s-%s', stageNames{si}, groupNames{gi}), ...
            sprintf('%s-%s', stageNames{sj}, groupNames{gi}), true, dObs, pPair, nUse}; %#ok<AGROW>
    end
end
within_tbl = cell2table(rows, 'VariableNames', {'cond_i', 'cond_j', 'paired', 'delta_obs', 'p_perm_group', 'n_animals'});

rows = {};
for si = 1:3
    for gp = nchoosek(1:4, 2)'
        gi = gp(1);  gj = gp(2);
        [dObs, pPair, nUse] = pairTest(rho.(groups{gi})(:, si), rho.(groups{gj})(:, si), opt.nPermPair, workers, ...
            @(ai, b) permutedRho(perAG{ai, gi}, stages{si}, ...
                         RandStream('Threefry', 'Seed', seed + 40000*b + ai*47 + gi*31 + si), kMin) ...
                   - permutedRho(perAG{ai, gj}, stages{si}, ...
                         RandStream('Threefry', 'Seed', seed + 40000*b + ai*47 + gj*37 + si), kMin));
        rows(end+1, :) = {sprintf('%s-%s', stageNames{si}, groupNames{gi}), ...
            sprintf('%s-%s', stageNames{si}, groupNames{gj}), false, dObs, pPair, nUse}; %#ok<AGROW>
    end
end
across_tbl = cell2table(rows, 'VariableNames', {'cond_i', 'cond_j', 'paired', 'delta_obs', 'p_perm_group', 'n_animals'});

%% figure: APC of every animal, one line per stage
colors  = [0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.4940 0.1840 0.5560];
markers = {'o', 's', '^'};
figAll = figure('Color', 'w', 'Name', 'APC across animals, lines', 'NumberTitle', 'off');
tl = tiledlayout(figAll, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
x = 1:nA;
for gi = 1:4
    g  = groups{gi};
    ax = nexttile(tl, gi);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
    for si = 1:3
        lines(si) = plot(ax, x, rho.(g)(:, si), '-', 'Color', colors(si, :), 'LineWidth', 1.6, ...
            'DisplayName', stageNames{si}); %#ok<AGROW>
    end
    for si = 1:3
        y = rho.(g)(:, si);
        ok = isfinite(y);
        if any(ok)
            plot(ax, x(ok), y(ok), 'LineStyle', 'none', 'Marker', markers{si}, 'MarkerSize', 7, ...
                'MarkerEdgeColor', colors(si, :), 'MarkerFaceColor', 'none', 'HandleVisibility', 'off');
        end
    end
    yline(ax, 0, 'k:', 'HandleVisibility', 'off');
    xlim(ax, [0.5 nA + 0.5]);  ylim(ax, [-1 1]);
    xticks(ax, x);  xticklabels(ax, opt.animals);
    ylabel(ax, '\rho (Spearman): P vs A (median)');
    title(ax, groupNames{gi}, 'FontWeight', 'bold');
    a = across.(g);
    summary = sprintf('Start  med=%.3f  p=%.3g\nApex   med=%.3f  p=%.3g\nEnd    med=%.3f  p=%.3g', ...
        a.start.median_rho, a.start.p_perm_group, a.apex.median_rho, a.apex.p_perm_group, ...
        a.end.median_rho, a.end.p_perm_group);
    text(ax, 0.55, 0.95, summary, 'VerticalAlignment', 'top', ...
        'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 3, 'EdgeColor', [0.85 0.85 0.85]);
    if gi == 1, legendLines = lines; end
end
title(tl, 'APC across animals (median-based)', 'FontWeight', 'bold');
lg = legend(legendLines, stageNames, 'Orientation', 'horizontal');
lg.Box = 'off';  lg.Layout.Tile = 'south';

%% figure: distribution over the animals for every stage
figBox = figure('Color', 'w', 'Name', 'APC across animals, boxplots', 'NumberTitle', 'off');
tl = tiledlayout(figBox, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for gi = 1:4
    g  = groups{gi};
    ax = nexttile(tl, gi);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
    for si = 1:3
        r = rho.(g)(:, si);
        r = r(isfinite(r));
        boxchart(ax, si * ones(numel(r), 1), r, 'BoxFaceColor', colors(si, :), 'MarkerStyle', 'none');
    end
    xj = cell(1, 3);
    for si = 1:3
        xj{si} = si + (rand(nA, 1) - 0.5) * 2 * 0.07;     % small jitter
    end
    for si = 1:3
        r  = rho.(g)(:, si);
        ok = isfinite(r);
        scatter(ax, xj{si}(ok), r(ok), 28, markers{si}, 'filled', ...
            'MarkerFaceColor', colors(si, :), 'MarkerEdgeColor', colors(si, :));
    end
    ylim(ax, [-1 1]);  xlim(ax, [0.5 3.5]);
    set(ax, 'XTick', 1:3, 'XTickLabel', stageNames);
    ylabel(ax, '\rho');
    title(ax, groupNames{gi}, 'FontWeight', 'bold');
end
title(tl, 'APC per-animal distributions by stage (median-based)', 'FontWeight', 'bold');
for si = 1:3
    h(si) = plot(nan, nan, markers{si}, 'MarkerFaceColor', colors(si, :), ...
        'MarkerEdgeColor', colors(si, :), 'LineStyle', 'none'); %#ok<AGROW>
end
lg = legend(h, stageNames, 'Orientation', 'horizontal');
lg.Box = 'off';  lg.Layout.Tile = 'south';

APCA = struct('rho', rho, 'p_perm', p_perm, 'nSites', nSites, 'waves', waves, 'across', across, ...
              'pairwise', struct('within_group', within_tbl, 'across_group', across_tbl), ...
              'animals', {opt.animals}, 'groups', {groups}, 'stages', {stages}, 'settings', opt, ...
              'figAll', figAll, 'figBox', figBox, 'perAG', {perAG}, ...
              'grid', struct('nRows', 16, 'nCols', 19));
end


function workers = startPool(useParallel)
% number of workers for parfor, 0 runs the loops here without a pool
workers = 0;
if ~useParallel, return; end
if isempty(gcp('nocreate'))
    try
        parpool('threads');
    catch err
        warning('runAPCAllAnimals:noPool', 'no parallel pool (%s), running without', err.message);
        return
    end
end
workers = Inf;
end

function r = permutedRho(st, stage, stream, kMin)
% APC with the amplitudes of the waves shuffled (P and N stay as observed)
idx = st.idx.(stage);
v   = find(isfinite(idx));
ampPerm = nan(size(idx));
ampPerm(v) = st.featAll(v(randperm(stream, numel(v))));
[~, A] = siteMaps(idx, ampPerm);
keep = st.Nfixed.(stage).val >= kMin;
r = NaN;
if nnz(keep) >= 3
    r = corr(st.Pfixed.(stage).val(keep), A.val(keep), 'Type', 'Spearman', 'Rows', 'complete');
end
end

function d = pairedDiff(st, stageI, stageJ, stream, kMin)
% both stages shuffled with the same random stream, one after the other
d = permutedRho(st, stageI, stream, kMin) - permutedRho(st, stageJ, stream, kMin);
end

function [dObs, p, nUse] = pairTest(ri, rj, nPerm, workers, permDiff)
% mean difference over the animals that have both values, against the same mean of
% the permuted differences
used = find(isfinite(ri) & isfinite(rj))';
nUse = numel(used);
dObs = NaN;  p = NaN;
if nUse < 3, return; end
dObs = mean(ri(used) - rj(used), 'omitnan');
ge = zeros(nPerm, 1);
parfor (b = 1:nPerm, workers)
    db = nan(nUse, 1);
    for t = 1:nUse
        db(t) = permDiff(used(t), b); %#ok<PFBNS>
    end
    db = db(isfinite(db));
    ge(b) = ~isempty(db) && abs(mean(db)) >= abs(dObs);
end
p = (sum(ge) + 1) / (nPerm + 1);
end
