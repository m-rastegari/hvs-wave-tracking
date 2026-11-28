function fig = waveViewer(input, varargin)
% browse the kalman tracks of one hvs episode, frame by frame
%
%   waveViewer                          asks for a result file (results/episodes/*_results.mat)
%   waveViewer(file)
%   waveViewer(results)                 the output of analyzeEpisode
%   fig = waveViewer(..., 'Frame', f, 'Track', id)   start at frame f with track id selected
%
% left:          the band-passed signal on the array (16 x 19, the 3 empty columns are the gap
%                between the hemispheres), the detections of the frame (peaks o, troughs v)
%                and the path of every active track up to the current frame
% right, top:    amplitude profile of the selected track. the part up to the current frame is
%                drawn in color, the rest in gray, the square is the apex
% right, bottom: the same track on the array in mm: detections (o) and the kalman posterior
%                path (line), the arrow is the velocity the filter estimates at this frame
%
% the right panels always show the selected track. click on a track in the left panel to select
% it. with 'follow active tracks' on, a new track is selected when the selected one is not on the
% array anymore, so the right panels keep up while playing. click on the amplitude profile or on a
% detection in the kalman panel to jump to that frame. space = play / pause, arrows = step.

p = inputParser;
addParameter(p, 'Frame', 1);
addParameter(p, 'Track', []);
parse(p, varargin{:});

if nargin < 1 || isempty(input)
    [f, d] = uigetfile('*_results.mat', 'Select an episode result file');
    if isequal(f, 0), fig = []; return; end
    input = fullfile(d, f);
end
if ischar(input) || isstring(input)
    S = load(input, 'results');
    R = S.results;
    [~, name] = fileparts(input);
else
    R = input;
    name = 'episode';
end

tracks = collectTracks(R);
nFrames = size(R.displaySignal, 3);
cLim = [-1 1] * prctile(abs(R.signal(:)), 99);      % symmetric, 0 in the middle of the colormap
groupColors = [0.20 0.47 0.74; 0.20 0.63 0.17; 0.89 0.47 0.20; 0.84 0.15 0.16];   % s l g b
polColors   = [0.00 0.30 0.90; 0.85 0.10 0.10];                                   % peak, trough

st.frame    = min(max(1, p.Results.Frame), nFrames);
st.selected = p.Results.Track;
st.playing  = false;

%% figure and controls
fig = figure('Name', ['waveViewer - ' strrep(name, '_results', '')], 'NumberTitle', 'off', ...
             'Color', 'w', 'Position', [60 60 1450 820], 'KeyPressFcn', @onKey, ...
             'CloseRequestFcn', @onClose);
axMap = axes(fig, 'Position', [0.06 0.20 0.43 0.74]);
axAmp = axes(fig, 'Position', [0.57 0.62 0.40 0.32], 'ButtonDownFcn', @onAmpClick);
axKal = axes(fig, 'Position', [0.57 0.20 0.40 0.34], 'ButtonDownFcn', @onKalmanClick);

ui = @(style, str, pos, varargin) uicontrol(fig, 'Style', style, 'String', str, 'Units', 'normalized', ...
                                            'Position', pos, varargin{:});
ui('pushbutton', '<<', [0.04 0.10 0.04 0.045], 'Callback', @(~, ~) step(-10));
ui('pushbutton', '<',  [0.085 0.10 0.04 0.045], 'Callback', @(~, ~) step(-1));
hPlay = ui('pushbutton', 'Play', [0.13 0.10 0.06 0.045], 'Callback', @(~, ~) togglePlay());
ui('pushbutton', '>',  [0.195 0.10 0.04 0.045], 'Callback', @(~, ~) step(1));
ui('pushbutton', '>>', [0.24 0.10 0.04 0.045], 'Callback', @(~, ~) step(10));
ui('text', 'frame', [0.29 0.105 0.04 0.03], 'BackgroundColor', 'w');
hFrame = ui('edit', '1', [0.33 0.10 0.06 0.045], 'Callback', @onFrameEdit);
ui('text', 'frames/step', [0.40 0.105 0.06 0.03], 'BackgroundColor', 'w');
hStep = ui('popupmenu', {'1', '2', '5', '10'}, [0.46 0.10 0.04 0.045]);
hSlider = ui('slider', '', [0.04 0.05 0.45 0.03], 'Min', 1, 'Max', nFrames, 'Value', st.frame, ...
             'SliderStep', [1 50] / max(1, nFrames - 1), 'Callback', @onSlider);

ui('text', 'tracks', [0.56 0.105 0.04 0.03], 'BackgroundColor', 'w');
hGroup = ui('popupmenu', {'nonlinear + linear', 'nonlinear', 'linear'}, [0.60 0.10 0.10 0.045], ...
            'Callback', @(~, ~) redraw());
hFake  = ui('checkbox', 'show fake and short', [0.71 0.10 0.10 0.045], 'BackgroundColor', 'w', ...
            'Callback', @(~, ~) redraw());
ui('text', 'color', [0.815 0.105 0.03 0.03], 'BackgroundColor', 'w');
hColor = ui('popupmenu', {'polarity', 'wave group'}, [0.845 0.10 0.08 0.045], 'Callback', @(~, ~) redraw());
ui('pushbutton', 'Save video', [0.93 0.10 0.05 0.045], 'Callback', @onSaveVideo);
hInfo = ui('text', '', [0.56 0.025 0.31 0.06], 'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
           'FontName', 'Courier');
hFollow = ui('checkbox', 'follow active tracks', [0.875 0.04 0.11 0.035], 'BackgroundColor', 'w', 'Value', 1, ...
             'Callback', @(~, ~) redraw(), 'TooltipString', ...
             'when the selected track is not on the array, select the longest active one');

playTimer = timer('ExecutionMode', 'fixedSpacing', 'Period', 0.05, 'TimerFcn', @(~, ~) step(stepSize()));

%% the array panel: image, trails and detections are made once and updated
hImg = imagesc(axMap, R.displaySignal(:, :, st.frame), 'AlphaData', ~isnan(R.displaySignal(:, :, st.frame)));
set(axMap, 'CLim', cLim, 'YDir', 'reverse', 'XTick', [1:8 12:19], 'XTickLabel', string(1:16), ...
    'YTick', 1:16, 'ButtonDownFcn', @onMapClick);
set(hImg, 'HitTest', 'off');
colormap(axMap, jet(256));
axis(axMap, 'image');
hold(axMap, 'on');
xlabel(axMap, 'ML (electrode)');  ylabel(axMap, 'AP (electrode)');
cb = colorbar(axMap);  cb.Label.String = 'signal (\muV)';
plot(axMap, [8.5 8.5; 11.5 11.5]', [0.5 16.5; 0.5 16.5]', 'k:', 'HitTest', 'off');
plot(axMap, [0.5 19.5], [8.5 8.5], 'k:', 'HitTest', 'off');
hTrails = gobjects(0);
% white halo around trails and markers, so they stay visible on the colored map
hPeaks   = plot(axMap, nan, nan, 'o', 'MarkerSize', 9, 'LineWidth', 1.5, 'Color', polColors(1, :), ...
                'MarkerFaceColor', 'w', 'HitTest', 'off');
hTroughs = plot(axMap, nan, nan, 'v', 'MarkerSize', 9, 'LineWidth', 1.5, 'Color', polColors(2, :), ...
                'MarkerFaceColor', 'w', 'HitTest', 'off');
hSel     = [plot(axMap, nan, nan, 's', 'MarkerSize', 18, 'LineWidth', 4, 'Color', 'w', 'HitTest', 'off'), ...
            plot(axMap, nan, nan, 's', 'MarkerSize', 18, 'LineWidth', 2, 'Color', 'k', 'HitTest', 'off')];

if isempty(st.selected)
    st.selected = defaultTrack();
end
redraw();
if nargout == 0, clear fig; end


%% drawing
    function redraw()
        f = st.frame;
        set(hFrame, 'String', num2str(f));
        set(hSlider, 'Value', f);
        frame = R.displaySignal(:, :, f);
        set(hImg, 'CData', frame, 'AlphaData', ~isnan(frame));
        title(axMap, sprintf('frame %d / %d   (t = %.3f s)', f, nFrames, (f - 1) / R.fs));

        act = activeTracks(f);
        delete(hTrails);
        hTrails = gobjects(2 * numel(act), 1);
        peaks = nan(0, 2);  troughs = nan(0, 2);
        for k = 1:numel(act)
            tr = tracks(act(k));
            n  = f - tr.frames(1) + 1;                 % frames of the track up to now
            xy = plotXY(tr.positions(1:n, :));
            lw = 1.3 + 1.2 * (tr.label == "real");
            hTrails(2*k-1) = plot(axMap, xy(:, 1), xy(:, 2), '-', 'Color', 'w', 'LineWidth', lw + 2, 'HitTest', 'off');
            hTrails(2*k)   = plot(axMap, xy(:, 1), xy(:, 2), '-', 'Color', trackColor(tr), 'LineWidth', lw, 'HitTest', 'off');
            if tr.type == 1, peaks(end+1, :) = xy(end, :); else, troughs(end+1, :) = xy(end, :); end %#ok<AGROW>
        end
        uistack([hPeaks hTroughs hSel], 'top');
        set(hPeaks,   'XData', peaks(:, 1),   'YData', peaks(:, 2));
        set(hTroughs, 'XData', troughs(:, 1), 'YData', troughs(:, 2));

        sel = find([tracks.id] == st.selected, 1);
        if get(hFollow, 'Value') && ~isempty(act) && ~ismember(sel, act)
            sel = longestTrack(act);
            st.selected = tracks(sel).id;
        end
        if ~isempty(sel) && ismember(sel, act)
            tr = tracks(sel);
            xy = plotXY(tr.positions(f - tr.frames(1) + 1, :));
            set(hSel, 'XData', xy(1), 'YData', xy(2));
        else
            set(hSel, 'XData', nan, 'YData', nan);
        end
        drawAmplitude(sel);
        drawKalman(sel);
        drawnow limitrate;
    end

    function drawAmplitude(sel)
        cla(axAmp);  hold(axAmp, 'on');  grid(axAmp, 'on');  box(axAmp, 'on');
        ylabel(axAmp, 'amplitude (\muV)');
        if isempty(sel)
            title(axAmp, 'no track selected (click on a track on the map)');
            xlabel(axAmp, 'frame');
            set(hInfo, 'String', '');
            return
        end
        tr = tracks(sel);
        fr = tr.frames(:);  a = tr.amplitude(:);
        plot(axAmp, fr, a, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5);
        now = fr <= st.frame;
        if any(now)
            scatter(axAmp, fr(now), a(now), 28, a(now), 'filled');
            plot(axAmp, fr(now), a(now), '-', 'Color', [0.3 0.3 0.3]);
        end
        colormap(axAmp, turbo(256));
        if numel(a) > 1, set(axAmp, 'CLim', [min(a) max(a) + eps]); end
        [~, iApex] = max(abs(a - a(1)));
        plot(axAmp, fr(iApex), a(iApex), 's', 'MarkerSize', 11, 'LineWidth', 1.5, 'Color', 'k');
        xline(axAmp, st.frame, 'r-');
        xlim(axAmp, [fr(1) - 1, fr(end) + 1]);
        set(axAmp.Children, 'HitTest', 'off');            % clicks go to the axes (jump to frame)
        if st.frame < fr(1) || st.frame > fr(end)
            when = sprintf('not on the array now, frames %d-%d', fr(1), fr(end));
        else
            when = sprintf('frame %d of %d', st.frame - fr(1) + 1, numel(fr));
        end
        title(axAmp, sprintf('amplitude profile of track %d (%s, %s, %s), %s', tr.id, polarityName(tr.type), ...
                             tr.group, tr.label, when));
        xlabel(axAmp, 'frame  (click to jump to a frame)');
        set(hInfo, 'String', sprintf(['%s wave | %d frames (%.1f ms) | speed %.1f mm/s | direction %.0f deg\n' ...
            'alpha %.2f | straightness %.2f | amplitude range %.0f'], waveName(tr.waveLabel), numel(fr), ...
            1000 * (numel(fr) - 1) / R.fs, tr.speed, tr.direction, tr.alpha, tr.straightness, max(a) - min(a)));
    end

    function drawKalman(sel)
        cla(axKal);  hold(axKal, 'on');  box(axKal, 'on');
        set(axKal, 'YDir', 'reverse');
        axis(axKal, 'equal');
        % the two hemispheres (0.4 mm pitch, 1.2 mm gap)
        rectangle(axKal, 'Position', [-0.2 -0.2 3.2 6.4], 'EdgeColor', [0.7 0.7 0.7]);
        rectangle(axKal, 'Position', [4.0 - 0.2 -0.2 3.2 6.4], 'EdgeColor', [0.7 0.7 0.7]);
        [ml, ap] = meshgrid([(0:7) * 0.4, (0:7) * 0.4 + 4.0], (0:15) * 0.4);
        plot(axKal, ml(:), ap(:), '.', 'Color', [0.85 0.85 0.85]);
        xlim(axKal, [-0.4 7.2]);  ylim(axKal, [-0.4 6.4]);
        xlabel(axKal, 'ML (mm)');  ylabel(axKal, 'AP (mm)');
        if isempty(sel)
            title(axKal, 'kalman filter');
            return
        end
        tr = tracks(sel);
        n  = max(1, min(numel(tr.frames), st.frame - tr.frames(1) + 1));
        det = tr.positions_mm;
        post = tr.states(:, 1:2);
        plot(axKal, det(:, 2), det(:, 1), 'o', 'Color', [0.6 0.6 0.6]);
        plot(axKal, post(:, 2), post(:, 1), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1);
        plot(axKal, det(1:n, 2), det(1:n, 1), 'o', 'Color', trackColor(tr), 'MarkerFaceColor', trackColor(tr));
        plot(axKal, post(1:n, 2), post(1:n, 1), '-', 'Color', 'k', 'LineWidth', 1.8);
        % velocity estimate (mm/s), drawn as the move over one kalman step (stride 32 samples)
        v = tr.states(n, 3:4) * 32 / R.fs;
        quiver(axKal, post(n, 2), post(n, 1), v(2), v(1), 0, 'Color', 'r', 'LineWidth', 1.5, 'MaxHeadSize', 2);
        set(axKal.Children, 'HitTest', 'off');
        title(axKal, sprintf(['kalman filter of track %d: detections (o), posterior path (line), ' ...
                              'velocity (arrow)'], tr.id));
        xlabel(axKal, 'ML (mm)  (click on a detection to jump to its frame)');
    end

%% tracks
    function act = activeTracks(f)
        show = true(1, numel(tracks));
        switch get(hGroup, 'Value')
            case 2, show = [tracks.group] == "nonlinear";
            case 3, show = [tracks.group] == "linear";
        end
        if ~get(hFake, 'Value')
            show = show & ismember([tracks.label], ["real", "suspicious"]);
        end
        first = arrayfun(@(t) t.frames(1), tracks);
        last  = arrayfun(@(t) t.frames(end), tracks);
        act = find(show & first <= f & last >= f);
    end

    function c = trackColor(tr)
        if get(hColor, 'Value') == 2 && strlength(tr.waveLabel) > 0
            c = groupColors(strfind('slgb', char(tr.waveLabel)), :);
        else
            c = polColors(1 + (tr.type == -1), :);
        end
    end

    function id = defaultTrack()
        % the longest track that is active at the start frame, or the longest one (and go to its start)
        id = [];
        act = activeTracks(st.frame);
        if isempty(act), act = 1:numel(tracks); end
        if isempty(act), return; end
        k  = longestTrack(act);
        id = tracks(k).id;
        if isempty(activeTracks(st.frame)), st.frame = tracks(k).frames(1); end
    end

    function k = longestTrack(idx)
        % index of the longest track among idx, real tracks first
        len = arrayfun(@(t) numel(t.frames), tracks(idx)) + 1e6 * ([tracks(idx).label] == "real");
        [~, i] = max(len);
        k = idx(i);
    end

%% callbacks
    function onMapClick(~, ~)
        pt  = get(axMap, 'CurrentPoint');
        act = activeTracks(st.frame);
        if isempty(act), return; end
        d = inf(numel(act), 1);
        for k = 1:numel(act)
            tr = tracks(act(k));
            xy = plotXY(tr.positions(st.frame - tr.frames(1) + 1, :));
            d(k) = hypot(xy(1) - pt(1, 1), xy(2) - pt(1, 2));
        end
        [dMin, k] = min(d);
        if dMin < 1.5
            st.selected = tracks(act(k)).id;
            redraw();
        end
    end

    function onAmpClick(~, ~)
        % jump to the clicked frame of the selected track
        sel = find([tracks.id] == st.selected, 1);
        if isempty(sel), return; end
        fr = tracks(sel).frames;
        pt = get(axAmp, 'CurrentPoint');
        st.frame = min(max(round(pt(1, 1)), fr(1)), fr(end));
        redraw();
    end

    function onKalmanClick(~, ~)
        % jump to the frame of the detection closest to the click
        sel = find([tracks.id] == st.selected, 1);
        if isempty(sel), return; end
        tr = tracks(sel);
        pt = get(axKal, 'CurrentPoint');
        [~, k] = min(hypot(tr.positions_mm(:, 2) - pt(1, 1), tr.positions_mm(:, 1) - pt(1, 2)));
        st.frame = tr.frames(k);
        redraw();
    end

    function step(n)
        st.frame = min(max(1, st.frame + n), nFrames);
        if st.frame == nFrames && st.playing, togglePlay(); end
        redraw();
    end

    function n = stepSize()
        n = str2double(get(hStep, 'String'));
        n = n(get(hStep, 'Value'));
    end

    function togglePlay()
        st.playing = ~st.playing;
        if st.playing
            set(hPlay, 'String', 'Pause');
            start(playTimer);
        else
            set(hPlay, 'String', 'Play');
            stop(playTimer);
        end
    end

    function onSlider(src, ~)
        st.frame = round(get(src, 'Value'));
        redraw();
    end

    function onFrameEdit(src, ~)
        f = str2double(get(src, 'String'));
        if isfinite(f), st.frame = min(max(1, round(f)), nFrames); end
        redraw();
    end

    function onKey(~, evt)
        switch evt.Key
            case 'space',      togglePlay();
            case 'rightarrow', step(stepSize());
            case 'leftarrow',  step(-stepSize());
        end
    end

    function onSaveVideo(~, ~)
        [f, d] = uiputfile('*.mp4', 'Save frames as video', 'waves.mp4');
        if isequal(f, 0), return; end
        answer = inputdlg({'first frame', 'last frame', 'frames per second'}, 'Save video', 1, ...
                          {num2str(st.frame), num2str(min(nFrames, st.frame + 300)), '20'});
        if isempty(answer), return; end
        range = str2double(answer);
        vw = VideoWriter(fullfile(d, f), 'MPEG-4');
        vw.FrameRate = range(3);
        open(vw);
        for f2 = round(range(1)):round(range(2))
            st.frame = f2;
            redraw();
            writeVideo(vw, getframe(fig));
        end
        close(vw);
    end

    function onClose(src, ~)
        stop(playTimer);
        delete(playTimer);
        delete(src);
    end
end


function tracks = collectTracks(R)
% all kalman tracks of the episode with their group, label and features
tracks = struct('id', {}, 'group', {}, 'label', {}, 'type', {}, 'frames', {}, 'positions', {}, ...
                'positions_mm', {}, 'states', {}, 'amplitude', {}, 'waveLabel', {}, 'speed', {}, ...
                'direction', {}, 'alpha', {}, 'straightness', {});
for grp = {'nonlinearTracks', 'linearTracks'}
    G = R.(grp{1});
    F = G.TrackFeatCombined;
    realIDs = unique(G.TrackFeatReal.TrackID);
    suspIDs = unique(G.TrackFeatSusp.TrackID);
    for k = 1:numel(G.tracksCombined)
        tr = G.tracksCombined{k};
        id = G.trackIdx(k);
        row = find(F.TrackID == id, 1);
        t = struct('id', id, 'group', string(erase(grp{1}, 'Tracks')), 'label', "short", ...
                   'type', tr.type, 'frames', tr.frames(:), 'positions', tr.positions, ...
                   'positions_mm', tr.positions_mm, 'states', tr.states, 'amplitude', tr.amplitude(:), ...
                   'waveLabel', "", 'speed', NaN, 'direction', NaN, 'alpha', NaN, 'straightness', NaN);
        if ~isempty(row)
            if ismember(id, realIDs),     t.label = "real";
            elseif ismember(id, suspIDs), t.label = "suspicious";
            else,                         t.label = "fake";
            end
            t.waveLabel    = string(F.WaveLabel(row));
            t.speed        = F.Speed_mm_s(row);
            t.direction    = F.StartEndDirection_deg_360(row);
            t.alpha        = F.Alpha(row);
            t.straightness = F.Straightness(row);
        end
        tracks(end+1) = t; %#ok<AGROW>
    end
end
end

function xy = plotXY(rc)
% [row col] of the array -> [x y] on the 16 x 19 map
xy = [rc(:, 2) + 3 * (rc(:, 2) > 8), rc(:, 1)];
end

function s = polarityName(type)
if type == 1, s = 'peak'; else, s = 'trough'; end
end

function s = waveName(label)
% wave group letter -> name (short tracks have no group)
names = struct('s', 'stationary', 'l', 'local', 'g', 'global', 'b', 'bouncing');
if isfield(names, label), s = names.(label); else, s = 'no group (short track)'; end
end
