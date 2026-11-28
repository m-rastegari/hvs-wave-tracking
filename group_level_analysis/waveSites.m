function idx = waveSites(positions, amplitudes, stage)
% electrode of every wave at its start, apex or end, as a linear index on the 16 x 19 map
% (16 x 16 electrodes with the 3 gap columns between the hemispheres)
%
%   idx = waveSites(positions, amplitudes, stage)
%
%   positions  : cell, [row col] of every frame of each wave (Position column)
%   amplitudes : cell, amplitude profile of each wave (AmplitudeProfile column)
%   stage      : 'start', 'apex' or 'end'
%
% the apex is the frame farthest from the first amplitude. idx is NaN for waves
% without positions, and for the apex of single-frame waves.

idx = nan(numel(positions), 1);
for i = 1:numel(positions)
    P = positions{i};
    if isempty(P), continue; end
    m = size(P, 1);
    switch stage
        case 'start', k = 1;
        case 'end',   k = m;
        case 'apex'
            a = amplitudes{i}(:);
            if numel(a) < 2, continue; end
            [~, kApex] = max(abs(a - a(1)));
            k = 1 + round((kApex - 1) / (numel(a) - 1) * (m - 1));
        otherwise
            error('stage must be start, apex or end');
    end
    col = P(k, 2) + 3 * (P(k, 2) > 8);      % right hemisphere after the gap
    idx(i) = sub2ind([16 19], P(k, 1), col);
end
end
