function X = preprocessEpisode(X, fs)
% bad channels, interpolation and smoothing per hemisphere, and the hvs band-pass
%
%   X = preprocessEpisode(X, fs)
%
%   X  : 16 x 16 x T (AP x ML x time)
%   fs : sampling rate (Hz)
%
% 1. bad channels are detected on the whole array (get_bad_channels)
% 2. they are interpolated only from good channels of the same hemisphere, so nothing
%    leaks over the gap between the two halves of the array
% 3. 3x3 median filter on every frame, again for each hemisphere separately
% 4. 4th order butterworth band-pass, 5-25 Hz, zero phase (filtfilt)

band  = [5 25];   % Hz
order = 4;
T     = size(X, 3);
left  = 1:8;      % ML columns of the left hemisphere (channels 1-128)
right = 9:16;     % ML columns of the right hemisphere (channels 129-256)

% 1. neighbourhood of 3 electrodes, 300 sample bins, no plots
bad = get_bad_channels(reshape(double(X), 256, T), 256, 3, 300, 0);

% 2. the other hemisphere is marked as bad, so it is not used for the interpolation
badL = bad;  badL(129:256) = true;
badR = bad;  badR(1:128)   = true;
XL = tointerpolate(X, badL, 'static');
XR = tointerpolate(X, badR, 'static');
X  = cat(2, XL(:, left, :), XR(:, right, :));

% 3.
Xmed = zeros(size(X), 'like', X);
for t = 1:T
    Xmed(:, :, t) = [medfilt2(X(:, left, t),  [3 3], 'symmetric'), ...
                     medfilt2(X(:, right, t), [3 3], 'symmetric')];
end

% 4.
[b, a] = butter(order, band / (fs / 2), 'bandpass');
X = filtfilt(b, a, reshape(double(Xmed), 256, T).').';
X = reshape(X, 16, 16, T);
end
