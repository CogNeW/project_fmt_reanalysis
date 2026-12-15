function power = morlet_power(signal, freqs, wavelet_cycles, sampling_rate, in_windows)
%MORLET_POWER  Morlet wavelet power per frequency, averaged over time windows.
%   power = morlet_power(signal, freqs, wavelet_cycles, sampling_rate, in_windows)
%   signal     : time x trials, one channel
%   in_windows : time x windows, logical; each column marks the samples of one window.
%                Or numeric weights (time x windows, >= 0): power is then the
%                weighted average over time, sum(w .* power) / sum(w).
%   power      : freqs x trials x windows (not log-transformed)
%
%   Port of Ed Vogel's tf() (phase6a_extract_e2.py): a unit-energy complex
%   Morlet wavelet, convolved by FFT with zero padding to the next power of
%   two of twice the epoch length. The whole epoch is convolved once, then
%   power is averaged within each window.

n_times = size(signal, 1);
n_fft = 2^ceil(log2(2 * n_times));
signal_fft = fft(signal, n_fft, 1);
wavelet_time = ((0:n_fft - 1)' - n_fft / 2) / sampling_rate;     % seconds, centred

n_windows = size(in_windows, 2);
power = zeros(numel(freqs), size(signal, 2), n_windows);
for k = 1:numel(freqs)
    gaussian_sd = wavelet_cycles(k) / (2 * pi * freqs(k));
    wavelet = exp(2i * pi * freqs(k) * wavelet_time) .* exp(-wavelet_time.^2 / (2 * gaussian_sd^2));
    wavelet = wavelet / sqrt(sum(abs(wavelet).^2));
    analytic = ifft(signal_fft .* fft(ifftshift(wavelet)), [], 1);
    instantaneous_power = abs(analytic(1:n_times, :)).^2;
    if islogical(in_windows)
        for w = 1:n_windows
            power(k, :, w) = mean(instantaneous_power(in_windows(:, w), :), 1);
        end
    else
        weights = in_windows ./ sum(in_windows, 1);                 % time x windows, columns sum to 1
        power(k, :, :) = permute(weights' * instantaneous_power, [3 2 1]);
    end
end
end
