function values = band_mean(spectra, freqs, band)
%BAND_MEAN  Mean of each spectrum (row) over the frequencies inside band = [low high], inclusive.
in_band = freqs >= band(1) & freqs <= band(2);
values = mean(spectra(:, in_band), 2);
end
