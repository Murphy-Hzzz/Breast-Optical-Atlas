function N = s2f_noise(amp_het, case_id, level)
% S2F_NOISE  Measurement noise on the heterogeneous ("measured") amplitudes only.
%   amp_het_noisy = amp_het .* (1 + level * e),  e ~ N(0, 1) i.i.d. per measurement  (sd = level x that amplitude),
%   applied to the amplitude BEFORE the logarithm; the homogeneous reference is a model value and gets no noise.
%   Seed = the case number (DUKE_353 -> 353); generator: a private RandStream('mt19937ar', 'Seed', seed) (the global RNG is not
%   touched), one draw per pair in NIRFAST link order (source-major), so the same case, pair list and level always give the
%   same noisy data; another level only rescales the same draws e.
%   N: amp_het_noisy, e, seed, level, generator, n
seed = str2double(regexprep(case_id, '\D', ''));
s = RandStream('mt19937ar', 'Seed', seed);
e = randn(s, numel(amp_het), 1);
N = struct('amp_het_noisy', amp_het(:) .* (1 + level * e), 'e', e, 'seed', seed, 'level', level, ...
           'generator', 'RandStream(''mt19937ar'', ''Seed'', case number); randn, one draw per pair in NIRFAST link order', 'n', numel(amp_het));
end
