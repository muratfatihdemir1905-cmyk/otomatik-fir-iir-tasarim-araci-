% =========================================================================
% M_TARAMA_DOGRULAMA.M
% 1) Dikdortgen ve Bartlett pencereli FIR filtrelerde sabit sonlu gecis
%    bandi altinda M = 21:2:261 (tek sayilar, adim dM = 2) uzunluk taramasi.
% 2) Mod 1 (M=33) ve Mod 2 (M=43) Hamming durdurma bandi kenar / ilk yan lob
%    tepe dogrulamasi (Nfft = 65536 yuksek cozunurluklu kontrol dahil).
% Bildirideki Tablo 2 ve Sekil 3 verilerini birebir uretir ve dogrular.
% =========================================================================
clear; clc;
pkg load signal;

Nfft = 4096;
Nfft_hi = 65536;
M_list = (21:2:261)';

senaryolar = {
    'Mod 1', 0.15, 0.25, 0.05, 0.02, 21, 33;
    'Mod 2', 0.10, 0.18, 0.05, 0.01, 29, 43
};
pencereler = {'Dikdortgen', 'Bartlett'};

out_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

fprintf('==========================================================================================\n');
fprintf('  1. DIKDORTGEN VE BARTLETT FIR PENCERE UZUNLUK TARAMASI (M = 21:2:261, DC-Normalize)\n');
fprintf('==========================================================================================\n');
fprintf('%-6s | %-11s | %4s | %8s | %4s | %8s | %7s | %7s\n', ...
        'Mod', 'Pencere', 'Mref', 'As(Mref)', 'Mmin', 'As(Mmin)', 'Mmin/MK', 'Mmin/MH');
fprintf('%s\n', repmat('-', 1, 86));

As_curves = zeros(length(M_list), 4); % [Mod1_Rect, Mod1_Bart, Mod2_Rect, Mod2_Bart]
col_idx = 0;

for s = 1:size(senaryolar, 1)
    mod_adi = senaryolar{s, 1};
    fp_n    = senaryolar{s, 2};
    fs_n    = senaryolar{s, 3};
    d1      = senaryolar{s, 4};
    d2      = senaryolar{s, 5};
    M_kai   = senaryolar{s, 6};
    M_ham   = senaryolar{s, 7};
    fc_n    = 0.5 * (fp_n + fs_n);
    wc      = 2 * pi * fc_n;

    for p = 1:length(pencereler)
        col_idx = col_idx + 1;
        wname = pencereler{p};
        As_ref = NaN;
        M_min  = NaN;
        As_min = NaN;

        for idx = 1:length(M_list)
            M = M_list(idx);
            n_v = 0:(M - 1);
            alpha = (M - 1) / 2;
            hd = sin(wc * (n_v - alpha)) ./ (pi * (n_v - alpha));
            hd(alpha + 1) = wc / pi;

            if strcmp(wname, 'Dikdortgen')
                w_v = ones(1, M);
            else
                w_v = 1 - abs(n_v - alpha) * 2 / (M - 1);
            end

            h = w_v .* hd;
            h = h / sum(h);

            [H, w_rad] = freqz(h, 1, Nfft);
            f_n = w_rad / (2 * pi);
            mag = abs(H);

            pb_err = max(abs(mag(f_n <= fp_n) - 1));
            sb_max = max(mag(f_n >= fs_n));
            As_meas = -20 * log10(max(sb_max, 1e-15));
            As_curves(idx, col_idx) = As_meas;

            if M == M_ham
                As_ref = As_meas;
            end
            if isnan(M_min) && (pb_err <= d1) && (sb_max <= d2)
                M_min  = M;
                As_min = As_meas;
            end
        end

        fprintf('%-6s | %-11s | %4d | %5.2f dB | %4d | %5.2f dB | %6.2fx | %6.2fx\n', ...
                mod_adi, wname, M_ham, As_ref, M_min, As_min, M_min / M_kai, M_min / M_ham);
    end
end

csvwrite(fullfile(out_dir, 'mtarama_egrileri.csv'), [M_list, As_curves]);

fprintf('\n==========================================================================================\n');
fprintf('  2. YUKSEK COZUNURLUKLU (Nfft = %d) SINIR VE HAMMING DURDURMA BANDI DOGRULAMASI\n', Nfft_hi);
fprintf('==========================================================================================\n');

% Mod 1 Dikdortgen M = 65 kesin marj dogrulamasi
M = 65; fp_n = 0.15; fs_n = 0.25; fc_n = 0.20; wc = 2*pi*fc_n;
n_v = 0:(M-1); alpha = (M-1)/2;
hd = sin(wc*(n_v-alpha))./(pi*(n_v-alpha)); hd(alpha+1) = wc/pi;
h = hd / sum(hd);
[H, w_rad] = freqz(h, 1, Nfft_hi); f_n = w_rad/(2*pi); mag = abs(H);
sb_max = max(mag(f_n >= fs_n));
fprintf('Mod 1 Dikdortgen M=65: max|H_sb|=%.6f (< 0.020000), As=%.4f dB (> 33.9794 dB)\n', ...
        sb_max, -20*log10(sb_max));

% Mod 1 (M=33) ve Mod 2 (M=43) Hamming durdurma bandi egrileri
ham_data = zeros(Nfft, 3);
for sc = 1:2
    if sc == 1
        M = 33; fp_n = 0.15; fs_n = 0.25; fc_n = 0.20;
    else
        M = 43; fp_n = 0.10; fs_n = 0.18; fc_n = 0.14;
    end
    wc = 2 * pi * fc_n;
    n_v = 0:(M - 1); alpha = (M - 1) / 2;
    hd = sin(wc * (n_v - alpha)) ./ (pi * (n_v - alpha)); hd(alpha + 1) = wc / pi;
    w_v = 0.54 - 0.46 * cos(2 * pi * n_v / (M - 1));
    h = (w_v .* hd); h = h / sum(h);

    [H_plot, w_plot] = freqz(h, 1, Nfft);
    ham_data(:, 1) = w_plot / (2 * pi);
    ham_data(:, sc + 1) = 20 * log10(max(abs(H_plot), 1e-12));

    [H_hi, w_hi] = freqz(h, 1, Nfft_hi);
    f_hi = w_hi / (2 * pi); mag_hi = abs(H_hi);
    idx_sb = find(f_hi >= fs_n);
    [pk_sb, k_pk] = max(mag_hi(idx_sb));
    f_pk = f_hi(idx_sb(k_pk));
    [~, k_ed] = min(abs(f_hi - fs_n));
    As_ed = -20 * log10(mag_hi(k_ed));
    m_sb = mag_hi(idx_sb);
    loc = find(m_sb(2:end-1) > m_sb(1:end-2) & m_sb(2:end-1) > m_sb(3:end)) + 1;
    f_l1 = f_hi(idx_sb(loc(1)));
    As_l1 = -20 * log10(m_sb(loc(1)));
    fprintf('Mod %d Hamming M=%d: As_meas=%.2f dB @ f/fs=%.4f | Kenar(%.2f)=%.2f dB | 1.YanLob=%.2f dB @ f/fs=%.4f\n', ...
            sc, M, -20*log10(pk_sb), f_pk, fs_n, As_ed, As_l1, f_l1);
end

csvwrite(fullfile(out_dir, 'hamming_stopband_dogrulama.csv'), ham_data);
fprintf('Veriler kaydedildi: data/mtarama_egrileri.csv ve data/hamming_stopband_dogrulama.csv\n');
