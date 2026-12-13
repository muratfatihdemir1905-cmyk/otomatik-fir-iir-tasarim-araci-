function sonuc = filtre_tasarim_motoru(params, ciz_grafik, csv_prefix)
% =========================================================================
% FILTRE_TASARIM_MOTORU
% Girilen wc (kesim frekansi) veya (wp, ws, d1, d2) isterlerine gore
% FIR (Dikdortgen, Bartlett, Hanning, Hamming, Kaiser) ve
% IIR (Butterworth, Chebyshev Tip-I) sayisal filtrelerini OTOMATIK tasarlar,
% genlik/faz/grup gecikmesi ve hesaplama maliyeti analizini yapar.
%
% Kullanim:
%   Mod 1 (Sadece wc / fc girisi):
%     params.mod = 1;
%     params.fs  = 1000;          % Ornekleme frekansi (Hz)
%     params.fc_norm = 0.20;      % Normalize kesim frekansi fc/fs (0 < fc_norm < 0.5)
%     % Opsiyonel: params.gecis_orani = 0.25; params.d1 = 0.05; params.d2 = 0.02;
%
%   Mod 2 (Tam maske wp, ws, d1, d2 girisi):
%     params.mod = 2;
%     params.fs  = 4000;          % Ornekleme frekansi (Hz)
%     params.fp_norm = 0.10;      % Normalize gecirme siniri fp/fs
%     params.fs_norm = 0.18;      % Normalize durdurma siniri fstop/fs
%     params.d1 = 0.05;           % Gecirme bandi toleransi (1-d1)
%     params.d2 = 0.01;           % Durdurma bandi toleransi (d2)
% =========================================================================

pkg load signal;

if nargin < 2, ciz_grafik = true; end
if nargin < 3, csv_prefix = ''; end

%% 1. GIRIS PARAMETRELERINI OTOMATIK COZUMLE (MOD 1 veya MOD 2)
fs = params.fs;
Ts = 1 / fs;

if params.mod == 1
    % Sadece kesim frekansi wc (veya fc_norm) girildi -> wp ve ws otomatik uretilir
    fc_norm = params.fc_norm;
    if isfield(params, 'gecis_orani'), gecis_orani = params.gecis_orani; else, gecis_orani = 0.25; end
    if isfield(params, 'd1'), d1 = params.d1; else, d1 = 0.05; end
    if isfield(params, 'd2'), d2 = params.d2; else, d2 = 0.02; end

    % Gecis yari-genisligi (Nyquist siniri 0.5'i ve 0'i asmayacak sekilde)
    bw_half = min(gecis_orani * fc_norm, 0.45 * min(fc_norm, 0.5 - fc_norm));
    fp_norm = fc_norm - bw_half;
    fs_norm = fc_norm + bw_half;
    mod_adi = 'MOD 1 (Sadece Kesim Frekansi wc Girisi)';
else
    % Tam maske (wp, ws, d1, d2) girildi -> wc otomatik orta nokta olur
    fp_norm = params.fp_norm;
    fs_norm = params.fs_norm;
    fc_norm = (fp_norm + fs_norm) / 2;
    d1 = params.d1;
    d2 = params.d2;
    mod_adi = 'MOD 2 (Tam Maske wp, ws, d1, d2 Girisi)';
end

% Giris dogrulama (gecersiz parametreleri onle)
if fs <= 0
    error('Hata: Ornekleme frekansi fs pozitif olmalidir.');
end
if d1 <= 0 || d1 >= 1 || d2 <= 0 || d2 >= 1 || d2 >= (1 - d1)
    error('Hata: Toleranslar 0 < d2 < (1-d1) < 1 kosulunu saglamalidir.');
end
if fp_norm <= 0 || fs_norm >= 0.5 || fp_norm >= fs_norm
    error('Hata: Normalize frekanslar 0 < fp/fs < fstop/fs < 0.5 araliginda olmalidir.');
end

% Sayisal acisal frekanslar (rad/ornek) - ders notu notasyonu: w = 2*pi*(f/fs)
wp = 2 * pi * fp_norm;
ws = 2 * pi * fs_norm;
wc = 2 * pi * fc_norm;

fp_hz = fp_norm * fs;
fs_hz = fs_norm * fs;
fc_hz = fc_norm * fs;

Rp = -20 * log10(1 - d1);   % Gecirme bandi dalgalanmasi (dB)
As = -20 * log10(d2);       % Durdurma bandi bastirmasi (dB)

fprintf('\n===========================================================================\n');
fprintf('  OTOMATIK FIR / IIR SAYISAL FILTRE TASARIM SONUCLARI\n');
fprintf('  %s\n', mod_adi);
fprintf('===========================================================================\n');
fprintf('fs = %g Hz (Ts = %.4f ms)\n', fs, Ts*1000);
fprintf('Gecirme siniri  : fp/fs    = %.4f  (fp    = %.1f Hz,  wp = %.4f rad/ornek)\n', fp_norm, fp_hz, wp);
fprintf('Kesim frekansi  : fc/fs    = %.4f  (fc    = %.1f Hz,  wc = %.4f rad/ornek)\n', fc_norm, fc_hz, wc);
fprintf('Durdurma siniri : fstop/fs = %.4f  (fstop = %.1f Hz,  ws = %.4f rad/ornek)\n', fs_norm, fs_hz, ws);
fprintf('Toleranslar     : d1 = %.3f (Rp = %.3f dB),  d2 = %.3f (As = %.2f dB)\n\n', d1, Rp, d2, As);

%% 2. IIR TASARIMI: BILINEAR (TUSTIN) ON-BUKUM + ANALITIK N FORMULLERI
Wp = (2 / Ts) * tan(wp / 2);
Ws = (2 / Ts) * tan(ws / 2);
eps_val = sqrt(1 / ((1 - d1)^2) - 1);

% 2a. IIR BUTTERWORTH (Analitik N ve Kutuplar)
N_butt_exact = log10((1/d2^2 - 1) / (1/(1-d1)^2 - 1)) / (2 * log10(Ws / Wp));
Nb = max(1, ceil(N_butt_exact));
Wc_butt = Wp / (eps_val^(1 / Nb));
k_b = (0:(Nb-1))';
Sk_butt = Wc_butt * exp(1j * (pi/2 + (2*k_b + 1) * pi / (2 * Nb)));

[z_ba, p_ba, k_ba] = butter(Nb, Wc_butt, 's');
if max(abs(cplxpair(Sk_butt) - cplxpair(p_ba))) > 1e-6 * Wc_butt
    warning('Analitik Butterworth kutuplari ile butter() cikisi arasinda sapma saptandi.');
end
[zd_b, pd_b, kd_b] = bilinear(z_ba, p_ba, k_ba, Ts);
[B_butt, A_butt] = zp2tf(zd_b, pd_b, kd_b);

% 2b. IIR CHEBYSHEV TIP-I (Analitik N ve Elips Kutuplari)
num_c = log10((sqrt(1 - d2^2) + sqrt(1 - d2^2 * (1 + eps_val^2))) / (eps_val * d2));
den_c = log10((Ws / Wp) + sqrt((Ws / Wp)^2 - 1));
N_cheb_exact = num_c / den_c;
Nc = max(1, ceil(N_cheb_exact));

beta_c = ((sqrt(1 + eps_val^2) + 1) / eps_val)^(1 / Nc);
r1 = Wp * (beta_c^2 + 1) / (2 * beta_c);
r2 = Wp * (beta_c^2 - 1) / (2 * beta_c);
k_c = (0:(Nc-1))';
phik = pi/2 + (2*k_c + 1) * pi / (2 * Nc);
Sk_cheb = r2 * cos(phik) + 1j * r1 * sin(phik);

[z_ca, p_ca, k_ca] = cheby1(Nc, Rp, Wp, 's');
if max(abs(cplxpair(Sk_cheb) - cplxpair(p_ca))) > 1e-6 * Wp
    warning('Analitik Chebyshev kutuplari ile cheby1() cikisi arasinda sapma saptandi.');
end
[zd_c, pd_c, kd_c] = bilinear(z_ca, p_ca, k_ca, Ts);
[B_cheb, A_cheb] = zp2tf(zd_c, pd_c, kd_c);

fprintf('--- IIR ANALITIK MERTEBE HESABI (Tustin On-Bukumlu) ---\n');
fprintf('Wp = %.2f rad/s,  Ws = %.2f rad/s,  Ws/Wp = %.4f,  eps = %.4f\n', Wp, Ws, Ws/Wp, eps_val);
fprintf('Butterworth  : N_analitik = %.4f  =>  Nb = %d  (Wc = %.2f rad/s)\n', N_butt_exact, Nb, Wc_butt);
fprintf('Chebyshev-I  : N_analitik = %.4f  =>  Nc = %d  (beta = %.4f, r1 = %.1f, r2 = %.1f)\n\n', ...
    N_cheb_exact, Nc, beta_c, r1, r2);

%% 3. FIR TASARIMI: PENCERELEME YAKLASIMI (OTOMATIK M HESABI)
% h_d(n) = sin(wc*(n-alpha))/(pi*(n-alpha)), h(n) = w(n) .* h_d(n)
df_norm = fs_norm - fp_norm;   % Normalize gecis genisligi

% 3a. Kaiser Penceresi (As degerine gore otomatik beta ve M)
if As > 50
    beta_k = 0.1102 * (As - 8.7);
elseif As >= 21
    beta_k = 0.5842 * (As - 21)^0.4 + 0.07886 * (As - 21);
else
    beta_k = 0;
end
M_kai = ceil((As - 8) / (2.285 * (ws - wp))) + 1;
if mod(M_kai, 2) == 0, M_kai = M_kai + 1; end

% Kaiser uzunlugunu maskeyi tam saglayacak minimum tek sayiya otomatik ince-ayarla
Nfft = 4096;
M_kai_init = M_kai;
kai_ok = false;
for step = 0:40
    M_try = M_kai_init + 2 * step;
    h_try = fir1(M_try - 1, 2 * fc_norm, kaiser(M_try, beta_k));
    [H_try, w_try] = freqz(h_try, 1, Nfft);
    f_n_try = w_try / (2 * pi);
    pb_ok = max(abs(abs(H_try(f_n_try <= fp_norm)) - 1)) <= d1;
    sb_ok = max(abs(H_try(f_n_try >= fs_norm))) <= d2;
    M_kai = M_try;
    h_fir_kai = h_try;
    if pb_ok && sb_ok
        kai_ok = true;
        break;
    end
end

% 3b. Hamming Penceresi (df ~ 3.3/M -> teorik bastirma ~53 dB icindeyse ince-ayarla)
M_ham_init = ceil(3.3 / df_norm - 1e-12);
if mod(M_ham_init, 2) == 0, M_ham_init = M_ham_init + 1; end
max_step_ham = 40 * (As <= 53);
ham_ok = false;
for step = 0:max_step_ham
    M_try = M_ham_init + 2 * step;
    n_v = 0:(M_try - 1); alpha = (M_try - 1) / 2;
    hd = sin(wc * (n_v - alpha)) ./ (pi * (n_v - alpha)); hd(alpha + 1) = wc / pi;
    w_v = 0.54 - 0.46 * cos(2 * pi * n_v / (M_try - 1));
    h_try = w_v .* hd; h_try = h_try / sum(h_try);
    [H_try, w_try] = freqz(h_try, 1, Nfft);
    f_n_try = w_try / (2 * pi);
    M_ham = M_try; h_fir_ham = h_try;
    if (max(abs(abs(H_try(f_n_try <= fp_norm)) - 1)) <= d1) && (max(abs(H_try(f_n_try >= fs_norm))) <= d2)
        ham_ok = true; break;
    end
end

% 3c. Hanning Penceresi (df ~ 3.1/M -> teorik bastirma ~44 dB icindeyse ince-ayarla)
M_han_init = ceil(3.1 / df_norm - 1e-12);
if mod(M_han_init, 2) == 0, M_han_init = M_han_init + 1; end
max_step_han = 40 * (As <= 44);
han_ok = false;
for step = 0:max_step_han
    M_try = M_han_init + 2 * step;
    n_v = 0:(M_try - 1); alpha = (M_try - 1) / 2;
    hd = sin(wc * (n_v - alpha)) ./ (pi * (n_v - alpha)); hd(alpha + 1) = wc / pi;
    w_v = 0.5 * (1 - cos(2 * pi * n_v / (M_try - 1)));
    h_try = w_v .* hd; h_try = h_try / sum(h_try);
    [H_try, w_try] = freqz(h_try, 1, Nfft);
    f_n_try = w_try / (2 * pi);
    M_han = M_try; h_fir_han = h_try;
    if (max(abs(abs(H_try(f_n_try <= fp_norm)) - 1)) <= d1) && (max(abs(H_try(f_n_try >= fs_norm))) <= d2)
        han_ok = true; break;
    end
end

% 3d. Bartlett ve Dikdortgen Pencereler (Hamming ile ayni M_ham uzunlugunda kiyas icin)
M_ref = M_ham;
n_r = 0:(M_ref - 1); alpha_r = (M_ref - 1) / 2;
hd_r = sin(wc * (n_r - alpha_r)) ./ (pi * (n_r - alpha_r)); hd_r(alpha_r + 1) = wc / pi;

w_rect = ones(1, M_ref);
h_fir_rect = (w_rect .* hd_r); h_fir_rect = h_fir_rect / sum(h_fir_rect);

w_bart = 1 - abs(n_r - alpha_r) * 2 / (M_ref - 1);
h_fir_bart = (w_bart .* hd_r); h_fir_bart = h_fir_bart / sum(h_fir_bart);

fprintf('--- FIR PENCERELEME OTOMATIK UZUNLUK (M) HESABI ---\n');
fprintf('Kaiser (beta=%.3f): M = %d | Hanning: M = %d | Hamming: M = %d\n', beta_k, M_kai, M_han, M_ham);
fprintf('Bartlett & Dikdortgen (karsilastirma icin): M = %d\n\n', M_ref);

%% 4. FREKANS CEVABI, FAZ CEVABI, GRUP GECIKMESI VE KARARLILIK ANALIZI
[H_butt, w_rad] = freqz(B_butt, A_butt, Nfft);
[H_cheb, ~]     = freqz(B_cheb, A_cheb, Nfft);
[H_kai,  ~]     = freqz(h_fir_kai,  1, Nfft);
[H_han,  ~]     = freqz(h_fir_han,  1, Nfft);
[H_ham,  ~]     = freqz(h_fir_ham,  1, Nfft);
[H_bart, ~]     = freqz(h_fir_bart, 1, Nfft);
[H_rect, ~]     = freqz(h_fir_rect, 1, Nfft);

f_norm = w_rad / (2 * pi);      % 0 .. 0.5 normalize frekans ekseni
f_hz   = f_norm * fs;

w_state = warning('off', 'all');
[gd_butt, ~] = grpdelay(B_butt, A_butt, Nfft);
[gd_cheb, ~] = grpdelay(B_cheb, A_cheb, Nfft);
[gd_kai,  ~] = grpdelay(h_fir_kai,  1, Nfft);
[gd_han,  ~] = grpdelay(h_fir_han,  1, Nfft);
[gd_ham,  ~] = grpdelay(h_fir_ham,  1, Nfft);
[gd_bart, ~] = grpdelay(h_fir_bart, 1, Nfft);
[gd_rect, ~] = grpdelay(h_fir_rect, 1, Nfft);
warning(w_state);

idx_pb = find(f_norm <= fp_norm);
idx_sb = find(f_norm >= fs_norm);

names   = {'IIR Butterworth', 'IIR Chebyshev-I', 'FIR Kaiser', 'FIR Hanning', 'FIR Hamming', 'FIR Bartlett', 'FIR Dikdortgen'};
Hs      = {H_butt, H_cheb, H_kai, H_han, H_ham, H_bart, H_rect};
gds     = {gd_butt, gd_cheb, gd_kai, gd_han, gd_ham, gd_bart, gd_rect};
orders  = [Nb, Nc, M_kai, M_han, M_ham, M_ref, M_ref];
is_iir  = [1, 1, 0, 0, 0, 0, 0];
As_poly = {A_butt, A_cheb, 1, 1, 1, 1, 1};

fprintf('--- KAPSAMLI OTOMATIK KARSILASTIRMA TABLOSU ---\n');
fprintf('%-16s | %3s | %4s | %4s | %4s | %6s | %6s | %6s | %6s | %7s | %-7s\n', ...
    'Filtre', 'N/M', 'Carp', 'Topl', 'z^-1', 'PB_dB', 'SB_dB', 'OrtGD', 'dGD_PB', 'max|p|', 'Maske');
fprintf('%s\n', repmat('-', 1, 98));

tablo = zeros(length(names), 10);
for i = 1:length(names)
    H = Hs{i}; gd = gds{i};
    if is_iir(i)
        n_m = 2*orders(i) + 1; n_a = 2*orders(i); n_d = orders(i);
        max_p = max(abs(roots(As_poly{i})));
    else
        n_m = orders(i); n_a = orders(i) - 1; n_d = orders(i) - 1;
        max_p = 0.0;
    end
    mag_pb = abs(H(idx_pb));
    mag_sb = abs(H(idx_sb));
    pb_db = -20 * log10(min(mag_pb) / max(mag_pb));
    sb_db = -20 * log10(max(mag_sb));
    gd_mean = mean(gd(idx_pb));
    gd_var  = max(gd(idx_pb)) - min(gd(idx_pb));

    pb_ok = (min(mag_pb) >= (1 - 1.01 * d1)) && (max(mag_pb) <= (1 + 1.01 * d1));
    sb_ok = (max(mag_sb) <= (1.01 * d2));
    ok_flag = pb_ok && sb_ok && (max_p < 1.0);
    if ok_flag, durum = 'GECTI'; else, durum = 'KALDI'; end

    tablo(i, :) = [orders(i), n_m, n_a, n_d, pb_db, sb_db, gd_mean, gd_var, max_p, ok_flag];
    fprintf('%-16s | %3d | %4d | %4d | %4d | %6.3f | %6.2f | %6.2f | %6.2f | %7.4f | %-7s\n', ...
        names{i}, orders(i), n_m, n_a, n_d, pb_db, sb_db, gd_mean, gd_var, max_p, durum);
end

if tablo(1, 9) >= 1.0 || tablo(2, 9) >= 1.0
    fprintf('\n[UYARI] Cok yuksek IIR mertebesi nedeniyle tek polinom (B,A) sayisal kararsizliga ugradi!\n');
    fprintf('        Pratik uygulamada SOS (kaskat 2. derece bloklar) kullanilmalidir.\n');
end

if ~kai_ok || (~ham_ok && max_step_ham > 0) || (~han_ok && max_step_han > 0)
    fprintf('\n[UYARI] Bazi FIR pencerelerde arama sinirina ulasildi; son denenen uzunluk gosterilmektedir.\n');
end

fprintf('\n--- OTOMATIK MUHENDISLIK ONERISI ---\n');
gecen_idx = find(tablo(:, 10) == 1);
if ~isempty(gecen_idx)
    [~, k_min] = min(tablo(gecen_idx, 2));
    idx_min = gecen_idx(k_min);
    fprintf('* En dusuk hesaplama maliyeti icin : %-15s (N/M=%d, %d carpma/ornek, dGD=%.2f)\n', ...
        names{idx_min}, tablo(idx_min,1), tablo(idx_min,2), tablo(idx_min,8));
else
    fprintf('* En dusuk hesaplama maliyeti icin : Maskeyi saglayan filtre bulunamadi.\n');
end
if tablo(1, 10) == 1
    fprintf('* Duz gecirme bandi (IIR) icin     : IIR Butterworth (N=%d, %d carpma/ornek, dGD=%.2f)\n', ...
        tablo(1,1), tablo(1,2), tablo(1,8));
else
    fprintf('* Duz gecirme bandi (IIR) icin     : IIR Butterworth maskeyi veya kararliligi saglayamadi.\n');
end
gecen_fir = gecen_idx(gecen_idx >= 3);
if ~isempty(gecen_fir)
    [~, k_fir] = min(tablo(gecen_fir, 2));
    idx_fir = gecen_fir(k_fir);
    fprintf('* Dogrusal fazli (sabit GD) FIR    : %-15s (M=%d, %d carpma/ornek, dGD=0.00)\n\n', ...
        names{idx_fir}, tablo(idx_fir,1), tablo(idx_fir,2));
else
    fprintf('* Dogrusal fazli (sabit GD) FIR    : Maskeyi saglayan FIR penceresi bulunamadi.\n\n');
end

%% 5. OPSIYONEL CSV DISA AKTARIM (YAYIN GRAFIKLERI ICIN)
if ~isempty(csv_prefix)
    out_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    freq_out = [f_norm(:), f_hz(:), ...
                abs(H_butt(:)), abs(H_cheb(:)), abs(H_kai(:)), abs(H_han(:)), abs(H_ham(:)), abs(H_bart(:)), abs(H_rect(:)), ...
                angle(H_butt(:))*180/pi, angle(H_cheb(:))*180/pi, angle(H_kai(:))*180/pi, angle(H_ham(:))*180/pi, ...
                unwrap(angle(H_butt(:)))*180/pi, unwrap(angle(H_cheb(:)))*180/pi, unwrap(angle(H_kai(:)))*180/pi, unwrap(angle(H_ham(:)))*180/pi, ...
                gd_butt(:), gd_cheb(:), gd_kai(:), gd_ham(:)];
    csvwrite(fullfile(out_dir, [csv_prefix, '_frekans.csv']), freq_out);
    csvwrite(fullfile(out_dir, [csv_prefix, '_tablo.csv']), tablo);
    csvwrite(fullfile(out_dir, [csv_prefix, '_ozet.csv']), [fs, fp_norm, fc_norm, fs_norm, d1, d2, N_butt_exact, Nb, N_cheb_exact, Nc, beta_k, M_kai, M_han, M_ham]);
    csvwrite(fullfile(out_dir, [csv_prefix, '_fir_imp.csv']), [n_r(:), h_fir_rect(:), h_fir_bart(:), h_fir_ham(:)]);
end

%% 6. OTOMATIK GRAFIKLER (GENLIK + FAZ + GRUP GECIKMESI + DARBE CEVABI)
if ciz_grafik
    % FIGURE 1: FIR Pencereleme (h(n), Genlik + Maske, Faz)
    figure(1); clf;
    subplot(3,1,1);
    stem(0:(M_ref-1), [h_fir_rect(:), h_fir_bart(:), h_fir_ham(:)], 'filled', 'MarkerSize', 3);
    grid on; xlabel('Zaman, n'); ylabel('h(n)');
    title(sprintf('FIR Darbe Cevaplari (M = %d, fc/fs = %.3f)', M_ref, fc_norm));
    legend('Dikdortgen', 'Bartlett', 'Hamming');

    subplot(3,1,2);
    plot(f_norm, abs(H_kai), 'g-', 'LineWidth', 1.6); hold on;
    plot(f_norm, abs(H_ham), 'm-', 'LineWidth', 1.5);
    plot(f_norm, abs(H_han), 'b--', 'LineWidth', 1.3);
    plot(f_norm, abs(H_bart), 'c-.', 'LineWidth', 1.2);
    plot(f_norm, abs(H_rect), 'r:', 'LineWidth', 1.3);
    plot([0 fp_norm], (1+d1)*[1 1], 'k--', [0 fp_norm], (1-d1)*[1 1], 'k--', [fs_norm 0.5], d2*[1 1], 'k--', 'LineWidth', 1.1);
    grid on; xlim([0 0.5]); ylim([0 1.15]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Genlik |H(w)|');
    title('FIR Pencereleme Genlik Cevaplari ve Tasarim Maskesi');
    legend(sprintf('Kaiser (M=%d)', M_kai), sprintf('Hamming (M=%d)', M_ham), sprintf('Hanning (M=%d)', M_han), ...
           sprintf('Bartlett (M=%d)', M_ref), sprintf('Dikdortgen (M=%d)', M_ref), 'Maske');

    subplot(3,1,3);
    plot(f_norm, angle(H_kai)*180/pi, 'g-', 'LineWidth', 1.3); hold on;
    plot(f_norm, angle(H_ham)*180/pi, 'm--', 'LineWidth', 1.3);
    grid on; xlim([0 0.5]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Faz (derece)');
    title('FIR Faz Cevabi (Dogrusal Faz)');

    % FIGURE 2: IIR Butterworth vs Chebyshev Tip-I
    figure(2); clf;
    subplot(2,1,1);
    plot(f_norm, abs(H_butt), 'b-', 'LineWidth', 1.6); hold on;
    plot(f_norm, abs(H_cheb), 'r-', 'LineWidth', 1.6);
    plot([0 fp_norm], (1+d1)*[1 1], 'k--', [0 fp_norm], (1-d1)*[1 1], 'k--', [fs_norm 0.5], d2*[1 1], 'k--', 'LineWidth', 1.1);
    grid on; xlim([0 0.5]); ylim([0 1.15]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Genlik |H(w)|');
    title(sprintf('IIR Sayisal Genlik Cevabi (Butterworth N=%d vs Chebyshev-I N=%d)', Nb, Nc));
    legend(sprintf('Butterworth (N=%d)', Nb), sprintf('Chebyshev-I (N=%d)', Nc), 'Maske');

    subplot(2,1,2);
    plot(f_norm, angle(H_butt)*180/pi, 'b-', 'LineWidth', 1.5); hold on;
    plot(f_norm, angle(H_cheb)*180/pi, 'r-', 'LineWidth', 1.5);
    grid on; xlim([0 0.5]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Faz (derece)');
    title('IIR Sayisal Faz Cevabi');
    legend(sprintf('Butterworth (N=%d)', Nb), sprintf('Chebyshev-I (N=%d)', Nc));

    % FIGURE 3: FIR vs IIR Ortak Karsilastirma (Genlik dB, Acilmis Faz, Grup Gecikmesi)
    figure(3); clf;
    subplot(3,1,1);
    plot(f_norm, 20*log10(abs(H_butt)+1e-12), 'b-', 'LineWidth', 1.5); hold on;
    plot(f_norm, 20*log10(abs(H_cheb)+1e-12), 'r-', 'LineWidth', 1.5);
    plot(f_norm, 20*log10(abs(H_kai)+1e-12),  'g--', 'LineWidth', 1.5);
    plot(f_norm, 20*log10(abs(H_ham)+1e-12),  'm-.', 'LineWidth', 1.5);
    plot([fs_norm 0.5], [-As -As], 'k--', 'LineWidth', 1.1);
    grid on; xlim([0 0.5]); ylim([-80 5]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Genlik (dB)');
    title('FIR ve IIR Ortak Genlik Cevabi (dB)');
    legend(sprintf('Butterworth (N=%d)', Nb), sprintf('Chebyshev-I (N=%d)', Nc), ...
           sprintf('FIR Kaiser (M=%d)', M_kai), sprintf('FIR Hamming (M=%d)', M_ham), sprintf('-%.0f dB Siniri', As));

    subplot(3,1,2);
    plot(f_norm, unwrap(angle(H_butt))*180/pi, 'b-', 'LineWidth', 1.5); hold on;
    plot(f_norm, unwrap(angle(H_cheb))*180/pi, 'r-', 'LineWidth', 1.5);
    plot(f_norm, unwrap(angle(H_kai))*180/pi,  'g--', 'LineWidth', 1.5);
    plot(f_norm, unwrap(angle(H_ham))*180/pi,  'm-.', 'LineWidth', 1.5);
    grid on; xlim([0 fp_norm]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Acilmis Faz (derece)');
    title('Gecirme Bandi Faz Cevabi Karsilastirmasi');

    subplot(3,1,3);
    plot(f_norm, gd_butt, 'b-', 'LineWidth', 1.5); hold on;
    plot(f_norm, gd_cheb, 'r-', 'LineWidth', 1.5);
    plot(f_norm, gd_kai,  'g--', 'LineWidth', 1.5);
    plot(f_norm, gd_ham,  'm-.', 'LineWidth', 1.5);
    grid on; xlim([0 fp_norm]);
    xlabel('Normalize Frekans (f / fs)'); ylabel('Grup Gecikmesi (ornek)');
    title('Gecirme Bandi Grup Gecikmesi \tau_g(f) Karsilastirmasi');
end

%% 7. SONUC YAPISINI DONDUR
sonuc.params = params;
sonuc.Nb = Nb; sonuc.Nc = Nc;
sonuc.M_kai = M_kai; sonuc.M_han = M_han; sonuc.M_ham = M_ham;
sonuc.B_butt = B_butt; sonuc.A_butt = A_butt;
sonuc.B_cheb = B_cheb; sonuc.A_cheb = A_cheb;
sonuc.names = names;
sonuc.h_kai = h_fir_kai; sonuc.h_han = h_fir_han; sonuc.h_ham = h_fir_ham;
sonuc.tablo = tablo;
end
