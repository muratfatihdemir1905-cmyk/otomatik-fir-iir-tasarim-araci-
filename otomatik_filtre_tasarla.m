% =========================================================================
% OTOMATIK_FILTRE_TASARLA.M  (Etkilesimli GNU Octave Filtre Tasarim Araci)
% =========================================================================
% Kullanici yalnizca kesim frekansini (wc / fc) VEYA tam maskeyi (wp, ws, d1, d2)
% girer; program FIR (Dikdortgen, Bartlett, Hanning, Hamming, Kaiser) ve
% IIR (Butterworth, Chebyshev Tip-I) filtrelerini otomatik olarak tasarlar,
% N ve M mertebelerini hesaplar, genlik/faz/grup gecikmesi grafiklerini cizer.
%
% Calistirma: GNU Octave'da acip F5'e basin veya komut satirinda:
%   run('otomatik_filtre_tasarla.m')
% =========================================================================

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

fprintf('===========================================================================\n');
fprintf('   OTOMATIK FIR / IIR SAYISAL FILTRE TASARIM VE ANALIZ ARACI (OCTAVE)\n');
fprintf('===========================================================================\n');
fprintf('Tasarim giris modunu secin:\n');
fprintf('  [1] Sadece Kesim Frekansi (fc veya fc/fs) Gir -> wp, ws, N, M otomatik hesaplansin\n');
fprintf('  [2] Tam Maske (fp, fstop, d1, d2) Gir         -> wc, N, M otomatik hesaplansin\n\n');

secim = input('Seciminiz (1 veya 2) [Varsayilan: 1]: ');
if isempty(secim) || (secim ~= 1 && secim ~= 2), secim = 1; end

params.mod = secim;

if secim == 1
    fprintf('\n--- MOD 1: SADECE KESIM FREKANSI GIRISI ---\n');
    fs_in = input('Ornekleme frekansi fs (Hz) [Varsayilan: 1000]: ');
    if isempty(fs_in), fs_in = 1000; end
    params.fs = fs_in;

    fprintf('Kesim frekansini Hz (ornegin 200) veya normalize fc/fs (0..0.5 arasi, ornegin 0.20) girin.\n');
    fprintf('(Not: Radyan wc = 2*pi*0.20 girmek isterseniz 0.20 yazmaniz yeterlidir.)\n');
    fc_in = input('Kesim frekansi fc [Varsayilan: 0.20]: ');
    if isempty(fc_in), fc_in = 0.20; end

    if fc_in >= 0.5
        params.fc_norm = fc_in / params.fs;
    else
        params.fc_norm = fc_in;
    end
    if params.fc_norm <= 0 || params.fc_norm >= 0.5
        error('Hata: Kesim frekansi 0 ile fs/2 (%g Hz) arasinda olmalidir!', params.fs/2);
    end

    d1_in = input('Gecirme bandi toleransi d1 [Varsayilan: 0.05]: ');
    if isempty(d1_in), d1_in = 0.05; end
    d2_in = input('Durdurma bandi toleransi d2 [Varsayilan: 0.02 -> 34 dB]: ');
    if isempty(d2_in), d2_in = 0.02; end
    params.d1 = d1_in;
    params.d2 = d2_in;
    params.gecis_orani = 0.25;
else
    fprintf('\n--- MOD 2: TAM TASARIM MASKESI (wp, ws, d1, d2) GIRISI ---\n');
    fs_in = input('Ornekleme frekansi fs (Hz) [Varsayilan: 4000]: ');
    if isempty(fs_in), fs_in = 4000; end
    params.fs = fs_in;

    fprintf('Gecirme ve durdurma frekanslarini Hz veya normalize (0..0.5) olarak girin:\n');
    fp_in = input('Gecirme bandi siniri fp [Varsayilan: 0.10]: ');
    if isempty(fp_in), fp_in = 0.10; end
    fstop_in = input('Durdurma bandi siniri fstop [Varsayilan: 0.18]: ');
    if isempty(fstop_in), fstop_in = 0.18; end

    if fp_in >= 0.5, params.fp_norm = fp_in / params.fs; else, params.fp_norm = fp_in; end
    if fstop_in >= 0.5, params.fs_norm = fstop_in / params.fs; else, params.fs_norm = fstop_in; end

    d1_in = input('Gecirme bandi toleransi d1 [Varsayilan: 0.05]: ');
    if isempty(d1_in), d1_in = 0.05; end
    d2_in = input('Durdurma bandi toleransi d2 [Varsayilan: 0.01 -> 40 dB]: ');
    if isempty(d2_in), d2_in = 0.01; end
    params.d1 = d1_in;
    params.d2 = d2_in;
end


% Otomatik tasarimi calistir ve 3 grafigi ciz!
sonuc = filtre_tasarim_motoru(params, true, '');
