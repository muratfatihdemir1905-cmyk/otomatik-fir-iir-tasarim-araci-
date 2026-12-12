% =========================================================================
% ORNEK_SENARYO_TESTLERI.M
% Otomatik filtre tasarim aracini iki farkli giris modunda dogrular ve
% rapor/grafikler icin verileri kaydeder:
%   - Senaryo A (Mod 1): Sadece kesim frekansi fc_norm = 0.20 (wc = 0.40*pi) girisi
%   - Senaryo B (Mod 2): Tam maske (fp_norm = 0.10, fs_norm = 0.18, d1 = 0.05, d2 = 0.01)
% =========================================================================

clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

% --- SENARYO A: MOD 1 (Sadece wc / fc girisi) ---
pA.mod = 1;
pA.fs  = 1000;
pA.fc_norm = 0.20;      % wc = 2*pi*0.20 = 0.40*pi rad/ornek (fc = 200 Hz)
pA.gecis_orani = 0.25;  % Otomatik fp = 0.15 (150 Hz), fstop = 0.25 (250 Hz)
pA.d1 = 0.05;
pA.d2 = 0.02;           % As = 33.98 dB
sonucA = filtre_tasarim_motoru(pA, false, 'senaryoA');

% --- SENARYO B: MOD 2 (Tam maske wp, ws, d1, d2 girisi) ---
pB.mod = 2;
pB.fs  = 4000;
pB.fp_norm = 0.10;      % wp = 2*pi*0.10 (fp = 400 Hz)
pB.fs_norm = 0.18;      % ws = 2*pi*0.18 (fstop = 720 Hz) -> Otomatik fc = 560 Hz
pB.d1 = 0.05;           % Rp = 0.4455 dB
pB.d2 = 0.01;           % As = 40.00 dB
sonucB = filtre_tasarim_motoru(pB, true, 'senaryoB');

fprintf('Her iki senaryo basariyla dogrulandi ve CSV dosyalari kaydedildi!\n');
