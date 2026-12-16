% Author: Karol Abratkiewicz
% karol.abratkiewicz@pw.edu.pl  
% Warsaw University of technology
% K. Abratkiewicz, P. Lewulis, "FArbitrary-Order Instantaneous Frequency 
% Estimation for Windowed Two-Dimensional Fourier Transform Concentration," 
% in IEEE Signal Processing Letters, 2027

close all;
clear;
clc;

fontsize = 25;
img_max_size = 1;
threshold = 50;

addpath("UTILS/");
addpath("CONC/");
Init_Env(fontsize, img_max_size);

fs = 101;
t = linspace(-0.5, 0.5, fs);

B = 30;
C = 100;
D = 200;
A = -20;

x = exp(1j*2*pi*(D.*t.^4/4 + C.*t.^3/3 + B.*t.^2/2 + A.*t));
y = x;
x = x.' .* y;

signal = awgn(x, 50, "measured");

NFFT_omega = 128;
NFFT_eta = 128;
sigma_t = 7;
sigma_r = 7;

T = size(signal, 1);
R = size(signal, 2);
t = 1:T;
r = 1:R;
omega_bins = (-NFFT_omega/2:NFFT_omega/2-1)/NFFT_omega;
eta_bins = (-NFFT_eta/2:NFFT_eta/2-1)/NFFT_eta;
tr_cut = [20, 50, 80];
wn_cut = [10, 64, 110];

%% Concentration of order N = 1
N = 2;
W2DFT_con = W2DFT_Nth_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
ren_con_1 = Renyi_Entropy_4D(abs(W2DFT_con).^2)
for i = 1:3
    figure;
    subplot(2, 2, 1);
    plot_db = db(abs(squeeze(W2DFT_con(:, :, tr_cut(i), tr_cut(i)))).^2, "power");
    imagesc(eta_bins, omega_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Normalized $\eta$', 'Interpreter', 'latex');
    ylabel('Normalized $\omega$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 2);
    plot_db = db(abs(squeeze(W2DFT_con(wn_cut(i), :, :, tr_cut(i)))).^2, "power");
    imagesc(t, eta_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Time $t$ samples', 'Interpreter', 'latex');
    ylabel('Normalized $\eta$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 3);
    plot_db = db(abs(squeeze(W2DFT_con(wn_cut(i), wn_cut(i), :, :))).^2, "power");
    imagesc(r, t, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Space $r$ samples', 'Interpreter', 'latex');
    ylabel('Time $t$ samples', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 4);
    plot_db = db(abs(squeeze(W2DFT_con(:, wn_cut(i), tr_cut(i), :))).^2, "power");
    imagesc(r, omega_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Space $r$ samples', 'Interpreter', 'latex');
    ylabel('Normalized $\omega$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

end

%% Concentration of order N = 2
N = 3;
W2DFT_con = W2DFT_Nth_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
ren_con_2 = Renyi_Entropy_4D(abs(W2DFT_con).^2)
for i = 1:3
    figure;
    subplot(2, 2, 1);
    plot_db = db(abs(squeeze(W2DFT_con(:, :, tr_cut(i), tr_cut(i)))).^2, "power");
    imagesc(eta_bins, omega_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Normalized $\eta$', 'Interpreter', 'latex');
    ylabel('Normalized $\omega$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 2);
    plot_db = db(abs(squeeze(W2DFT_con(wn_cut(i), :, :, tr_cut(i)))).^2, "power");
    imagesc(t, eta_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Time $t$ samples', 'Interpreter', 'latex');
    ylabel('Normalized $\eta$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 3);
    plot_db = db(abs(squeeze(W2DFT_con(wn_cut(i), wn_cut(i), :, :))).^2, "power");
    imagesc(r, t, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Space $r$ samples', 'Interpreter', 'latex');
    ylabel('Time $t$ samples', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

    subplot(2, 2, 4);
    plot_db = db(abs(squeeze(W2DFT_con(:, wn_cut(i), tr_cut(i), :))).^2, "power");
    imagesc(r, omega_bins, plot_db);
    set(gca, 'YDir', 'normal');
    xlabel('Space $r$ samples', 'Interpreter', 'latex');
    ylabel('Normalized $\omega$', 'Interpreter', 'latex');
    colormap("turbo");
    c = colorbar;
    c.Label.String = 'Magnitude [dB]';
    c.Label.Interpreter = 'latex';
    c.TickLabelInterpreter = 'latex';
    plot_max = max(plot_db(:));
    if ~isfinite(plot_max)
        plot_max = 0;
    end
    clim([plot_max - threshold, plot_max]);

end
