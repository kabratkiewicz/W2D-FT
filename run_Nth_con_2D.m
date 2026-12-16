% Author: Karol Abratkiewicz
% karol.abratkiewicz@pw.edu.pl
% Warsaw University of technology
% K. Abratkiewicz, P. Lewulis, "FArbitrary-Order Instantaneous Frequency
% Estimation for Windowed Two-Dimensional Fourier Transform Concentration,"
% in IEEE Signal Processing Letters, 2027

close all
clear
clc

fontsize = 40;
img_max_size = 1;
threshold = 20;

addpath("UTILS/");
addpath("CONC/");
Init_Env(fontsize, img_max_size);

fs = 101;
w = gausswin(fs,1);
t = linspace(-0.5, 0.5,fs);
B = 30;
C = 100;
D = 200;
A = -20;
x = exp(1j*2*pi*(D.*t.^4/4 + C.*t.^3/3 + B.*t.^2/2 + A.*t));
y = exp(1j*2*pi*(D.*t.^4/4 + C.*t.^3/3 + B.*t.^2/2 + A.*t));
signal = x.' .* y;

signal = awgn(signal, 0, "measured");

%% Transform parameters and display axes
NFFT_omega = 1024;
NFFT_eta = 1024;
sigma_t = 7;
sigma_r = 7;

T = size(signal, 1);
R = size(signal, 2);
r = t;

hT             = Gab_Gaussian_Window(t, sigma_t, 0, 0, 0);
hR             = Gab_Gaussian_Window(r, sigma_r, 0, 0, 0).';
hRhT          = hR  .* hT;
omega_bins = (-NFFT_omega/2:NFFT_omega/2-1)/NFFT_omega;
eta_bins = (-NFFT_eta/2:NFFT_eta/2-1)/NFFT_eta;
W2DFT_original = db(fftshift(fftshift(fft2(signal .* hRhT),1),2));

figure
imagesc(omega_bins, eta_bins, W2DFT_original);
set(gca,'ydir','normal');
xlabel('Normalized freq. freq. $\eta$')
ylabel('Normalized freq. freq. $\omega$')
colormap(turbo)
c = colorbar;
c.Label.String = 'Magnitude [dB]';
c.Label.Interpreter = 'latex';
c.TickLabelInterpreter = 'latex';
%% Concentration of order N = 1
N = 1;
W2DFT_con = W2DFT_Nth_2D_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
figure;
plot_db = db(abs(W2DFT_con), "power");
imagesc(eta_bins, omega_bins, plot_db);
set(gca, 'YDir', 'normal');
xlabel('Normalized freq. $\eta$', 'Interpreter', 'latex');
ylabel('Normalized freq. $\omega$', 'Interpreter', 'latex');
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


%% Concentration of order N = 2
N = 2;
W2DFT_con = W2DFT_Nth_2D_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
figure;
plot_db = db(abs(W2DFT_con), "power");
imagesc(eta_bins, omega_bins, plot_db);
set(gca, 'YDir', 'normal');
xlabel('Normalized freq. $\eta$', 'Interpreter', 'latex');
ylabel('Normalized freq. $\omega$', 'Interpreter', 'latex');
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

%% Concentration of order N = 3
N = 3;
W2DFT_con = W2DFT_Nth_2D_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
figure;
plot_db = db(abs(W2DFT_con), "power");
imagesc(eta_bins, omega_bins, plot_db);
set(gca, 'YDir', 'normal');
xlabel('Normalized freq. $\eta$', 'Interpreter', 'latex');
ylabel('Normalized freq. $\omega$', 'Interpreter', 'latex');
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

%% Concentration of order N = 4
N = 4;
W2DFT_con = W2DFT_Nth_2D_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N);
figure;
plot_db = db(abs(W2DFT_con), "power");
imagesc(eta_bins, omega_bins, plot_db);
set(gca, 'YDir', 'normal');
xlabel('Normalized freq. $\eta$', 'Interpreter', 'latex');
ylabel('Normalized freq. $\omega$', 'Interpreter', 'latex');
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
