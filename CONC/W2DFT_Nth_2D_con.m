function [W2DFT_con] = W2DFT_Nth_2D_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N)

W2DFT_con = zeros(NFFT_omega, NFFT_eta);
W2DFT_tnh = zeros(NFFT_omega, NFFT_eta, 2*(N-1)+1);
W2DFT_rnh = zeros(NFFT_omega, NFFT_eta, 2*(N-1)+1);
T = size(signal, 1);
R = size(signal, 2);
t = (0:T-1) - floor(T/2);
r = (0:R-1) - floor(R/2);

for i = 1:2*(N-1)+1

    hT             = Gab_Gaussian_Window(t, sigma_t, 0, (i-1), 0);
    hR             = Gab_Gaussian_Window(r, sigma_r, 0, 0, 0).';
    t_hRhT          = hR  .* hT;
    W2DFT_tnh(:,:,i) = fftshift(fftshift(fft2(signal .* t_hRhT,NFFT_omega, NFFT_eta),1),2);

    hT             = Gab_Gaussian_Window(t, sigma_t, 0, 0, 0);
    hR             = Gab_Gaussian_Window(r, sigma_r, 0, (i-1), 0).';
    r_hRhT          = hR  .* hT;
    W2DFT_rnh(:,:,i) = fftshift(fftshift(fft2(signal .* r_hRhT,NFFT_omega, NFFT_eta),1),2);

end

W2DFT_original =  W2DFT_tnh(:,:,1);

W2DFT_ntnh = zeros(NFFT_omega, NFFT_eta, N);
W2DFT_nrnh = zeros(NFFT_omega, NFFT_eta, N);

W2DFT_dtnh = zeros(NFFT_omega, NFFT_eta, N);
W2DFT_drnh = zeros(NFFT_omega, NFFT_eta, N);

for k = 1:N
    if k > 1
        hT             = Gab_Gaussian_Window(t, sigma_t, 0, (k-2), 0);
        hR             = Gab_Gaussian_Window(r, sigma_r, 0, 0, 0).';
        t_hRhT          = hR  .* hT;
        W2DFT_ntnh(:,:,k) = (k-1) * fftshift(fftshift(fft2(signal .* t_hRhT,NFFT_omega, NFFT_eta),1),2);

        hT             = Gab_Gaussian_Window(t, sigma_t, 0, 0, 0);
        hR             = Gab_Gaussian_Window(r, sigma_r, 0, (k-2), 0).';
        r_hRhT          = hR  .* hT;
        W2DFT_nrnh(:,:,k) = (k-1) * fftshift(fftshift(fft2(signal .* r_hRhT,NFFT_omega, NFFT_eta),1),2);
    end

    hT             = Gab_Gaussian_Window(t, sigma_t, 1, (k-1), 0);
    hR             = Gab_Gaussian_Window(r, sigma_r, 0, 0, 0).';
    dtnh           = hR  .* hT;
    W2DFT_dtnh(:,:,k) = fftshift(fftshift(fft2(signal .* dtnh,NFFT_omega, NFFT_eta),1),2);


    hT             = Gab_Gaussian_Window(t, sigma_t, 0, 0, 0);
    hR             = Gab_Gaussian_Window(r, sigma_r, 1, (k-1), 0).';
    drnh           = hR  .* hT;
    W2DFT_drnh(:,:,k) = fftshift(fftshift(fft2(signal .* drnh,NFFT_omega, NFFT_eta),1),2);
end
omega_bins = (1 : NFFT_omega);
eta_bins   = (1 : NFFT_eta);

for i = 1 : NFFT_omega
    for j = 1 : NFFT_eta

        momT = reshape(W2DFT_tnh(i,j,:), [], 1);

        Dt = hankel(momT(1:N), momT(N:end).' );

        tmpUt = squeeze(W2DFT_ntnh(i, j, :));
        tmpUt = tmpUt(:);
        tmpVt = squeeze(W2DFT_dtnh(i, j, :));
        tmpVt = tmpVt(:);
        Ut = Dt;
        Ut(:,1) = tmpUt;

        Vt = Dt;
        Vt(:,1) = tmpVt;
        momR = reshape(W2DFT_rnh(i,j,:), [], 1);
        Dr = hankel(momR(1:N), momR(N:end).' );

        tmpUr = reshape(W2DFT_nrnh(i,j,:), [], 1);
        tmpVr = reshape(W2DFT_drnh(i,j,:), [], 1);

        Ur = Dr;
        Ur(:,1) = tmpUr;

        Vr = Dr;
        Vr(:,1) = tmpVr;

        if rcond(Dt) < 1e-12 || rcond(Dr) < 1e-12
            continue
        end

        ratioT = (det(Ut) + det(Vt)) / det(Dt);
        ratioR = (det(Ur) + det(Vr)) / det(Dr);

        omega_idx = round(omega_bins(i) - NFFT_omega * imag(ratioT)/(2*pi));
        eta_idx = round(eta_bins(j) - NFFT_eta * imag(ratioR)/(2*pi));


        if omega_idx < 1 || omega_idx > NFFT_omega
            continue
        end

        if eta_idx < 1 || eta_idx > NFFT_eta
            continue
        end

        W2DFT_con(omega_idx,eta_idx) = W2DFT_con(omega_idx,eta_idx) + W2DFT_original(i,j);
    end

end
