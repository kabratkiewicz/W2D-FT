function [W2DFT_con] = W2DFT_Nth_con(signal, sigma_t, sigma_r, NFFT_omega, NFFT_eta, N)

T = size(signal, 1);
R = size(signal, 2);
W2DFT_con = zeros(NFFT_omega, NFFT_eta, T, R);
W2DFT_tnh = zeros(NFFT_omega, NFFT_eta, T, R, 2*(N-1)+1);
W2DFT_rnh = zeros(NFFT_omega, NFFT_eta, T, R, 2*(N-1)+1);


for i = 1:2*(N-1)+1 
    W2DFT_tnh(:,:,:,:,i) = W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 0, 0, (i-1), 0);
    W2DFT_rnh(:,:,:,:,i) = W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 0, 0, 0, (i-1));
end

W2DFT_original =  W2DFT_tnh(:,:,:,:,1);

W2DFT_ntnh = zeros(NFFT_omega, NFFT_eta, T, R, N);
W2DFT_nrnh = zeros(NFFT_omega, NFFT_eta, T, R, N);


W2DFT_dtnh = zeros(NFFT_omega, NFFT_eta, T, R, N);
W2DFT_drnh = zeros(NFFT_omega, NFFT_eta, T, R, N);

for k = 1:N
    if k > 1
        W2DFT_ntnh(:,:,:,:,k) = (k-1) * W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 0, 0, k-2, 0);
        W2DFT_nrnh(:,:,:,:,k) = (k-1) * W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 0, 0, 0, k-2);
    end
    W2DFT_dtnh(:,:,:,:,k) = W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 1, 0, k-1, 0);
    W2DFT_drnh(:,:,:,:,k) = W2DFT_Gauss(signal, NFFT_omega, NFFT_eta, sigma_t, sigma_r, 0, 1, 0, k-1);
end
omega_bins = (1 : NFFT_omega);
eta_bins   = (1 : NFFT_eta);
for tshift = 1 : T
    for rshift = 1 : R
        for i = 1 : NFFT_omega
            for j = 1 : NFFT_eta

                momT = reshape(W2DFT_tnh(i,j,tshift,rshift,:), [], 1);

                Dt = hankel(momT(1:N), momT(N:end).' );  

                tmpUt = squeeze(W2DFT_ntnh(i,j, tshift,rshift,:));
                tmpUt = tmpUt(:);
                tmpVt = squeeze(W2DFT_dtnh(i,j, tshift,rshift,:));
                tmpVt = tmpVt(:);
                Ut = Dt;
                Ut(:,1) = tmpUt;
                
                Vt = Dt;
                Vt(:,1) = tmpVt;
                momR = reshape(W2DFT_rnh(i,j,tshift,rshift,:), [], 1);

                Dr = hankel(momR(1:N), momR(N:end).' );

                tmpUr = reshape(W2DFT_nrnh(i,j,tshift,rshift,:), [], 1);

                tmpVr = reshape(W2DFT_drnh(i,j,tshift,rshift,:), [], 1);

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

                W2DFT_con(omega_idx,eta_idx,tshift,rshift) = W2DFT_con(omega_idx,eta_idx,tshift,rshift) + W2DFT_original(i,j,tshift,rshift);
            end
        end
    end
end