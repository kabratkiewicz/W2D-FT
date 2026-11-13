function [mask, Cs] = ridge_detect_mask4D(C, fs, ks, nr, lambda, clwin_f, clwin_k, Kf, Kk, threshold)
% RIDGE_DETECT_MASK4D Local rectangular bands around ridge surfaces.
% C: [Nf,Nk,Nt,Nr]; mask: logical [Nf,Nk,Nt,Nr,nr].
% Kf,Kk: mask half-widths in frequency/spatial-frequency BINS.
% Only this local rectangle is selected at an accepted (t,r).
% threshold: amplitude threshold, independent of curvature penalty lambda.
% If omitted, threshold=lambda reproduces the supplied brvmask convention.
if nargin < 10 || isempty(threshold)
    threshold = lambda;
end
[Nf,Nk,Nt,Nr] = size(C);
[Cs,~] = ridge4D_mult(C,fs,ks,nr,lambda,clwin_f,clwin_k);
mask = false(Nf,Nk,Nt,Nr,nr);
Txs = C;
for j = 1:nr
    cj = Cs{j};
    for t = 1:Nt
        for r = 1:Nr
            fi = cj(t,r,1);
            ki = cj(t,r,2);
            if fi < 1 || ki < 1
                continue; 
            end
            if abs(Txs(fi,ki,t,r)) > threshold
                fr = max(1,fi-Kf):min(Nf,fi+Kf);
                kr = max(1,ki-Kk):min(Nk,ki+Kk);
                mask(fr,kr,t,r,j) = true;
            end
            fr = max(1,fi-clwin_f):min(Nf,fi+clwin_f);
            kr = max(1,ki-clwin_k):min(Nk,ki+clwin_k);
            Txs(fr,kr,t,r) = 0;
        end
    end
end
end
