function [Cs, Es] = ridge4D_mult(C, fs, ks, nr, lambda, clwin_f, clwin_k)
% RIDGE4D_MULT Successive extraction and local clearing in (f,k).
% Cs{j}: [Nt,Nr,2]; Es(j): penalized log-amplitude score, not energy.
% clwin_f, clwin_k: clearing half-widths in bins. No clearing in t or r.
% When the residual is exactly zero, remaining ridges are zero/absent.


[Nf,Nk,Nt,Nr] = size(C);
Cs = repmat({zeros(Nt,Nr,2)},nr,1);
Es = -Inf(nr,1);
Txs = C;
for j = 1:nr
    [cj,ej] = ridge4D(Txs,fs,ks,lambda);
    if ~any(Txs(:))
        break; 
    end
    Cs{j} = cj;
    Es(j) = ej;
    for t = 1:Nt
        for r = 1:Nr
            fi = cj(t,r,1);
            ki = cj(t,r,2);
            fr = max(1,fi-clwin_f):min(Nf,fi+clwin_f);
            kr = max(1,ki-clwin_k):min(Nk,ki+clwin_k);
            Txs(fr,kr,t,r) = 0;
        end
    end
end
end
