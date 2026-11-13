function [c, e] = ridge4D(C, fs, ks, lambda)
% RIDGE4D Greedy ridge-surface extraction from a 4D representation.
%
% INPUTS:
%   C      - transform [Nf, Nk, Nt, Nr]: frequency, spatial frequency,
%            time, and spatial position.
%   fs     - uniformly spaced frequency axis, length Nf.
%   ks     - uniformly spaced spatial-frequency axis, length Nk.
%   lambda - nonnegative penalty weight for ridge second differences
%            along time and space; not an amplitude threshold.
%
% OUTPUTS:
%   c      - ridge indices [Nt, Nr, 2]: c(:,:,1) indexes fs,
%            c(:,:,2) indexes ks.
%   e      - penalized log-amplitude score, not signal energy.

[Nf,Nk,Nt,Nr] = size(C);

fs = double(fs(:));
ks = double(ks(:));

if Nf == 1
    df = 0;
else
    df = fs(2) - fs(1);
end

if Nk == 1
    dk = 0;
else
    dk = ks(2) - ks(1);
end

Et = log(double(abs(C)) + eps^0.25);
aux = 0.5*lambda*[df^2,dk^2];
da = 5;
ng = 5;
seeds = unique(max(1,min(Nt,floor(linspace(Nt/(ng+1), ...
    Nt-Nt/(ng+1),ng)))));
c = zeros(Nt,Nr,2);
e = -Inf;

for ts = seeds
    [seedValue,idx] = max(reshape(Et(:,:,ts,:),[],1));
    [f0,k0,r0] = ind2sub([Nf,Nk,Nr],idx);
    cc = zeros(Nt,Nr,2);
    cc(ts,r0,:) = reshape([f0,k0],1,1,2);
    score = seedValue;

    timeOrder = [ts, ts+1:Nt, ts-1:-1:1];
    spaceOrder = [r0, r0+1:Nr, r0-1:-1:1];
    for t = timeOrder
        for r = spaceOrder
            if t == ts && r == r0
                continue;
            end
            pred = zeros(0,2);
            if t ~= ts
                direction = sign(t-ts);
                t1 = t-direction;
                t2 = t-2*direction;
                p1 = reshape(cc(t1,r,:),1,2);
                p2 = p1; % constant extrapolation at a missing boundary
                if t2 >= 1 && t2 <= Nt && cc(t2,r,1) > 0
                    p2 = reshape(cc(t2,r,:),1,2);
                end
                pred(end+1,:) = 2*p1-p2;
                centre = p1;
            end
            if r ~= r0
                direction = sign(r-r0);
                r1 = r-direction;
                r2 = r-2*direction;
                p1 = reshape(cc(t,r1,:),1,2);
                p2 = p1;
                if r2 >= 1 && r2 <= Nr && cc(t,r2,1) > 0
                    p2 = reshape(cc(t,r2,:),1,2);
                end
                pred(end+1,:) = 2*p1-p2;
                if t == ts
                    centre = p1;
                end
            end

            fi = max(1,centre(1)-da):min(Nf,centre(1)+da);
            ki = max(1,centre(2)-da):min(Nk,centre(2)+da);
            [F,K] = ndgrid(fi,ki);
            value = Et(fi,ki,t,r);
            for p = 1:size(pred,1)
                value = value - aux(1)*(F-pred(p,1)).^2 ...
                              - aux(2)*(K-pred(p,2)).^2;
            end
            [best,ind] = max(value(:));
            cc(t,r,:) = reshape([F(ind),K(ind)],1,1,2);
            score = score + best;
        end
    end
    if score > e
        c = cc;
        e = score;
    end
end
end