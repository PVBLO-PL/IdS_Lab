function [gm, hm] = calc_gm_hm(u, y, Tp, M)
    r_yu = zeros(M, 1);
    R_uu = zeros(M);

    for i = 0:M-1
        r_yu(i+1, 1) = Covar([y, u], i);
        for j = 0:M-1
            R_uu(i+1, j+1) = Covar([u, u], j-i);
        end
    end

    gm = pinv(R_uu)*r_yu/Tp;
    hm = zeros(size(gm));
    for i=0:M-1
        hm(i+1) = Tp*sum(gm(1:i+1));
    end
end