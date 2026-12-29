function Phi = calc_Phi(u, y, Tp, M, Omega, gamma)
    tau = (-gamma:gamma)';
    r = zeros(length(tau), 1);
    for t = 1:length(tau)
        r(t) = Covar([y, u], tau(t));
    end
    
    w = 0.5 * (1 + cos(tau * pi / M)) .* (abs(tau) < M);
    Phi = zeros(length(Omega), 1);
    for i = 1:length(Omega)
        Phi(i) = Tp * sum(r .* w .* exp(-1j*Omega(i)*tau));
    end
end

% w = 0.5 * (1 + cos(tau * pi / M)) .* (abs(tau) < M); Hanning
% w = 1 .* (abs(tau) < M); rectangle