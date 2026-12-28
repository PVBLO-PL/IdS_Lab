Tp = 0.05;
tend = 20000*Tp;
Td = 500;
fu = 0.04; % czestotliwość sygnału prostokątnego

c1o = 0.7; % wymuszenie zaklócenia v(n) = e(n)
v = [1, 1, 1]*10^(-4);
V = diag(v);

sigma2e = 0.1;
T_f = 8*Tp;
