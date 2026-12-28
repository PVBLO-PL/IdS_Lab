Tp = 0.1;
tend = 1000;
Td = 500;
fu = 0.025; % czestotliwość sygnału prostokątnego

c1o = 0.7; % wymuszenie zaklócenia v(n) = e(n)
v = [1, 1, 1]*10^(-4);
V = diag(v);