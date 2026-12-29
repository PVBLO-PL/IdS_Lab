clc; clear; close all;

load('dane.mat');

Tp = 0.1;
N = 400;
t = (0:Tp:(400-1)*Tp)';
figure('Name', 'in');
plot(t, in, 'r');
hold on;
grid on;

figure('Name', 'out');
plot(t, out, 'b');
hold on;
grid on;

M_d = 30;
[gm, hm] = calc_gm_hm(in, out, Tp, M_d);
figure('Name', 'gm');
plot(0:Tp:(M_d-1)*Tp, gm, 'c');
hold on;
grid on;

y_Delta = zeros(N-1, 1);
u_d = zeros(N-1, 1);
for i = 1:N-1
    y_Delta(i, 1) = (out(i+1) - out(i))/Tp;
    u_d(i) = in(i);
end
figure('Name', 'y_Delta');
plot(t(1:end-1), y_Delta, 'b');
hold on;
grid on;

[gm_d, hm_d] = calc_gm_hm(u_d, y_Delta, Tp, M_d);
figure('Name', 'gm_d');
plot(0:Tp:(M_d-1)*Tp, gm_d, 'c');
hold on;
grid on;

figure('Name', 'hm_d');
plot(0:Tp:(M_d-1)*Tp, hm_d, 'r');
hold on;
grid on;

Mw = 40;
gamma = 398; %gamma in {M; N-1}
Gamma = 2*gamma+1;
Omega = (2*pi/Gamma)*(0:Gamma-1)';
omega = Omega/Tp;
idx = 2:(gamma+1);

Phi_uu = calc_Phi(u_d, u_d, Tp, Mw, Omega, gamma);
Phi_yu = calc_Phi(u_d, y_Delta, Tp, Mw, Omega, gamma);
G_d = Phi_yu./Phi_uu;
Lm = 20*log10(abs(G_d));
Arg = angle(G_d)*(180/pi);
figure('Name', 'Lm(G_d)');
semilogx(omega(idx), Lm(idx), 'r');
hold on;
grid on;
figure('Name', 'Arg(G_d)');
semilogx(omega(idx), Arg(idx), 'b');
hold on;
grid on;