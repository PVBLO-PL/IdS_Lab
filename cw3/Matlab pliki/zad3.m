% Identyfikacja dynamiczna bezposrednia LS

clc; clear; close all;

load("IdentWsadowaDyn.mat");

% prepare data
Tp = 0.01;
N = size(DaneDynW, 1);
NSplit = floor(N/2);
t = 0:Tp:Tp*(N-1);
tE = t(1:NSplit);
tW = t(NSplit+1:end);
xE = DaneDynW(1:NSplit, 1);
yE = DaneDynW(1:NSplit, 2);

% prepare filters
TF = 50*Tp; % TF mozna dobrać porownujac yF i yE i zobaczyc czy nie jest
% za mocno przefiltrowane (za duza, badz za mala bezwladnosc, ospalosc)
nF = 1;
s = tf('s');
F0 = 1/(1+s*TF)^nF;
F1 = s/(1+s*TF)^nF;

% filter data
yF = lsim(F0, yE, tE, 'foh');
Y = lsim(F1, yE, tE, 'foh'); % ypF
xF = lsim(F0, xE, tE, 'foh');

nStart = 0; % discarding first n samples
Phi = [-yF(nStart+1:end), xF(nStart+1:end)];
p_N_LS = pinv(Phi)*Y(nStart+1:end);
T = 1/p_N_LS(1);
k = p_N_LS(2)*T;

Gm = k/(1+s*T);
ym = lsim(Gm, DaneDynW(:, 1), t);
ymW = ym(NSplit+1:end);

fprintf('k = %.4f\n', k);
fprintf('T = %.4f\n', T);

figure('Name', 'myPlot')
plot(tW, DaneDynW(NSplit+1:end, 2));
hold on;
grid on;
plot(tW, ymW);

figure('Name', 'yE vs yF')
plot(tE, yE);
hold on;
grid on;
plot(tE, yF);