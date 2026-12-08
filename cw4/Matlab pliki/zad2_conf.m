clc; clear;

Tp = 0.1;
tend = 1500;
Td = 500;

c1o = 0;
rho = 10;

lambda = 0.99;
Rho = [10, 10, 10];
P0 = diag(Rho);
e_MAX = 3;
P_min = 0.1;