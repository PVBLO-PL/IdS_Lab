Tp = 0.1;
tend = 1000;
Td = 1500;
fu = 0.025; % czestotliwość sygnału prostokątnego

c1o = 0.7; % wymuszenie zaklócenia v(n) = e(n)

sim("SystemARMAX.mdl");

t = (0:Tp:tend)';
t_est = t(3:end);

ro = [10, 1, 0.1];

N = length(t);

y_est = y_sim(3:end);
u_est = u_sim(3:end);
N_est = length(y_est);

%% metoda RLS
Phi = [-y_sim(2:end-1) -y_sim(1:end-2) u_sim(1:end-2)]; % to juz jest transponowane, wektor phi czyli wiersze Phi

p_hat_LS = zeros(3,1);
P_LS = ro(1)*eye(length(p_hat_LS));

p_hat_LS_cell = cell(N_est, 1);
p_hat_LS_cell{1} = p_hat_LS;
P_LS_cell = cell(N_est, 1);
P_LS_cell{1} = P_LS;

k_LS_cell = cell(N_est, 1);
eps_LS_cell = cell(N_est, 1);

for i = 2:N_est
    phi = Phi(i, :)';
    P_prev = P_LS_cell{i-1};
    p_prev = p_hat_LS_cell{i-1};

    den = 1 + phi' * P_prev * phi;
    P_curr = P_prev - (P_prev * phi * phi' * P_prev) / den;
    P_LS_cell{i} = P_curr;

    k_vec = P_curr * phi;
    k_LS_cell{i} = k_vec;

    eps_val = y_est(i) - phi' * p_prev;
    eps_LS_cell{i} = eps_val;

    p_curr = p_prev + k_vec * eps_val;
    p_hat_LS_cell{i} = p_curr;
end

p_hat_LS_mat = cell2mat(p_hat_LS_cell');           % rozmiar 3 x N_est
p_hat_LS_timeseries = timeseries(p_hat_LS_mat', t_est);

%% plotowanie zmian parametrow p_hat_LS i trace(P_LS) w czasie(z matlab copilot)
% Convert cell array of parameter estimates to a numeric matrix
p_hat_LS_mat = cell2mat(p_hat_LS_cell.');   % 3 x N_est

% Time axis aligned with y_est / u_est
t_est = t(3:end);

figure;
plot(t_est, p_hat_LS_mat.', 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('p\_hat\_LS');
legend('a1', 'a2', 'b2', 'Location', 'best');
title('Zmiana estymowanego wektora p\_hat\_LS w czasie');
% Trace of P_LS over time
P_LS_trace = cellfun(@trace, P_LS_cell);

figure;
plot(t_est, P_LS_trace, 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('trace(P\_LS)');
title('Zmiana śladu macierzy P\_LS w czasie');

%% metoda RIV
p_hat_IV = zeros(3, 1);
P_IV = ro(1) * eye(3);

p_hat_IV_cell = cell(N_est, 1);
p_hat_IV_cell{1} = p_hat_IV;
P_IV_cell = cell(N_est, 1);
P_IV_cell{1} = P_IV;

Z = zeros(N_est, 3);
x_IV = zeros(N_est, 1);

Z(1, :) = [0, 0, u_sim(1)];
x_IV(1) = Z(1, :) * p_hat_IV_cell{1};

for i = 2:N_est
    if i == 2
        Z(i, :) = [-x_IV(1), 0, u_sim(i)];
    else
        Z(i, :) = [-x_IV(i-1), -x_IV(i-2), u_sim(i)];
    end

    phi = Phi(i, :)';
    z   = Z(i, :)';
    P_prev = P_IV_cell{i-1};
    p_prev = p_hat_IV_cell{i-1};

    den = 1 + phi' * P_prev * z;
    P_curr = P_prev - (P_prev * z * phi' * P_prev) / den;
    P_IV_cell{i} = P_curr;

    k_vec = P_curr * z;

    eps_val = y_est(i) - phi' * p_prev;

    p_curr = p_prev + k_vec * eps_val;
    p_hat_IV_cell{i} = p_curr;

    x_IV(i) = Z(i, :) * p_curr;
end

p_hat_IV_mat = cell2mat(p_hat_IV_cell');           % rozmiar 3 x N_est
p_hat_IV_timeseries = timeseries(p_hat_IV_mat', t_est);

%% plotowanie zmian parametrow p_hat_IV i trace(P_IV) w czasie(z matlab copilot)
% Convert cell array of parameter estimates to a numeric matrix
p_hat_IV_mat = cell2mat(p_hat_IV_cell.');   % 3 x N_est

% Time axis aligned with y_est / u_est
t_est = t(3:end);

figure;
plot(t_est, p_hat_IV_mat.', 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('p\_hat\_LS');
legend('a1', 'a2', 'b2', 'Location', 'best');
title('Zmiana estymowanego wektora p\_hat\_IV w czasie');
% Trace of P_LS over time
P_IV_trace = cellfun(@trace, P_IV_cell);

figure;
plot(t_est, P_IV_trace, 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('trace(P\_LS)');
title('Zmiana śladu macierzy P\_IV w czasie');

%% comparison of LS and IV parameter estimates

p_hat_LS_mat = cell2mat(p_hat_LS_cell.');
p_hat_IV_mat = cell2mat(p_hat_IV_cell.');

figure;
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(t_est, p_hat_LS_mat(1, :), 'b', 'LineWidth', 1.5); hold on;
plot(t_est, p_hat_IV_mat(1, :), 'r--', 'LineWidth', 1.5);
grid on;
ylabel('a_1');
legend('LS', 'IV', 'Location', 'best');
title('Zmiana estymowanych parametrów w czasie');

nexttile;
plot(t_est, p_hat_LS_mat(2, :), 'b', 'LineWidth', 1.5); hold on;
plot(t_est, p_hat_IV_mat(2, :), 'r--', 'LineWidth', 1.5);
grid on;
ylabel('a_2');
legend('LS', 'IV', 'Location', 'best');

nexttile;
plot(t_est, p_hat_LS_mat(3, :), 'b', 'LineWidth', 1.5); hold on;
plot(t_est, p_hat_IV_mat(3, :), 'r--', 'LineWidth', 1.5);
grid on;
ylabel('b_2');
xlabel('Czas [s]');
legend('LS', 'IV', 'Location', 'best');

%% comparison of trace(P) for LS and IV

P_LS_trace = cellfun(@trace, P_LS_cell);
P_IV_trace = cellfun(@trace, P_IV_cell);

figure;
plot(t_est, P_LS_trace, 'b', 'LineWidth', 1.5); hold on;
plot(t_est, P_IV_trace, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('trace(P)');
legend('LS', 'IV', 'Location', 'best');
title('Porównanie zmian trace(P) w czasie');

