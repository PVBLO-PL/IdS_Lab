Tp = 0.1;
tend = 1500;
Td = 500;
fu = 0.025; % czestotliwość sygnału prostokątnego

c1o = 0; % wymuszenie zaklócenia v(n) = e(n)
% parametry pod resetowanie macierzy P
eps_max = 3;
P_min = 0.1;
H = [1 0 0; 0 1 0; 0 0 1];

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

% zmienne potrzebne do symulowania modelu w trakcie działania programu
y_m = zeros(N_est, 1);
eps_OE = zeros(N_est,1);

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

    if i == 2
        phi_m = [-y_m(1), 0, u_sim(i)];
    else
        phi_m = [-y_m(i-1) -y_m(i-2) u_sim(i)];
    end
    y_m(i) = phi_m * p_prev;
    eps_OE(i) = y_est(i) - y_m(i);
    
    if (abs(eps_OE(i))>eps_max) && (trace(P_curr) < P_min)
        P_LS_cell{i} = P_curr + H;
    end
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

figure;
plot(t_est, abs(eps_OE), 'LineWidth', 1.5);
grid on;
xlabel('Czas [s]');
ylabel('|eps\_OE|');
title('Zmiana wartości bezwzględnej błędu OE w czasie');

