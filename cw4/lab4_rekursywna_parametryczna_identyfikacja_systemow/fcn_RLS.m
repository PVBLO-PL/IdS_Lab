function [p_hat, P_out, trace_P] = fcn_RLS(y, phi, ro)
    persistent p_prev P_prev
    
    if isempty(P_prev)
        p_prev = zeros(3, 1);
        P_prev = ro * eye(3);
    end
    
    den = 1 + phi' * P_prev * phi;
    P_curr = P_prev - (P_prev * phi * phi' * P_prev) / den;
    
    k_vec = P_curr * phi;
    eps_val = y - phi' * p_prev;
    
    p_curr = p_prev + k_vec * eps_val;
    
    p_hat   = p_curr;
    P_out   = P_curr;
    trace_P = trace(P_curr);
    
    p_prev = p_curr;
    P_prev = P_curr;
end