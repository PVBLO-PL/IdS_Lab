function [p_hat, P_out, trace_P, x_IV] = fcn_RIV(y, phi, z, ro)
    persistent p_prev P_prev
    
    if isempty(P_prev)
        p_prev = zeros(3, 1);
        P_prev = ro * eye(3);
    end
    
    den = 1 + phi' * P_prev * z;
    P_curr = P_prev - (P_prev * z * phi' * P_prev) / den;
    
    k_vec = P_curr * z;
    eps_val = y - phi' * p_prev;
    
    p_curr = p_prev + k_vec * eps_val;
    
    x_curr = z' * p_curr;
    
    p_hat   = p_curr;
    P_out   = P_curr;
    trace_P = trace(P_curr);
    x_IV    = x_curr;
    
    p_prev = p_curr;
    P_prev = P_curr;
end