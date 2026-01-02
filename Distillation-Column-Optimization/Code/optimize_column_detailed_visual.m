clear; clc; format long g; close all;


% Initial Guess [N, R, P]
x0 = [40; 1.2; 5]; 

% Optimization Settings
max_iter = 100;
tol_grad = 1e-3;  
tol_step = 1e-4;


figure('Name', 'Optimization Dashboard', 'Color', 'w', 'Position', [100, 100, 1200, 700]);

% Create subplots
ax1 = subplot(2, 3, 1); hold on; grid on; title('Total Cost (TAC)'); xlabel('Iter'); ylabel('Cost ($/yr)');
ax2 = subplot(2, 3, 2); hold on; grid on; title('Stages (N)'); xlabel('Iter'); ylabel('Count');
ax3 = subplot(2, 3, 3); hold on; grid on; title('Reflux Ratio (R)'); xlabel('Iter'); ylabel('Ratio');
ax4 = subplot(2, 3, 4); hold on; grid on; title('Pressure (P)'); xlabel('Iter'); ylabel('Bar');
ax5 = subplot(2, 3, 5); hold on; grid on; title('Temperatures'); xlabel('Iter'); ylabel('Deg C');
legend(ax5, 'Reboiler', 'Condenser');
ax6 = subplot(2, 3, 6); hold on; grid on; title('Column Diameter'); xlabel('Iter'); ylabel('Meters');

% History arrays for plotting
history.iter = []; history.cost = []; history.N = []; history.R = []; 
history.P = []; history.T_reb = []; history.T_cond = []; history.D_col = [];


fprintf('Starting Optimization...\n');
fprintf('%-4s | %-10s %-10s %-8s | %-8s %-8s %-8s | %-9s %-9s %-9s | %-10s\n', ...
    'Iter', 'Cost($)', 'Step', 'N', 'R', 'P(bar)', 'T_reb(C)', 'OPEX($)', 'CAPEX($)', 'D_col(m)', 'Flood%');
fprintf('%s\n', repmat('-', 1, 115));

x = x0;
n_vars = length(x);
H = eye(n_vars); 
grad = get_gradient(x); 

for k = 1:max_iter
    [cost, D] = objective_function(x);
    grad_norm = norm(grad);
    
    
    history.iter = [history.iter, k];
    history.cost = [history.cost, cost];
    history.N = [history.N, x(1)];
    history.R = [history.R, x(2)];
    history.P = [history.P, x(3)];
    history.T_reb = [history.T_reb, D.T_reb];
    history.T_cond = [history.T_cond, D.T_cond];
    history.D_col = [history.D_col, D.D_col];
    
    plot(ax1, history.iter, history.cost, 'b-o', 'MarkerSize', 4);
    plot(ax2, history.iter, history.N, 'r-o', 'MarkerSize', 4);
    plot(ax3, history.iter, history.R, 'g-o', 'MarkerSize', 4);
    plot(ax4, history.iter, history.P, 'k-o', 'MarkerSize', 4);
    plot(ax5, history.iter, history.T_reb, 'r-o', 'MarkerSize', 4);
    plot(ax5, history.iter, history.T_cond, 'b-o', 'MarkerSize', 4);
    plot(ax6, history.iter, history.D_col, 'm-o', 'MarkerSize', 4);
    drawnow;
    
    
    fprintf('%-4d | %-10.2e %-10.4f %-8.2f | %-8.4f %-8.2f %-8.1f | %-9.2e %-9.2e %-9.2f | %-10.1f\n', ...
            k, cost, 0, x(1), x(2), x(3), D.T_reb, D.OPEX, D.CAPEX, D.D_col, D.Flood_Pct);
    
    if grad_norm < tol_grad
        fprintf('\nConverged: Gradient flat.\n'); break;
    end
    
    % BFGS Step
    p = -H * grad;
    max_step = 2.0; 
    scale = max(abs(p)) / max_step;
    if scale > 1, p = p / scale; end
    
    alpha = line_search(x, p, grad, cost);
    
    if alpha < 1e-8
        if cond(H) > 1e5
             H = eye(n_vars); p = -grad; alpha = line_search(x, p, grad, cost);
        end
        if alpha < 1e-8, fprintf('\nConverged: Step size too small.\n'); break; end
    end
    
    x_new = x + alpha * p;
    grad_new = get_gradient(x_new);
    s = x_new - x;
    y = grad_new - grad;
    rho = 1 / (y' * s);
    
    if rho > 0
        I = eye(n_vars);
        H = (I - rho * s * y') * H * (I - rho * y * s') + rho * (s * s');
    end
    x = x_new; grad = grad_new;
end


N_final = ceil(x(1)); R_final = x(2); P_final = x(3);
[~, Details] = objective_function(x);

fprintf('\n--------------------------------------------------\n');
fprintf('FINAL OPTIMIZATION REPORT\n');
fprintf('--------------------------------------------------\n');
fprintf('Design Variables:\n');
fprintf('  Stages (N)        : %d (calc %.2f)\n', N_final, x(1));
fprintf('  Reflux Ratio (R)  : %.4f (Min R: %.4f)\n', R_final, Details.R_min);
fprintf('  Pressure (P)      : %.2f bar\n', P_final);
fprintf('Physics & Sizing:\n');
fprintf('  Column Diameter   : %.2f m\n', Details.D_col);
fprintf('  Reboiler Temp     : %.1f C\n', Details.T_reb);
fprintf('Economics:\n');
fprintf('  Total Annual Cost : $%.2f / yr\n', Details.TAC);
fprintf('--------------------------------------------------\n');


%% --- HELPER FUNCTIONS ---
function g = get_gradient(x)
    eps_step = 1e-3; n = length(x); g = zeros(n, 1);
    [f_base, ~] = objective_function(x);
    for i = 1:n
        x_temp = x; x_temp(i) = x(i) + eps_step;
        [f_step, ~] = objective_function(x_temp);
        g(i) = (f_step - f_base) / eps_step;
    end
end

function alpha = line_search(x, p, grad, f_curr)
    alpha = 1.0; c1 = 1e-4; rho = 0.5; slope = grad' * p;
    if slope >= 0, alpha = 0; return; end
    while alpha > 1e-8
        x_try = x + alpha * p;
        if x_try(1) < 2 || x_try(2) < 0.1 || x_try(3) < 0.1
            f_try = 1e15; 
        else
            [f_try, ~] = objective_function(x_try);
        end
        if f_try <= f_curr + c1 * alpha * slope, return; end
        alpha = alpha * rho;
    end
end

function [J_total, Details] = objective_function(x)
    N = x(1); R = x(2); P = x(3); 
    Details = struct('TAC', 0, 'OPEX', 0, 'CAPEX', 0, 'T_reb', 0, 'T_cond', 0, ...
                     'D_col', 0, 'H_col', 0, 'Flood_Pct', 0, 'R_min', 0);

    w_bound = 1e8; pen = 0;
    if P < 0.5, pen = pen + w_bound*(0.5-P)^2; end
    if R < 0.5, pen = pen + w_bound*(0.5-R)^2; end
    if N < 5,   pen = pen + w_bound*(5-N)^2; end
    if pen > 0, J_total = 1e12 + pen; return; end

    F = 100; zF = [0.4, 0.4, 0.2];
    xD_est = [0.99, 0.01, 0]; xB_est = [0, 0.02, 0.98];
    [T_cond, P_sat_top] = bubble_point(P, xD_est);
    [T_reb, P_sat_bot]  = bubble_point(P, xB_est);
    
    if isnan(T_cond) || isnan(T_reb), J_total = 1e12; return; end
    
    alpha_top = P_sat_top ./ P_sat_top(2); 
    alpha_bot = P_sat_bot ./ P_sat_bot(2);
    alpha_avg = sqrt(alpha_top .* alpha_bot);
    alpha_LK_HK = max(1.05, alpha_avg(1));
    
    N_min = log((0.99/0.01) * (0.98/0.02)) / log(alpha_LK_HK);
    R_min = 1 / (alpha_LK_HK - 1);
    
    if R < R_min, X_val = 0; else, X_val = (R - R_min) / (R + 1); end
    Y_calc = 0.75 * (1 - X_val^0.5668);
    if Y_calc >= 1, N_req = 1000; else, N_req = (N_min + Y_calc) / (1 - Y_calc); end

    D = F * (zF(1) - xB_est(1)) / (xD_est(1) - xB_est(1));
    V_vap = D * (R + 1);
    lambda_avg = 30000;
    Q_cond = V_vap * lambda_avg * 1000; Q_reb = Q_cond;
    
    R_gas = 0.08314; rho_L = 870; MW_avg = 85;     
    T_K = T_cond + 273.15;
    rho_V = (P * MW_avg) / (R_gas * T_K);
    u_flood = 0.09 * sqrt(abs((rho_L - rho_V)/rho_V));
    u_op = 0.80 * u_flood;
    V_m3_s = (V_vap * MW_avg / rho_V) / 3600;
    D_col = sqrt(4 * (V_m3_s / u_op / 0.85) / pi);
    H_col = 0.6 * N;

    if T_reb < 150, C_steam = 14.05e-9; else, C_steam = 16.50e-9; end
    if T_cond > 40, C_water = 0.354e-9; else, C_water = 13.00e-9; end 
    
    OPEX = 8000 * (C_steam * Q_reb + C_water * Q_cond);
    C_shell = 17640 * (D_col^1.066) * (H_col^0.802) * (((P+1)*D_col)/(2*(850-0.6*(P+1))) + 0.00315);
    C_trays = N * 290 * (D_col^1.5);
    dT_reb = max(5, 160 - T_reb); dT_cond = max(5, T_cond - 30);
    Cost_Hex = 7296 * ((Q_reb/(2.88e6*dT_reb))^0.65 + (Q_cond/(2.88e6*dT_cond))^0.65);
    
    CAPEX = (850/397) * (C_shell + C_trays + Cost_Hex);
    TAC = OPEX + (CAPEX / 3);
    
    w = 1e6;
    P_stages = w * max(0, N_req - N)^2;
    P_reflux = w * max(0, 1.1*R_min - R)^2;
    P_thermo = 0;
    if (T_cond - 30) < 10, P_thermo = P_thermo + w * (10 - (T_cond - 30))^2; end
    
    J_total = TAC + P_stages + P_reflux + P_thermo;
    Details.TAC = TAC; Details.OPEX = OPEX; Details.CAPEX = CAPEX;
    Details.T_reb = T_reb; Details.T_cond = T_cond;
    Details.D_col = D_col; Details.H_col = H_col;
    Details.Flood_Pct = 80; Details.R_min = R_min;
end

function [T_bub, P_sat] = bubble_point(P_bar, x)
    A = [6.90565, 6.95464, 6.99052]; B = [1211.033, 1344.800, 1453.430]; C = [220.790, 219.482, 215.307];
    P_target = P_bar * 750.06;
    T = 100 * P_bar^0.25; 
    T = max(20, min(300, T)); % Clamp Initial Guess
    
    for i=1:50
        P_sat = 10.^(A - (B ./ (T + C)));
        P_calc = sum(x .* P_sat);
        error = P_target - P_calc;
        if abs(error/P_target) < 1e-5, T_bub = T; return; end
        
        dP_sat_dT = P_sat .* log(10) .* (B ./ (T + C).^2);
        dP_calc_dT = sum(x .* dP_sat_dT);
        delta_T = error / dP_calc_dT;
        
        if abs(delta_T) > 20, delta_T = sign(delta_T)*20; end % Clamp Step
        T = T + delta_T;
        if T < 20, T=21; end; if T > 300, T=299; end
    end
    T_bub = NaN;
end