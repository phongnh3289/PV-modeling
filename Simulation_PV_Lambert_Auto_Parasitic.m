function Simulation_PV_Lambert_With_All_R2()
    % PHOTOVOLTAIC MODULE SIMULATION WITH COMPREHENSIVE R2 VALIDATION (I, V, P)
    % PV Module: A10Green Technology A10J-S72-175 (175W)
    clear; clc; close all;
    
    %% 1. Nominal Technical Specifications from Datasheet at STC
    I_sc_ref  = 5.17;       % Short-circuit current (A)
    V_oc_ref  = 43.99;      % Open-circuit voltage (V)
    I_mp_ref  = 4.78;       % Current at maximum power point (A)
    V_mp_ref  = 36.63;      % Voltage at maximum power point (V)
    P_max_stc = 175.0;      % Nominal Maximum Power (W)
    
    %% 2. Parameter Extraction & Calibration (Exact Match Framework)
    R_s = 0.2399; 
    R_sh = (V_mp_ref * (V_mp_ref + I_mp_ref * R_s)) / (V_mp_ref * I_sc_ref - P_max_stc);
    
    num = V_mp_ref + I_mp_ref * R_s - V_oc_ref;
    den = log((I_sc_ref - I_mp_ref - V_mp_ref / R_sh) / (I_sc_ref - V_oc_ref / R_sh));
    a_ref = num / den;      
    I_o_ref = (I_sc_ref - V_oc_ref / R_sh) * exp(-V_oc_ref / a_ref);

    %% 3. TÍNH TOÁN CHÍNH XÁC CÁC HỆ SỐ R2 (I, V, P) TẠI ĐIỀU KIỆN STC
    % Dữ liệu chuẩn từ nhà sản xuất
    V_datasheet = [0, V_mp_ref, V_oc_ref];
    I_datasheet = [I_sc_ref, I_mp_ref, 0];
    P_datasheet = V_datasheet .* I_datasheet; 
    
    % --- KIỂM TRA ĐỘ KHỚP DÒNG ĐIỆN VÀ CÔNG SUẤT ---
    I_model = zeros(1, 3);
    I_ph = I_sc_ref; 
    for k = 1:3
        V_target = V_datasheet(k);
        I_guess = linspace(0, I_sc_ref + 0.1, 10000);
        term1_vec = (I_ph + I_o_ref - I_guess)*R_sh - I_guess*R_s;
        ln_theta_vec = log(R_sh*I_o_ref/a_ref) + (term1_vec ./ a_ref);
        w_vec = my_lambertw_ln_vectorized(ln_theta_vec);
        V_calc = term1_vec - a_ref .* w_vec;
        [~, min_idx] = min(abs(V_calc - V_target));
        I_model(k) = I_guess(min_idx);
    end
    P_model = V_datasheet .* I_model;
    
    % --- BỔ SUNG: KIỂM TRA ĐỘ KHỚP ĐIỆN ÁP (V) ---
    V_model = zeros(1, 3);
    for k = 1:3
        I_target = I_datasheet(k); % Lấy các điểm dòng điện mút [Isc, Imp, 0]
        if I_target >= (I_ph + I_o_ref)
            V_model(k) = 0;
        else
            term1_v = (I_ph + I_o_ref - I_target) * R_sh - R_s * I_target;
            ln_theta_v = log(R_sh * I_o_ref / a_ref) + (term1_v / a_ref);
            V_model(k) = term1_v - a_ref * my_lambertw_ln_vectorized(ln_theta_v);
        end
    end
    
    % Thống kê sai số và tính toán R2 cho Dòng điện (I)
    SS_res_I = sum((I_datasheet - I_model).^2);
    SS_tot_I = sum((I_datasheet - mean(I_datasheet)).^2);
    R2_Current = 1 - (SS_res_I / SS_tot_I);
    
    % Thống kê sai số và tính toán R2 cho Điện áp (V)
    SS_res_V = sum((V_datasheet - V_model).^2);
    SS_tot_V = sum((V_datasheet - mean(V_datasheet)).^2);
    R2_Voltage = 1 - (SS_res_V / SS_tot_V);
    
    % Thống kê sai số và tính toán R2 cho Công suất (P)
    SS_res_P = sum((P_datasheet - P_model).^2);
    SS_tot_P = sum((P_datasheet - mean(P_datasheet)).^2);
    R2_Power = 1 - (SS_res_P / SS_tot_P);

    %% 4. Quét đồ thị hiển thị đa bức xạ (5 mức)
    G_vector = [1000 800 600 400 200]; G_ref = 1000;
    I_string_vector = linspace(0, I_sc_ref, 2000);
    figure('Color', [1 1 1], 'Position', [100, 100, 850, 650]);
    colors = [0.8500 0.3250 0.0980; 0.9290 0.6940 0.1250; 0.4660 0.6740 0.1880; 0.3010 0.7450 0.9330; 0.4940 0.1840 0.5560];
    legend_labels = cell(1, length(G_vector));
    
    for g_idx = 1:length(G_vector)
        G = G_vector(g_idx); I_ph_g = I_sc_ref * (G / G_ref);
        V_curve = zeros(size(I_string_vector));
        for i = 1:length(I_string_vector)
            I_str = I_string_vector(i);
            if I_str >= (I_ph_g + I_o_ref)
                V_mod = 0;
            else
                term1 = (I_ph_g + I_o_ref - I_str) * R_sh - R_s * I_str;
                ln_theta = log(R_sh * I_o_ref / a_ref) + (term1 / a_ref);
                V_mod = term1 - a_ref * my_lambertw_ln_vectorized(ln_theta);
            end
            V_curve(i) = V_mod;
        end
        valid_idx = (V_curve >= 0); V_plot = V_curve(valid_idx); I_plot = I_string_vector(valid_idx);
        if ~isempty(I_plot), I_plot(end) = 0; end
        P_plot = V_plot .* I_plot;
        
        subplot(2,1,1); plot(V_plot, I_plot, 'LineWidth', 2.2, 'Color', colors(g_idx, :)); hold on;
        [~, mpp_idx] = max(P_plot);
        if ~isempty(mpp_idx), plot(V_plot(mpp_idx), I_plot(mpp_idx), 'kx', 'MarkerSize', 7, 'LineWidth', 1.5, 'HandleVisibility', 'off'); end
        
        subplot(2,1,2); plot(V_plot, P_plot, 'LineWidth', 2.2, 'Color', colors(g_idx, :)); hold on;
        if ~isempty(mpp_idx), plot(V_plot(mpp_idx), P_plot(mpp_idx), 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r', 'HandleVisibility', 'off'); end
        legend_labels{g_idx} = sprintf('%4d W/m^2', G);
    end
    
    %% 5. Format Plots & Display R2 Texts (Academic Style)
    subplot(2,1,1); grid on;
    xlabel('Module Voltage V_{module} (V)', 'FontWeight', 'bold'); ylabel('Module Current I_{module} (A)', 'FontWeight', 'bold');
    title('Current-Voltage I(V) Characteristics of A10J-S72-175 Module', 'FontSize', 11);
    legend(legend_labels, 'Location', 'southwest'); axis([0 V_oc_ref+2 0 I_sc_ref+0.5]);
    
    % Hiển thị đồng thời R2_Current và R2_Voltage trên đồ thị I(V)
    text(2, 4.6, sprintf('R^2_{Current} = %.6f', R2_Current), 'FontSize', 10, 'Color', 'b', 'FontWeight', 'bold');
    text(2, 4.1, sprintf('R^2_{Voltage} = %.6f', R2_Voltage), 'FontSize', 10, 'Color', [0 0.5 0], 'FontWeight', 'bold');
    
    subplot(2,1,2); grid on;
    xlabel('Module Voltage V_{module} (V)', 'FontWeight', 'bold'); ylabel('Module Power P_{module} (W)', 'FontWeight', 'bold');
    title('Power-Voltage P(V) Characteristics of A10J-S72-175 Module', 'FontSize', 11);
    legend(legend_labels, 'Location', 'northwest'); axis([0 V_oc_ref+2 0 190]);
    
    % Hiển thị R2_Power trên đồ thị P(V)
    text(2, 150, sprintf('R^2_{Power} = %.6f', R2_Power), 'FontSize', 10, 'Color', 'm', 'FontWeight', 'bold');
    
    %% 6. Print Comprehensive Report to Command Window
    fprintf('====== MATHEMATICAL VALIDATION METRICS ======\n');
    fprintf('Hệ số xác định R2 (Dòng điện I) = %.6f\n', R2_Current);
    fprintf('Hệ số xác định R2 (Điện áp V)   = %.6f\n', R2_Voltage);
    fprintf('Hệ số xác định R2 (Công suất P) = %.6f\n', R2_Power);
    fprintf('=============================================\n');
end

%% =========================================================================
%% Hàm Lambert W miền logarit hỗ trợ tính toán mảng song song
function w = my_lambertw_ln_vectorized(ln_x)
    w = zeros(size(ln_x));
    high_idx = ln_x > 2;
    w(high_idx) = ln_x(high_idx) - log(ln_x(high_idx));
    w(~high_idx) = exp(ln_x(~high_idx));
    
    for iter = 1:5
        ln_w = log(w);
        f = w + ln_w - ln_x;
        inv_w = 1 ./ w;
        inv_w2 = -1 ./ (w.^2);
        denom = 1 + inv_w - (f .* inv_w2) ./ (2 * (1 + inv_w));
        delta = f ./ denom;
        w = w - delta;
        if max(abs(delta)) < 1e-12, break; end
    end
end