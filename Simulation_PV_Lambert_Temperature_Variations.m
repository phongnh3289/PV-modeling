function Simulation_PV_Shading_Temperature_Fixed()
    % SIMULATION OF PV STRING CHARACTERISTICS UNDER PARTIAL SHADING AND TEMPERATURE VARIATIONS
    % CORRECTION: Expanded current scanning range to eliminate missing data below 20V
    % PV Module Type: A10Green Technology A10J-S72-175 (175W)
    
    clear; clc; close all;
    
    %% 1. Nominal Technical Specifications from Datasheet at STC (1000 W/m2, 25 degC)
    I_sc_ref  = 5.17;       % Short-circuit current (A)
    V_oc_ref  = 43.99;      % Open-circuit voltage of a single module (V)
    I_mp_ref  = 4.78;       % Current at MPP (A)
    V_mp_ref  = 36.63;      % Voltage at MPP of a single module (V)
    R_s_ref   = 0.3167;     % Series resistance at STC (Ohm)
    V_bypass  = 0.7;        % Forward voltage drop of bypass diode (V)
    
    T_ref = 25 + 273.15;    % Reference temperature in Kelvin (298.15 K)
    alpha_Isc = 0.0004;     % Temperature coefficient of short-circuit current (A/K)
    beta_Voc  = -0.155;     % Temperature coefficient of open-circuit voltage (V/K)
    
    %% 2. Partial Shading Profile and Temperature Configuration
    G = [1000, 600, 300];   % Irradiance profile for each module in series (W/m2)
    G_ref = 1000;           % Reference irradiance (W/m2)
    T_celsius_vector = [25 35 45 55 65]; % Evaluated temperature vector (degC)
    
    figure('Color', [1 1 1], 'Position', [100, 100, 850, 700]);
    colors = [
        0.0000 0.4470 0.7410;  % 25 degC (Blue)
        0.4660 0.6740 0.1880;  % 35 degC (Green)
        0.9290 0.6940 0.1250;  % 45 degC (Yellow)
        0.8500 0.3250 0.0980;  % 55 degC (Orange)
        0.6350 0.0780 0.1840   % 65 degC (Deep Red)
    ];
    legend_labels = cell(1, length(T_celsius_vector));
    
    %% 3. Iterative Temperature Loop
    for t_idx = 1:length(T_celsius_vector)
        T_c = T_celsius_vector(t_idx);
        T_k = T_c + 273.15; % Convert to Kelvin
        
        I_ph = zeros(1, 3);
        I_o  = zeros(1, 3);
        a    = zeros(1, 3);
        R_s  = R_s_ref * (T_k / T_ref); % Update Rs with temperature dependence
        
        for k = 1:3
            % Temperature calibration for each module parameters
            I_sc_T = I_sc_ref * (1 + alpha_Isc * (T_k - T_ref)) * (G(k) / G_ref);
            V_oc_T = V_oc_ref + beta_Voc * (T_k - T_ref);
            V_mp_T = V_mp_ref + beta_Voc * (T_k - T_ref);
            I_mp_T = I_mp_ref * (1 + alpha_Isc * (T_k - T_ref)) * (G(k) / G_ref);
            
            % Analytical parameter extraction framework
            if I_mp_T > 0 && I_sc_T > I_mp_T
                num = V_mp_T + I_mp_T * R_s - V_oc_T;
                den = log(1 - I_mp_T / I_sc_T);
                a(k) = num / den;
            else
                % Fallback formulation for low irradiance conditions
                num = V_mp_ref + I_mp_ref * R_s - V_oc_ref;
                den = log(1 - I_mp_ref / I_sc_ref);
                a(k) = (num / den) * (T_k / T_ref);
            end
            
            I_ph(k) = I_sc_T;
            I_o(k)  = I_ph(k) / (exp(V_oc_T / a(k)) - 1);
        end
        
        %% 4. MODIFICATION: Expanded Current Scan Range (max(I_ph) * 1.05)
        % Factoring 1.05 covers the actual short-circuit points at elevated temperatures
        I_string = linspace(0, max(I_ph) * 1.05, 4000);
        V_string = zeros(size(I_string));
        
        for i = 1:length(I_string)
            I_str = I_string(i);
            V_total = 0;
            
            for k = 1:3
                % Shading logic evaluation
                if I_str >= I_ph(k)
                    V_mod = -V_bypass; % Bypass diode becomes forward-biased
                else
                    % Explicit logarithmic formulation solver
                    V_mod = a(k) * log((I_ph(k) - I_str) / I_o(k) + 1) - R_s * I_str;
                    
                    % Bypass diode boundary protection
                    if V_mod < -V_bypass
                        V_mod = -V_bypass;
                    end
                end
                V_total = V_total + V_mod;
            end
            
            % CORRECTION FOR NEGATIVE VOLTAGES NEAR SHORT-CIRCUIT POINT:
            % Forces negative calculated voltage to 0V to clip the curve at the Y-axis
            if V_total < 0
                V_string(i) = 0;
            else
                V_string(i) = V_total;
            end
        end
        
        % Filter data to retain points only within the first quadrant
        valid_idx = (V_string >= 0) & (I_string <= max(I_ph) + 0.1);
        V_plot = V_string(valid_idx);
        I_plot = I_string(valid_idx);
        
        % Ensure exact intersection at boundary coordinate axes
        if ~isempty(I_plot)
            [~, zero_v_idx] = max(I_plot); 
            V_plot(zero_v_idx) = 0; % Force absolute short-circuit voltage V = 0
            %I_plot(end) = 0;        % Force absolute open-circuit current I = 0
        end
        P_plot = V_plot .* I_plot;
        
        %% 5. Plotting Characteristics for Each Temperature Level
        % Subplot 1: I-V Characteristics
        subplot(2,1,1);
        plot(V_plot, I_plot, 'LineWidth', 2.2, 'Color', colors(t_idx, :));
        hold on;
        
        [max_P, mpp_idx] = max(P_plot);
        if ~isempty(mpp_idx)
            plot(V_plot(mpp_idx), I_plot(mpp_idx), 'kx', 'MarkerSize', 7, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
        
        % Subplot 2: P-V Characteristics
        subplot(2,1,2);
        plot(V_plot, P_plot, 'LineWidth', 2.2, 'Color', colors(t_idx, :));
        hold on;
        
        if ~isempty(mpp_idx)
            plot(V_plot(mpp_idx), P_plot(mpp_idx), 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r', 'HandleVisibility', 'off');
        end
        
        legend_labels{t_idx} = sprintf('T = %2d ^{\\circ}C (GMPP = %.1f W)', T_c, max_P);
    end
    
    %% 6. Graph Formatting (Academic Standard)
    subplot(2,1,1); grid on;
    xlabel('String Voltage (V)', 'FontWeight', 'bold');
    ylabel('String Current (A)', 'FontWeight', 'bold');
    title('I-V Characteristics of Shaded PV String [1000, 600, 300] W/m^2 under Temperature Variations', 'FontSize', 11);
    legend(legend_labels, 'Location', 'southwest');
    axis([0 V_oc_ref*3+5 0 I_sc_ref+0.5]);
    
    subplot(2,1,2); grid on;
    xlabel('String Voltage (V)', 'FontWeight', 'bold');
    ylabel('String Power (W)', 'FontWeight', 'bold');
    title('P-V Characteristics under Partial Shading and Temperature Variations', 'FontSize', 11);
    legend(legend_labels, 'Location', 'northwest');
    axis([0 V_oc_ref*3+5 0 450]);
end