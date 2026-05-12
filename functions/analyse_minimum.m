function analyse_minimum(patients, Simu_Time, S_Q, SQ_Ins, output_dir)
%ANALYSE_MINIMUM  Computes and plots post-treatment volume minima for patients
%                 RT10 and RT29 under two combination therapy scenarios.
%
%   analyse_minimum(patients, Simu_Time, S_Q, SQ_Ins, output_dir)
%
%   For each of the two target patients (RT10, RT29), simulates:
%       Adj     - RT followed by adjuvant TMZ          (solEDO_Adj)
%       Adj_Con - RT + concomitant TMZ + adjuvant TMZ  (solEDO_Adj_Con)
%
%   Then finds the post-treatment volume minimum for each scenario,
%   annotates the time difference (Δt), and saves the figure.
%
%   INPUT ARGUMENTS:
%       patients   - Struct array from load_data / load_parameters
%       Simu_Time  - Total simulation time [days], e.g. 365*30
%       S_Q        - TMZ survival fraction [scalar, global] = 0.98
%       SQ_Ins     - TMZ instantaneous death fraction [scalar, global] = 0.52
%       output_dir - Path to folder where figure will be saved

%% Target patients
target_ids = {'RT29', 'RT10'};
nTargets   = numel(target_ids);

%% Ensure output directory exists
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Open maximized tiled figure
figure('WindowState', 'maximized');
F = tiledlayout(1, nTargets);

for i = 1:nTargets

    %% Find patient in struct
    idx = find(strcmp({patients.ID}, target_ids{i}));
    if isempty(idx)
        warning('analyse_minimum: patient %s not found.', target_ids{i});
        continue
    end
    p = patients(idx);

    %% Extract parameters
    rho    = p.rho;
    k      = rho / p.phi;
    S_R    = p.survival_fraction;
    SR_Ins = p.early_cell_death;
    % Y0     = [p.Vol_cm3(1); 0];
    [~, idx_Y0] = min(abs(p.Time_days - p.Treatment_Start));
    Y0 = [p.Vol_cm3(idx_Y0); 0];
    %% Build treatment vectors
    T_RT      = build_treatment_vector(p);
    T_TMZ_Ady = build_tmz_adjuvant_vector(T_RT);
% 
% T_RT      = T_RT      - p.Treatment_Start;
% T_TMZ_Ady = T_TMZ_Ady - p.Treatment_Start;
    %% Run both scenarios
    [T1, Y1] = solEDO_Adj(rho, k, S_R, SR_Ins, S_Q, SQ_Ins, ...
                           Y0, T_RT, T_TMZ_Ady, Simu_Time);
    [T3, Y3] = solEDO_Adj_Con(rho, k, S_R, SR_Ins, S_Q, SQ_Ins, ...
                               Y0, T_RT, T_TMZ_Ady, Simu_Time);

    %% Find post-treatment minimum (after end of adjuvant TMZ)
    t_end_treat = T_TMZ_Ady(end);

    [~, idx1]    = min(abs(T1 - t_end_treat));
    V1_post      = Y1(idx1:end,1) + Y1(idx1:end,2);
    [V_a, aux1]  = min(V1_post);
    t_a          = T1(aux1 + idx1 - 1);

    [~, idx3]    = min(abs(T3 - t_end_treat));
    V3_post      = Y3(idx3:end,1) + Y3(idx3:end,2);
    [V_c, aux3]  = min(V3_post);
    t_c          = T3(aux3 + idx3 - 1);

    Dife_B = abs(t_c - t_a);

    fprintf('Patient %-6s | t_min Adj: %7.1f d | t_min Con: %7.1f d | Dt: %.1f d\n', ...
            p.ID, t_a, t_c, Dife_B);

    %% Treatment patch boundaries
    Tr1 = T_RT(1)      / 365;
    Tr2 = T_TMZ_Ady(end) / 365;

    %% Plot
    ax = nexttile;
    hold on; grid on;

    % --- Time series ---
    h_Adj_P = plot(T1/365, Y1(:,1),          'LineWidth', 1.5, 'Color', '#0055FF');
    h_Adj_D = plot(T1/365, Y1(:,2),          'LineWidth', 1.5, 'Color', '#000000');
    h_Adj_V = plot(T1/365, Y1(:,1)+Y1(:,2),  'LineWidth', 3,   'Color', '#A3BD94');
    h_Con_P = plot(T3/365, Y3(:,1),          'LineWidth', 1.5, 'Color', '#E31A1C');
    h_Con_D = plot(T3/365, Y3(:,2),          'LineWidth', 1.5, 'Color', '#B2BABB');
    h_Con_V = plot(T3/365, Y3(:,1)+Y3(:,2),  'LineWidth', 3,   'Color', '#EEE8AA');

    % --- Axis limits ---
    xlim([T1(1)/365, max(t_a, t_c)/365 + 2]);
    drawnow;
    yl = ylim(ax);
    ylim(ax, yl);
    set(ax, 'YLimMode', 'manual');

    % --- Treatment patch ---
    h_therapy = patch([Tr1 Tr2 Tr2 Tr1], [0 0 yl(2) yl(2)], ...
                      'g', 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    % --- Minimum markers ---
    plot([t_a, t_c]/365, [V_a, V_c], '*g', 'MarkerSize', 12, 'LineWidth', 2);

    % --- Delta t annotation ---
    plot([t_a, t_c]/365, [V_a, V_a], '--k', 'LineWidth', 1);
    y_range = yl(2) - yl(1);
    bar_len = y_range * 0.02;
    plot([t_a, t_a]/365, [V_a-bar_len, V_a+bar_len], 'k', 'LineWidth', 1.5);
    plot([t_c, t_c]/365, [V_a-bar_len, V_a+bar_len], 'k', 'LineWidth', 1.5);
    y_offset = 0.2 * abs(V_c);
    text(((t_a+t_c)/2)/365, V_a - y_offset, ...
         ['$\Delta t = $', num2str(round(Dife_B/365, 2))], ...
         'FontSize', 20, 'Color', 'k', ...
         'HorizontalAlignment', 'center', 'Interpreter', 'latex');

    % --- Labels and formatting ---
    xlabel('Time ($year$)',    'FontSize', 20, 'Interpreter', 'latex');
    ylabel('Volume ($cm^3$)', 'FontSize', 20, 'Interpreter', 'latex');
    ax.FontSize = 18;
    title(['ID: ', p.ID], 'FontSize', 18);

    % --- Panel letter (a, b) ---
    text(0.01, 0.95, char(96+i), ...
         'Units', 'normalized', ...
         'FontSize', 14, 'FontWeight', 'bold');

    % --- Dummy handle for legend gap ---
    h_dummy = plot(NaN, NaN, 'Color', 'none');
end

%% Shared legend at bottom
lgd = legend([h_therapy, h_Adj_V, h_Adj_P, h_Adj_D, h_dummy, ...
              h_Con_V,   h_Con_P,  h_Con_D], ...
             'Treatments', ...
             '$V(t)$ RT+TMZ$_A$',          ...
             '$V_P(t)$ RT+TMZ$_A$',        ...
             '$V_D(t)$ RT+TMZ$_A$',        ...
             '',                            ...
             '$V(t)$ RT+TMZ$_C$+TMZ$_A$',  ...
             '$V_P(t)$ RT+TMZ$_C$+TMZ$_A$',...
             '$V_D(t)$ RT+TMZ$_C$+TMZ$_A$',...
             'FontSize', 16,                ...
             'Interpreter', 'latex',        ...
             'Orientation', 'horizontal',   ...
             'NumColumns', 4);
lgd.Layout.Tile = 'south';

%% Save figure
filename = fullfile(output_dir, 'MinimumAnalysis_RT10_RT29.png');
exportgraphics(gcf, filename, 'Resolution', 600);
close(gcf);
end