function plot_patient(patient, T, Y, output_dir)
%PLOT_PATIENT  Generates and saves tumor volume time series plots.
%
%   plot_patient(patient, T, Y, output_dir)
%
%   Produces a publication-quality figure of the modeled tumor volume
%   against MRI measurements. Automatically adapts to the model type:
%
%       Two-compartment (mixed/catmit): plots P(t), D(t), and V(t)=P(t)+D(t)
%       One-compartment (earlydeath):   plots V(t)=P(t) only
%
%   A shaded patch marks the treatment window. Figures are saved in
%   PNG formats.
%
%   INPUT ARGUMENTS:
%       patient    - Scalar struct with fields:
%                      .ID               - Patient identifier string
%                      .Treatment        - 'Radiotherapy' or 'Temozolomide'
%                      .Treatment_Start  - Treatment start day [scalar]
%                      .Treatment_End    - Treatment end day [scalar]
%                      .Time_days        - MRI observation times [days]
%                      .Vol_cm3          - MRI measured volumes [cm³]
%                      .model_type       - 'mixed','catmit', or 'earlydeath'
%       T          - Time vector of ODE solution [Nx1, days]
%       Y          - State matrix [Nx2] or vector [Nx1] from ODE solver
%       output_dir - Path to folder where images will be saved (string)

%% Prepare common variables
Time_MRI = patient.Time_days / 365;    % convert to years for display
Vol_MRI  = patient.Vol_cm3;
T_years  = T / 365;
Tr1      = patient.Treatment_Start / 365;
Tr2      = patient.Treatment_End   / 365;

% Treatment label for legend and title
switch patient.Treatment
    case 'Radiotherapy'
        treat_label = 'RT';
        patch_color = 'r';
    case 'Temozolomide'
        treat_label = 'TMZ';
        patch_color = 'b';
end

%% Open maximized figure
figure('WindowState', 'maximized');

%% Two-compartment model: P(t), D(t), V(t) = P(t) + D(t)
if strcmp(patient.model_type, 'mixed') || strcmp(patient.model_type, 'catmit')

    P_sol = Y(:,1);
    D_sol = Y(:,2);

    h_data = plot(Time_MRI, Vol_MRI, '.k', 'MarkerSize', 20); hold on
    h_vol  = plot(T_years, P_sol + D_sol, 'LineWidth', 2, 'Color', '#000000');
    h_P    = plot(T_years, P_sol,         'LineWidth', 2, 'Color', '#03AB16');
    h_D    = plot(T_years, D_sol,         'LineWidth', 2, 'Color', '#FFC652');
    grid on
    
    altura = ylim;
    h_RT   = patch([Tr1 Tr2 Tr2 Tr1], [0 0 altura(2) altura(2)], ...
                   patch_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    legend([h_data, h_vol, h_P, h_D, h_RT], ...
           {'Data', '$V(t)$', '$P(t)$', '$D(t)$', treat_label}, ...
           'Interpreter', 'latex', 'FontSize', 20, 'Location', 'best');

%% One-compartment model: V(t) = P(t) only
else

    P_sol = Y(:,1);

    h_data = plot(Time_MRI, Vol_MRI, '.k', 'MarkerSize', 20); hold on
    h_vol  = plot(T_years, P_sol, 'LineWidth', 2, 'Color', '#000000');
    grid on

    altura = ylim;
    h_RT   = patch([Tr1 Tr2 Tr2 Tr1], [0 0 altura(2) altura(2)], ...
                   patch_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    legend([h_data, h_vol, h_RT], ...
           {'Data', '$V(t)=P(t)$', treat_label}, ...
           'Interpreter', 'latex', 'FontSize', 20, 'Location', 'best');
end

%% Formatting
xlim([min(Time_MRI), max(Time_MRI)]);
xlabel('Time ($year$)',    'FontSize', 20, 'Interpreter', 'latex');
ylabel('Volume ($cm^3$)', 'FontSize', 20, 'Interpreter', 'latex');
ax = gca;
ax.FontSize = 18;
title(['ID: ', patient.ID], 'FontSize', 18);

%% Save figure

base_name = fullfile(output_dir, ['Paciente_ID_', patient.ID]);
saveas(gcf, [base_name, '.png']);

close(gcf);   % free memory when processing all 68 patients in a loop
end