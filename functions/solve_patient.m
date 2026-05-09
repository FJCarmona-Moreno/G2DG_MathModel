function [T, Y, model_type] = solve_patient(patient)
%SOLVE_PATIENT  Selects and runs the appropriate ODE solver for a given patient.
% ... (mismo header de antes)

%% Extract parameters
rho    = patient.rho;
S_R    = patient.survival_fraction;
SR_Ins = patient.early_cell_death;
Y0     = [patient.Vol_cm3(1); 0];

if patient.phi > 0
    k = rho / patient.phi;
else
    k = Inf;
end

%% Build treatment vector  <-- aquí se llama
T_treat  = build_treatment_vector(patient);
Time_MRI = patient.Time_days;

%% Dispatch to appropriate solver
if SR_Ins > 0.95
    model_type = 'earlydeath';
    [T, Y] = solEDO_EarlyDeath(rho, S_R, Y0, T_treat, Time_MRI);

elseif SR_Ins < 0.05
    model_type = 'catmit';
    [T, Y] = solEDO_CatMit(rho, k, S_R, SR_Ins, Y0, T_treat, Time_MRI);

else
    model_type = 'mixed';
    [T, Y] = solEDO(rho, k, S_R, SR_Ins, Y0, T_treat, Time_MRI);
end

fprintf('Patient %-6s -> model: %-12s (Q_E/R_E = %.3f)\n', ...
        patient.ID, model_type, SR_Ins);
end