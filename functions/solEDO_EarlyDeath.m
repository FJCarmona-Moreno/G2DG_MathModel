function [T, Y] = solEDO_EarlyDeath(rho, S_R, Y0, T_treat, Time_MRI)
%SOLEDO_EARLYDEATH  Integrates the reduced ODE for the early cell death subtype.
%
%   [T, Y] = solEDO_EarlyDeath(rho, S_R, Y0, T_treat, Time_MRI)
%   [T, Y] = solEDO_EarlyDeath(rho, S_Q, Y0, T_treat, Time_MRI)
%
%   Solves the single-equation tumor growth system (sistema_sinD.m) across
%   a treatment course. Used when SR_Ins > 0.95, meaning all non-surviving
%   cells die instantaneously and no damage compartment is needed.
%   Compatible with both RT and TMZ protocols via T_treat.
%
%   Jump condition at each application time T_treat(i):
%       P_new = S_R * P
%
%   INPUT ARGUMENTS:
%       rho      - Tumor net proliferation rate [1/day]
%       S_R      - Survival fraction per treatment application [0–1]
%       Y0       - Initial conditions [1x1 or 2x1]: Y0(1) = P0 [cm³]
%       T_treat  - Treatment application times [Mx1, days]
%       Time_MRI - MRI observation times [Nx1, days]
%
%   OUTPUT ARGUMENTS:
%       T - Time vector [Nx1, days]
%       Y - State vector [Nx1]: Y(:,1) = P(t) [cm³]
%
%   See also: solEDO, solEDO_CatMit, sistema_sinD, build_treatment_vector

    % --- Pre-treatment segment ---
    [T, Y] = ode45(@(t,y) sistema_sinD(rho, y), ...
                   0:0.9:T_treat(1)-0.1, ...
                   Y0(1));

    % --- Inter-application segments ---
    for i = 1:length(T_treat)-1
        [T2, Y2] = ode45(@(t,y) sistema_sinD(rho, y), ...
                         T_treat(i):0.9:T_treat(i+1)-0.1, ...
                         S_R * Y(end));
        T = [T; T2];
        Y = [Y; Y2];
    end

    % --- Post-last-application segment ---
    [T2, Y2] = ode45(@(t,y) sistema_sinD(rho, y), ...
                     T_treat(end):0.9:Time_MRI(end), ...
                     S_R * Y(end));
    T = [T; T2];
    Y = [Y; Y2];
end