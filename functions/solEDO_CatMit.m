function [T, Y] = solEDO_CatMit(rho, k, S_R, SR_Ins, Y0, T_RT, Time_MRI)
%SOLEDO_CATMIT  Integrates the ODE system for the mitotic catastrophe damage subtype.
%
%   [T, Y] = solEDO_CatMit(rho, k, S_R, SR_Ins, Y0, T_RT, Time_MRI)
%
%   Solves the two-compartment tumor growth and damage system for patients
%   classified under the mitotic catastrophe subtype, where non-surviving
%   irradiated cells do not die immediately but accumulate in the damage
%   compartment (D) and are cleared gradually over time.
%
%   This function is currently numerically identical to solEDO.m. It is
%   maintained as a separate entry point to explicitly distinguish the
%   mitotic catastrophe subtype from the general case at the dispatcher
%   level, allowing for independent modification if the two subtypes
%   diverge in future model iterations.
%
%   For full documentation of jump conditions, minimum volume floor,
%   inputs, outputs, and integration details, see solEDO.m.
%
%   INPUT ARGUMENTS:
%       rho      - Tumor net proliferation rate [1/day]
%       k        - Damage decay scaling parameter [cm³]
%       S_R      - Survival fraction per radiation fraction [dimensionless, 0–1]
%       SR_Ins   - Instantaneous death fraction of non-survivors [dimensionless, 0–1]
%       Y0       - Initial conditions [2x1]: [P0, D0]
%       T_RT     - Radiotherapy fraction times [days]
%       Time_MRI - MRI observation times [days]
%
%   OUTPUT ARGUMENTS:
%       T - Time vector [Nx1, days]
%       Y - State matrix [Nx2]: [P(t), D(t)]
%
%   See also: solEDO, sistema, solEDO_EarlyDeath

    % --- Pre-treatment segment ---
    [T, Y] = ode45(@(t,y) sistema(rho, k, y), ...
                   0:0.9:T_RT(1)-0.1, ...
                   [Y0(1), Y0(2)]);

    % --- Inter-fraction segments ---
    for i = 1:length(T_RT)-1

        P_new = S_R * Y(end,1);
        D_new = (1-S_R) * (1-SR_Ins) * Y(end,1) + Y(end,2);

        [T2, Y2] = ode45(@(t,y) sistema(rho, k, y), ...
                         T_RT(i):0.9:T_RT(i+1)-0.1, ...
                         [P_new, D_new]);
        T = [T; T2];
        Y = [Y; Y2];

        % Enforce minimum tumor volume floor of 0.1 cm³
        if Y(end,1) < 0.1
            AUX = Y(:,1) < 0.1;
            Y(end-sum(AUX):end, 1) = 0.1;
            Y(end-sum(AUX):end, 2) = Y(end-sum(AUX)-1, 2);
        end
    end

    % --- Post-treatment segment ---
    P_new = S_R * Y(end,1);
    D_new = (1-S_R) * (1-SR_Ins) * Y(end,1) + Y(end,2);

    [T2, Y2] = ode45(@(t,y) sistema(rho, k, y), ...
                     T_RT(end):0.9:Time_MRI(end), ...
                     [P_new, D_new]);
    T = [T; T2];
    Y = [Y; Y2];
end