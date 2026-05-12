function [T, Y] = solEDO_Adj_Con(rho, k, S_R, SR_Ins, S_Q, SQ_Ins, Y0, T_RT, T_TMZ_Ady, Simu_Time)
%% Función solve.m
%Esta función trabaja en conjunto con NEMESIS_RT.m 
%Su función es generar las series temporales para el tratamiento de RT utilizando ode45.
%   
% --- Pre-treatment: t = 0 to just before first fraction ---
% Only integrate if there is a pre-treatment period
if T_RT(1) > 0.9
    [T, Y] = ode45(@(t,y) sistema(rho, k, y), ...
                   0:0.9:T_RT(1)-0.1, ...
                   [Y0(1), Y0(2)]);
else
    % Treatment starts at t=0, no pre-treatment segment
    T = 0;
    Y = [Y0(1), Y0(2)];
end
    SRQ = S_R - (1-S_Q)/2;
    % [T, Y] = ode45(@(t,y) sistema(rho, k, y), 0:0.1:T_RT(1)-.1, [Y0(1) Y0(2)]);
    for i = 1:length(T_RT)-1
        [T2, Y2] = ode45(@(t,y) sistema(rho, k, y), T_RT(i):0.1:(T_RT(i+1)-.1), ...
            [(SRQ*Y(end,1)) ((1-S_R)*(1-SR_Ins)*Y(end,1)+(1-S_Q)/2*(1-SQ_Ins)*Y(end,1)+Y(end,2))]);
        %[(S_R*(0.5)*(1+S_Q)*Y(end,1)) ((1-(0.5)*S_Q)*(1-SQ_Ins)*(1-S_R)*(1-SR_Ins)*Y(end,1)+Y(end,2))]);
        T = [T; T2]; 
        Y = [Y; Y2];
        if Y(end, 1) < 0.1 
            % SRQ = 1;
            % SQ_Ins = 1;
            % SR_Ins = 1;
            AUX = Y(:, 1) < 0.1; 
            Y(AUX, 1) = 0.1;
            Y(end-sum(AUX):end, 2) = Y(end-sum(AUX)-1, 2); 
        end
    end
    [T2, Y2] = ode45(@(t,y) sistema(rho, k, y ), T_RT(end):0.1:T_TMZ_Ady(1)-0.1, ...
        [Y(end,1) (Y(end,2))]);
    T = [T; T2]; 
    Y = [Y; Y2];
    for i = 1:length(T_TMZ_Ady)-1
        [T2, Y2] = ode45(@(t,y) sistema(rho, k, y), T_TMZ_Ady(i):0.1:(T_TMZ_Ady(i+1)-.1), ...
            [(S_Q*Y(end,1)) ((1-S_Q)*(1-SQ_Ins)*Y(end,1)+Y(end,2))]);
        T = [T; T2]; 
        Y = [Y; Y2];
        if Y(end, 1) < 0.1 
            % S_Q = 1;
            % SQ_Ins = 1;
            AUX = Y(:, 1) < 0.1; 
            Y(end-sum(AUX):end, 1) = 0.1;     
            Y(end-sum(AUX):end, 2) = Y(end-sum(AUX)-1, 2);       
        end
    end
    [T2, Y2] = ode45(@(t,y) sistema(rho, k, y ), T_TMZ_Ady(end):0.1:Simu_Time, ...
            [Y(end,1) Y(end,2)]);
    T = [T; T2]; 
    Y = [Y; Y2];
end