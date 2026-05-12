function T_TMZ_Ady = build_tmz_adjuvant_vector(T_RT)
%BUILD_TMZ_ADJUVANT_VECTOR  Builds the adjuvant TMZ vector starting after RT ends.
%
%   T_TMZ_Ady = build_tmz_adjuvant_vector(T_RT)
%
%   Adjuvant TMZ starts 28 days after the last RT fraction and runs for
%   12 cycles of 28 days, with 5 consecutive treatment days per cycle.
%
%   INPUT ARGUMENTS:
%       T_RT - RT treatment vector [Mx1, days]
%
%   OUTPUT ARGUMENTS:
%       T_TMZ_Ady - Adjuvant TMZ application times [60x1, days]

    start_TMZ = T_RT(end) + 28;   % 28-day gap after last RT fraction
    aux       = repelem(0:28:1372, 5) + ...
                repmat(start_TMZ : start_TMZ+4, 1, 50);
    T_TMZ_Ady = aux(1 : 5*12)';   % 12 cycles x 5 days = 60 applications
end