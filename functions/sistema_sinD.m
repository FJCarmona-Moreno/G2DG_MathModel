function dYdT = sistema_sinD(rho, Y)
%SISTEMA_SIND  Reduced single-equation ODE for tumor growth without damage compartment.
%
%   dYdT = sistema_sinD(rho, Y)
%
%   Defines a scalar ODE describing exponential tumor growth. Used for
%   patients in the early cell death subtype, where all non-surviving
%   irradiated cells die instantaneously at each fraction and no damage
%   compartment is required.
%
%   Equation:
%       dP/dt = rho * P
%
%   INPUT ARGUMENTS:
%       rho - Tumor net proliferation rate [1/day]
%       Y   - State scalar [1x1]:
%               Y(1) = P, proliferating tumor volume [cm³]
%
%   OUTPUT ARGUMENTS:
%       dYdT - Time derivative [1x1]:
%               dYdT(1) = dP/dt
%
%   See also: sistema, solEDO_EarlyDeath

    dYdT(1) = rho * Y(1);   % dP/dt — exponential tumor growth (no damage term)
end