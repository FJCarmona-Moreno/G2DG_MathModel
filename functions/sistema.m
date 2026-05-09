function dYdT = sistema(rho, k, Y)
%SISTEMA  Two-compartment ODE system for tumor growth with damage accumulation.
%
%   dYdT = sistema(rho, k, Y)
%
%   Defines the coupled ODE system describing the dynamics of a proliferating
%   tumor cell population (P) and a treatment-induced damage compartment (D).
%   Damage represents cells that survived irradiation but are committed to
%   delayed death (mitotic catastrophe), and decays over time.
%
%   Equations:
%       dP/dt =  rho * P
%       dD/dt = -phi * D
%
%   INPUT ARGUMENTS:
%       rho - Tumor net proliferation rate [1/day]
%       phi   - Damage decay rate [1/day]
%       Y   - State vector [2x1]:
%               Y(1) = P, proliferating tumor volume [cm³]
%               Y(2) = D, accumulated damage volume [cm³]
%
%   OUTPUT ARGUMENTS:
%       dYdT - Time derivatives [2x1]:
%               dYdT(1) = dP/dt
%               dYdT(2) = dD/dt
%
%   See also: sistema_sinD, solEDO, solEDO_CatMit

    dYdT = zeros(2,1);
    dYdT(1) =  rho * Y(1);       % dP/dt — exponential tumor growth
    dYdT(2) = -(rho/k) * Y(2);  % dD/dt — exponential damage decay
end