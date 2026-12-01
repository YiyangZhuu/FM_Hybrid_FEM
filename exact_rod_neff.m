% EXACT_ROD_NEFF
% Exact effective index of a step-index rod (core of radius a, infinite
% cladding) from the characteristic equation, solved with Bessel functions.
%
%   neff = exact_rod_neff(k0, epsCore, epsOuter, radius, family, nu, order)
%
%   family  'TE' or 'TM' (nu is ignored, use 0) or 'HE' (hybrid, nu >= 1)
%   order   which root to return, counted from the largest n_eff downwards.
%           'TE'/'TM': order m gives TE0m / TM0m.
%           'HE' with order = 1 gives the fundamental HE_{nu,1} mode. Higher
%           orders of the hybrid equation mix HE and EH modes, so only use
%           order = 1 for hybrids.
%   neff    NaN if that mode is not guided at this k0 (below cutoff).
%
% With u = k0*a*sqrt(epsCore - n^2) and w = k0*a*sqrt(n^2 - epsOuter):
%   TE : J1(u)/(u J0(u)) + K1(w)/(w K0(w)) = 0
%   TM : epsCore*J1(u)/(u J0(u)) + epsOuter*K1(w)/(w K0(w)) = 0
%   HE : (a_J + b_K)(epsCore*a_J + epsOuter*b_K)
%            = (nu*n)^2 * (1/u^2 + 1/w^2)^2,
%        a_J = J'_nu(u)/(u J_nu(u)),  b_K = K'_nu(w)/(w K_nu(w)).
% The equations are multiplied through by the Bessel-function denominators
% so that there are no poles and roots are plain sign changes.

function neff = exact_rod_neff(k0, epsCore, epsOuter, radius, family, nu, order)
    if nargin < 6 || isempty(nu)
        nu = 0;
    end
    if nargin < 7 || isempty(order)
        order = 1;
    end
    family = upper(char(family));
    if ~any(strcmp(family, {'TE', 'TM', 'HE'}))
        error('exact_rod_neff:UnknownFamily', ...
            'family must be ''TE'', ''TM'' or ''HE''.');
    end
    if strcmp(family, 'HE') && nu < 1
        error('exact_rod_neff:InvalidOrder', ...
            'Hybrid modes need an azimuthal order nu >= 1.');
    end

    nCore = sqrt(epsCore);
    nOuter = sqrt(epsOuter);
    grid = linspace(nOuter + 1e-9, nCore - 1e-9, 8001).';
    values = characteristic(grid, k0, epsCore, epsOuter, radius, family, nu);
    signChange = find(values(1:end - 1) .* values(2:end) < 0);

    roots = zeros(0, 1);
    for index = 1:numel(signChange)
        bracket = [grid(signChange(index)), grid(signChange(index) + 1)];
        f = @(n) characteristic(n, k0, epsCore, epsOuter, radius, family, nu);
        roots(end + 1, 1) = fzero(f, bracket); %#ok<AGROW>
    end
    roots = sort(roots, 'descend');

    if order <= numel(roots)
        neff = roots(order);
    else
        neff = NaN;
    end
end

function f = characteristic(n, k0, epsCore, epsOuter, radius, family, nu)
    u = k0 * radius * sqrt(max(epsCore - n.^2, 0));
    w = k0 * radius * sqrt(max(n.^2 - epsOuter, 0));
    switch family
        case 'TE'
            f = w .* besselk(0, w) .* besselj(1, u) + ...
                u .* besselj(0, u) .* besselk(1, w);
        case 'TM'
            f = epsCore * w .* besselk(0, w) .* besselj(1, u) + ...
                epsOuter * u .* besselj(0, u) .* besselk(1, w);
        otherwise
            dJ = (besselj(nu - 1, u) - besselj(nu + 1, u)) / 2;
            dK = -(besselk(nu - 1, w) + besselk(nu + 1, w)) / 2;
            P = dJ .* w .* besselk(nu, w);
            Q = dK .* u .* besselj(nu, u);
            denominator = u .* besselj(nu, u) .* w .* besselk(nu, w);
            f = (P + Q) .* (epsCore * P + epsOuter * Q) - ...
                nu^2 * n.^2 .* (1 ./ u.^2 + 1 ./ w.^2).^2 .* denominator.^2;
    end
end
