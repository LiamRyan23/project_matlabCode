function eps_r = invertPermittivityFromS21(freq, S21, L, opts)
%INVERTPERMITTIVITYFROMS21  Extract complex epsilon_r(f) from S21(f)
% using the transmission-only (iterative one-parameter) algorithm:
%   exp(-gamma0*L) * S21 = T*(1-Gamma^2) / (1 - Gamma^2*T^2)
% with Gamma = (gamma0 - gamma1)/(gamma0 + gamma1), T = exp(-gamma1*L),
% gamma0 = j*k0, gamma1 = j*k0*sqrt(eps_r), k0 = 2*pi*f/c, mu_r = 1.
%
% INPUTS
%   freq : Nx1 frequency in Hz
%   S21  : Nx1 complex transmission coefficient (calibrated)
%          (tip: normalize by air: S21_sample ./ S21_air)
%   L    : scalar sample thickness in meters
%   opts : (optional) struct with fields:
%          .eps_init   : initial guess (default 4 - 0.1j)
%          .usePrevAsInit : true/false (default true) – warm start each freq
%          .maxIter    : max Nelder–Mead iterations per point (default 400)
%          .display    : 'off' | 'iter' (default 'off')
%
% OUTPUT
%   eps_r : Nx1 complex relative permittivity vs frequency
%
% NOTES
% • Loss tangent sign: output uses eps_r = eps' - j*eps'' (eps'' >= 0).
% • No toolboxes required (uses fminsearch).
% • Ensure S21 phase is unwrapped in the complex form you pass in.

if nargin < 4, opts = struct; end
if ~isfield(opts,'eps_init'),        opts.eps_init = 4 - 0.1j; end
if ~isfield(opts,'usePrevAsInit'),   opts.usePrevAsInit = true; end
if ~isfield(opts,'maxIter'),         opts.maxIter = 400; end
if ~isfield(opts,'display'),         opts.display = 'off'; end

c0   = 299792458;                 % m/s
freq = freq(:); S21 = S21(:);
N = numel(freq);
eps_r = NaN(N,1);

% optimizer options
opt = optimset('fminsearch');
opt.MaxFunEvals = max(1000, 5*opts.maxIter);
opt.MaxIter     = opts.maxIter;
opt.Display     = opts.display;

% start guess
x0 = [real(opts.eps_init), max(0, -imag(opts.eps_init))]; % [eps', eps''] (eps'' >= 0)

for i = 1:N
    f   = freq(i);
    k0  = 2*pi*f/c0;
    g0  = 1j*k0;                 % gamma0
    S   = S21(i);                % measured (calibrated) S21 at f

    % objective in terms of x = [eps', eps''], enforce eps'' >= 0
    obj = @(x) costFun(x, g0, k0, L, S);

    % use previous solution to warm start
    if opts.usePrevAsInit && i > 1 && isfinite(eps_r(i-1))
        x0 = [real(eps_r(i-1)), max(0, -imag(eps_r(i-1)))];
    end

    % minimize |residual|^2
    x = fminsearch(obj, x0, opt);

    % pack result (eps_r = eps' - j*eps'')
    eps_r(i) = x(1) - 1j*abs(x(2));
end

end % function

% ---------- helpers ----------
function J = costFun(x, g0, k0, L, Smeas)
    % x = [eps', eps''] with eps'' >= 0
    epsr = x(1) - 1j*abs(x(2));

    g1   = 1j*k0*sqrt(epsr);               % gamma1
    T    = exp(-g1*L);
    Gam  = (g0 - g1) ./ (g0 + g1);         % interface reflection
    Scalc= exp(g0*L) .* T .* (1 - Gam.^2) ./ (1 - (Gam.^2).*(T.^2));

    r = Smeas - Scalc;
    % weighted complex residual (magnitude + phase)
    J = abs(r).^2;
end
