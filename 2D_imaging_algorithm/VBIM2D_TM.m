function [contrast, fields_out, params_out] = VBIM2D_TM(params, fields)
%VBIM2D_TM  2-D TM variational Born iterative method: BIM over an inhomogeneous reference
%   Forward of the field updates between reference updates, as in BIM2D_TM and DBIM2D_TM:
%     'lu'       exact: dense GS, LU solve on the cells where chi ~= 0
%     'ns'       Neumann (Born-series) sweeps, GS applied by FFT
%     ['gmres']  GMRES, right-preconditioned by P, GS applied by FFT
%     [eba true] P = 1./(1 + Gii*chi); false: P = 1
%     [state_niter_max 1]  at most this many sweeps ('ns') or Krylov vectors ('gmres') per source
%                          per iteration
%     [state_tol 1e-8]     a source stops earlier once ||r|| / ||E_inc|| <= state_tol
%   With green_tol = [] they also apply to the reference updates (fields and GD_ref); with a
%   numeric green_tol the reference updates are solved to green_tol instead. 'lu' is exact and
%   uses neither.
%   gamma = gamma_rel*||A0||^2, A0 = -GD .* E_inc(:,tx).' (homogeneous background), so gamma
%   depends only on the setup, not on x_0; it is held fixed.
%   Defaults: gamma_rel = 1e-5, tol_CG = 1e-8, n_cg_max = 100.
%   contrast = [chi, chi - x_0]: column 1 is the absolute contrast, column 2 the differential
%   contrast with respect to the initial guess x_0.
%   fields_out.E_s_new = E_s(chi_ref) + A*x, the predicted (full) scattered field after the
%   last update, so that RRE(end) = sum|E_s_new - E_s| / sum|E_s|.
%   params_out.green_iters:   the iterations at which the reference was set
%   params_out.state_relres:  worst relative state residual over the columns, per iteration
%   params_out.state_mv:      mean FFT products per column, per iteration (0 for 'lu')
%   optional params.src_idx (M x 1): transmitter of each measurement, i.e. of each row of
%     params.rec_coord and value of E_s (from get_rec_coord with an active-receiver file);
%     default: transmitter i with receivers j > i, i in the outer loop (reciprocity).

c0 = 3e8;

f         = params.f;
eb        = params.eb;
rec       = params.rec_coord;
niter     = params.niter;
gamma_rel = getfielddef(params, 'gamma_rel', 1e-5);
delta_cg  = getfielddef(params, 'tol_CG', 1e-8);
n_cg_max  = getfielddef(params, 'n_cg_max', 100);
forward   = lower(getfielddef(params, 'forward', 'gmres'));
use_eba   = getfielddef(params, 'eba', true);
n_max     = getfielddef(params, 'state_niter_max', 1);
state_tol = getfielddef(params, 'state_tol', 1e-8);
n_green   = getfielddef(params, 'n_green', Inf);
green_tol = getfielddef(params, 'green_tol', []);
if ~any(strcmp(forward, {'lu','ns','gmres'}))
    error('VBIM2D_TM:forward', 'forward must be ''lu'', ''ns'' or ''gmres''.');
end
if ~(n_green >= 1), error('VBIM2D_TM:n_green', 'n_green must be >= 1 (Inf: never update).'); end
is_lu = strcmp(forward, 'lu');

x_nE = params.x_nE(:);
y_nE = params.y_nE(:);
N    = numel(x_nE);
masking = getfielddef(params, 'masking', false(N,1));
kp   = find(~masking(:));
nk   = numel(kp);

E_inc = fields.E_ref_o;
E_s   = fields.E_s(:);
scale = max(abs(E_inc(:)));
E_inc = E_inc / scale;
E_s   = E_s / scale;
n_src = size(E_inc, 2);
M     = numel(E_s);
x_0   = getfielddef(fields, 'x_0', zeros(N,1));
x_0   = x_0(:);

%% Green's operators
dx = abs(x_nE(2) - x_nE(1));
an = dx/sqrt(pi);
kb = 2*pi*f*sqrt(eb)/c0;

ix = round((x_nE - min(x_nE))/dx);
iy = round((y_nE - min(y_nE))/dx);
Nx = max(ix) + 1;
Ny = max(iy) + 1;
px = (-(Nx-1):(Nx-1)).' * dx;
py = (-(Ny-1):(Ny-1))   * dx;
if is_lu        % dense GS
    Gfull = G2D(kb, hypot(px, py), an);
    GS = Gfull(sub2ind(size(Gfull), ix - ix.' + Nx, iy - iy.' + Ny));
    clear Gfull
else            % GS by circular convolution on a padded grid (never formed)
    Lx = good_fft_size(2*Nx - 1);
    Ly = good_fft_size(2*Ny - 1);
    pad = sub2ind([Lx Ly], ix + 1, iy + 1);
    Gpad = zeros(Lx, Ly);
    Gpad(1:2*Nx-1, 1:2*Ny-1) = G2D(kb, hypot(px, py), an);
    Ghat = fft2(circshift(Gpad, [-(Nx-1), -(Ny-1)]));
    clear Gpad
    GS  = @(V) apply_G(V, Ghat, pad, Lx, Ly);
    Gii = G2D(kb, 0, an);
end

[ru, ~, ir] = unique(rec, 'rows');
GDu = G2D(kb, hypot(ru(:,1) - x_nE.', ru(:,2) - y_nE.'), an);
GD  = GDu(ir, :);

% transmitter of each measurement (row of rec_coord): params.src_idx if given (the active
% receivers of each transmitter, from get_rec_coord), else transmitter i with receivers j > i
src_idx = getfielddef(params, 'src_idx', []);
if isempty(src_idx)
    src_idx = zeros(M,1);  c = 1;
    for i = 1:n_src
        for j = i+1:n_src
            src_idx(c) = i;  c = c + 1;
        end
    end
end
src_idx = src_idx(:);
if numel(src_idx) ~= M || size(rec, 1) ~= M || any(src_idx < 1 | src_idx > n_src)
    error('VBIM2D_TM:src_idx', 'numel(E_s) = %d, size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, size(rec, 1), numel(src_idx), n_src);
end

% absolute gamma from the homogeneous-background operator (same for any x_0)
gamma = gamma_rel * norm(-GD(:,kp) .* E_inc(kp, src_idx).')^2;

%% VBIM
U_inc = [E_inc, GDu.'];          % sources: transmitters, then the receivers (reciprocity)
U     = U_inc;                   % fields and Green's functions of the reference (warm starts)
if ~is_lu && any(x_0 ~= 0)       % as DBIM2D_TM: start from the fields of x_0, to 1e-8
    U = solve_fields(U_inc, U_inc, x_0, GS, Gii, 1e-8, 'VBIM2D_TM:x0field');
end
E     = E_inc;
chi   = x_0;
x     = zeros(nk,1);
MSE = zeros(1,niter);  RRE = zeros(1,niter);
state_relres = zeros(1,niter);  state_mv = zeros(1,niter);  green_iters = [];

tic
for iter = 1:niter
    prev_chi = chi;
    if iter == 1 || (isfinite(n_green) && mod(iter-1, n_green) == 0)
        % reference update: chi_ref = chi, its fields and data Green's function
        chi_ref = chi;  x = zeros(nk,1);  green_iters(end+1) = iter;
        if ~any(chi_ref)
            U = U_inc;
        elseif is_lu
            U = state_solve(chi_ref, U_inc, GS);
        elseif isempty(green_tol)       % as DBIM2D_TM: the state update of every column
            op = @(v) v + GS(chi_ref .* v);
            if use_eba, P = 1 ./ (1 + Gii*chi_ref); else, P = []; end
            n_col = size(U, 2);
            rr = zeros(1,n_col);  mv = zeros(1,n_col);
            for s = 1:n_col
                [U(:,s), mv(s), rr(s)] = state_update(forward, op, U_inc(:,s), U(:,s), P, n_max, state_tol);
            end
            state_relres(iter) = max(rr);  state_mv(iter) = mean(mv);
        else                            % accurate reference
            [U, state_relres(iter), mvs] = solve_fields(U_inc, U, chi_ref, GS, Gii, green_tol, 'VBIM2D_TM:reference');
            state_mv(iter) = mean(mvs);
        end
        E     = U(:, 1:n_src);
        GDref = U(:, n_src+1:end).';
        GDref = GDref(ir, kp);
        Es_ref = -sum(GD .* (chi_ref .* E(:,src_idx)).', 2);
        y = E_s - Es_ref;              % what x has to explain on top of chi_ref
    else
        % forward: the total fields in chi = chi_ref + x; GD_ref stays fixed
        if is_lu
            E = state_solve(chi, E_inc, GS);
        else
            op = @(v) v + GS(chi .* v);
            if use_eba, P = 1 ./ (1 + Gii*chi); else, P = []; end
            rr = zeros(1,n_src);  mv = zeros(1,n_src);
            for s = 1:n_src
                [E(:,s), mv(s), rr(s)] = state_update(forward, op, E_inc(:,s), E(:,s), P, n_max, state_tol);
            end
            state_relres(iter) = max(rr);  state_mv(iter) = mean(mv);
        end
    end

    % inverse: BIM over the reference, warm-started from the previous x
    A = -GDref .* E(kp, src_idx).';
    x = cgls(A, y, gamma, x, delta_cg, n_cg_max);

    % passivity: Im(ep) <= 0
    ep = eb*(1 + chi_ref(kp) + x);
    ep = complex(real(ep), min(imag(ep), 0));
    x  = ep/eb - 1 - chi_ref(kp);
    chi = chi_ref;  chi(kp) = chi_ref(kp) + x;

    % after the update
    MSE(iter) = norm(chi - prev_chi) / norm(chi);
    RRE(iter) = sum(abs(A*x - y)) / sum(abs(E_s));
    fprintf('iteration %d | RRE %.5g | MSE %.5g | max|chi| %.3f\n', ...
            iter, RRE(iter), MSE(iter), max(abs(chi)));
end
fprintf('VBIM done in %.1f s\n', toc);

contrast = [chi, chi - x_0];
fields_out.E_o_new = scale * E(:, src_idx);
fields_out.E_s_new = scale * (Es_ref + A*x);      % after the last update
params_out.MSE   = MSE;
params_out.RRE   = RRE;
params_out.gamma = gamma;
params_out.n_green         = n_green;
params_out.green_tol       = green_tol;
params_out.green_iters     = green_iters;
params_out.forward         = forward;
params_out.eba             = use_eba;
params_out.state_niter_max = n_max;
params_out.state_tol       = state_tol;
params_out.state_relres    = state_relres;
params_out.state_mv        = state_mv;
end


%% ======================================================================
function E = state_solve(chi, E_inc, GS)
% (I + GS*diag(chi)) E = E_inc, solved on the cells where chi ~= 0
s = find(chi);
E = E_inc;
if isempty(s), return, end
K = GS(s,s) .* chi(s).';
K(1:numel(s)+1:end) = K(1:numel(s)+1:end) + 1;
E(s,:) = K \ E_inc(s,:);
E = E_inc - GS(:,s) * (chi(s) .* E(s,:));
end


%% ======================================================================
function [E, mv, relres] = state_update(forward, op, b, E, P, n_max, tol)
% inexact state update of one column, warm-started from E
switch forward
case 'ns'           % Neumann (Born-series) sweeps, preconditioned by P
    nb = norm(b);  mv = 0;  relres = 0;
    for k = 1:n_max
        r = b - op(E);  mv = mv + 1;
        relres = norm(r)/nb;
        if relres <= tol, break, end
        if isempty(P), E = E + r; else, E = E + P.*r; end
    end
case 'gmres'        % GMRES, right-preconditioned by P, one cycle of at most n_max vectors
    [E, mv, relres] = gmres_right(op, b, E, P, n_max, tol, 1);
end
end


function [E, worst, mvs] = solve_fields(B, E0, chi, GS, Gii, tol, wid)
% (I + GS*diag(chi)) E = B column by column, GMRES(50) to tol with the EBA preconditioner,
% warm-started from E0; worst relres and the FFT products per column
op = @(v) v + GS(chi .* v);
P  = 1 ./ (1 + Gii*chi);
E  = E0;  worst = 0;  mvs = zeros(1, size(B,2));
for s = 1:size(B,2)
    [E(:,s), mvs(s), rr] = gmres_right(op, B(:,s), E0(:,s), P, 50, tol, 40);
    worst = max(worst, rr);
end
if worst > tol, warning(wid, 'worst GMRES relres %.1e (tolerance %.0e)', worst, tol); end
end


function [x, mv, relres] = gmres_right(op, b, x, P, m, tol, n_cycles)
% restarted GMRES(m) for op(x) = b, right-preconditioned by the diagonal P (vector, or []);
% relres is the true relative residual ||b - op(x)|| / ||b|| (up to rounding)
nb = norm(b);  mv = 0;  relres = 0;
if nb == 0, x(:) = 0; return, end
n = numel(b);
for cyc = 1:n_cycles
    r = b - op(x);  mv = mv + 1;
    beta = norm(r);  relres = beta/nb;
    if relres <= tol, return, end
    V = complex(zeros(n, m+1));  H = complex(zeros(m+1, m));
    cs = zeros(m,1);  sn = complex(zeros(m,1));
    gv = complex(zeros(m+1,1));  gv(1) = beta;
    V(:,1) = r/beta;
    k = 0;
    for j = 1:m
        if isempty(P), z = V(:,j); else, z = P.*V(:,j); end
        w = op(z);  mv = mv + 1;
        for i = 1:j                                   % modified Gram-Schmidt
            H(i,j) = V(:,i)'*w;
            w = w - H(i,j)*V(:,i);
        end
        hn = norm(w);  H(j+1,j) = hn;
        if hn > 0, V(:,j+1) = w/hn; end
        for i = 1:j-1                                 % previous Givens rotations
            t        = cs(i)*H(i,j) + sn(i)*H(i+1,j);
            H(i+1,j) = -conj(sn(i))*H(i,j) + cs(i)*H(i+1,j);
            H(i,j)   = t;
        end
        a = H(j,j);  bb = H(j+1,j);  rho = sqrt(abs(a)^2 + abs(bb)^2);
        if abs(a) == 0
            cs(j) = 0;  sn(j) = 1;
        else
            cs(j) = abs(a)/rho;  sn(j) = (a/abs(a))*conj(bb)/rho;
        end
        H(j,j) = cs(j)*a + sn(j)*bb;  H(j+1,j) = 0;
        gv(j+1) = -conj(sn(j))*gv(j);  gv(j) = cs(j)*gv(j);
        k = j;
        if abs(gv(j+1))/nb <= tol || hn == 0, break, end
    end
    yk = H(1:k,1:k) \ gv(1:k);
    dxv = V(:,1:k)*yk;
    if ~isempty(P), dxv = P.*dxv; end
    x = x + dxv;
    relres = abs(gv(k+1))/nb;
    if relres <= tol, return, end
end
end


function out = apply_G(V, Ghat, pad, Lx, Ly)
% GS*V by circular convolution on the padded grid, one column per source
nc = size(V, 2);
Vp = zeros(Lx*Ly, nc);
Vp(pad, :) = V;
Sp = ifft2(Ghat .* fft2(reshape(Vp, Lx, Ly, nc)));
Sp = reshape(Sp, Lx*Ly, nc);
out = Sp(pad, :);
end


%% ======================================================================
function x = cgls(B, y, gamma_a, x0, delta_cg, n_cg_max)
% (B'B + gamma_a*I) x = B'y, gamma_a absolute
x   = x0(:);
ref = norm(B'*y);
if ref == 0
    x = zeros(size(x));
    return
end
r    = y - B*x;
s    = B'*r - gamma_a*x;
d_cg = s;
rho  = real(s'*s);
for n_cg = 1:n_cg_max
    q        = B*d_cg;
    alpha_cg = rho / (real(q'*q) + gamma_a*real(d_cg'*d_cg));
    x = x + alpha_cg*d_cg;
    r = r - alpha_cg*q;
    s = B'*r - gamma_a*x;
    if norm(s)/ref <= delta_cg
        break
    end
    rho_new = real(s'*s);
    beta_cg = rho_new / rho;
    rho     = rho_new;
    d_cg    = s + beta_cg*d_cg;
end
end


%% ======================================================================
function y = G2D(kb, rho, an)
y = zeros(size(rho));
z = (rho == 0);
y(z)  = 1j/2*(pi*kb*an*besselh(1, 2, kb*an) - 2j);
y(~z) = 1j/2*pi*kb*an*besselj(1, kb*an)*besselh(0, 2, kb*rho(~z));
end


function L = good_fft_size(n)
% smallest 5-smooth integer >= n
L = max(n, 1);
while true
    m = L;
    for p = [2 3 5]
        while mod(m, p) == 0, m = m / p; end
    end
    if m == 1, return; end
    L = L + 1;
end
end


function s = getfielddef(st, fn, d)
if isfield(st, fn) && ~isempty(st.(fn)), s = st.(fn); else, s = d; end
end