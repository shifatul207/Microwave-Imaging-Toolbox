function [contrast, fields_out, params_out] = BIM2D_TM(params, fields)
%BIM2D_TM  2-D TM Born iterative method.
%   Forward: (I + GS*diag(chi)) E = E_inc at every Born iteration, by params.forward:
%     ['lu']     exact: dense GS, LU solve on the cells where chi ~= 0
%     'ns'       Neumann (Born-series) sweeps, GS applied by FFT:
%                    E <- E + P.*r,  r = E_inc - (E + GS*(chi.*E))
%     'gmres'    GMRES, right-preconditioned by P, GS applied by FFT
%   For 'ns' and 'gmres', every source is warm-started from the previous iteration's field:
%     [eba true]             P = 1./(1 + Gii*chi), Gii the self term (diagonal) of GS;
%                            false: P = 1
%     [state_niter_max 1]   state budget: at most this many sweeps ('ns') or Krylov vectors
%                            ('gmres') per source per Born iteration (1 FFT product each,
%                            plus 1 for the residual)
%     [state_tol 1e-4]       tolderance for state equation: ||r|| / ||E_inc|| <= state_tol

%   optional fields.x_0 is the starting contrast (default=0).
%     If x_0 is nonzero, its field is first solved by GMRES to tol=1e-8

%   Inverse: CGLS on (A'A + gamma I) x = A'y, gamma = gamma_rel*||A||^2 set
%   at iteration 1 and held fixed 
%   fields.E_s is the total measured scattered field;

%   Defaults: gamma_rel = 1e-5, tol_CG = 1e-10, n_cg_max = 100.
%   Output: contrast = [x_0 + x, x]: column 1 is the absolute contrast, column 2 the
%   differential contrast with respect to the initial guess x_0.
%   params_out.state_relres: worst relative state residual over the columns, per iteration
%   params_out.state_mv:     mean FFT products per column, per iteration (both 0 for 'lu')
%   optional params.src_idx (M x 1): transmitter of each measurement, i.e. of each row of
%     params.rec_coord and value of E_s (from get_rec_coord with an active-receiver file);
%     default: transmitter i with receivers j > i, i in the outer loop (reciprocity).

c0 = 3e8;

f         = params.f;
eb        = params.eb;
rec       = params.rec_coord;
niter     = params.niter;
gamma_rel = getfielddef(params, 'gamma_rel', 1e-5);
delta_cg  = getfielddef(params, 'tol_CG', 1e-6);
n_cg_max  = getfielddef(params, 'n_cg_max', 100);
forward   = lower(getfielddef(params, 'forward', 'gmres'));
use_eba   = getfielddef(params, 'eba', true);
n_max     = getfielddef(params, 'state_niter_max', 1);
state_tol = getfielddef(params, 'state_tol', 1e-6);
if ~any(strcmp(forward, {'lu','ns','gmres'}))
    error('BIM2D_TM:forward', 'forward must be ''lu'', ''ns'' or ''gmres''.');
end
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
if is_lu        % dense GS, not applicable in 3D
    Gfull = G2D(kb, hypot(px, py), an);
    GS = Gfull(sub2ind(size(Gfull), ix - ix.' + Nx, iy - iy.' + Ny));
    clear Gfull
else            % GS by circular convolution on a padded grid 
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

GD = G2D(kb, hypot(rec(:,1) - x_nE.', rec(:,2) - y_nE.'), an);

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
    error('BIM2D_TM:src_idx', 'numel(E_s) = %d, size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, size(rec, 1), numel(src_idx), n_src);
end

%% starting field for 'ns' and 'gmres': E_inc, or the field of x_0 solved by GMRES
if ~is_lu
    E = E_inc;
    if any(x_0 ~= 0)
        E = solve_fields(E_inc, E_inc, x_0, GS, Gii, 1e-8, 'BIM2D_TM:x0field');
    end
end

%% BIM
x = zeros(N,1);
MSE = zeros(1,niter);  RRE = zeros(1,niter);
state_relres = zeros(1,niter);  state_mv = zeros(1,niter);

tic
for iter = 1:niter
    prev_x = x;
    chi = x_0 + x;

    % forward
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

    A = -GD(:,kp) .* E(kp, src_idx).';
    y = E_s + sum(GD .* (x_0 .* E(:,src_idx)).', 2);

    if iter == 1
        gamma = gamma_rel * norm(A)^2;
    end
    xk = cgls(A, y, gamma, x(kp), delta_cg, n_cg_max);     % warm start: previous x

    % passivity: Im(ep) <= 0
    ep = eb*(1 + x_0(kp) + xk);
    ep = complex(real(ep), min(imag(ep), 0));
    xk = ep/eb - 1 - x_0(kp);

    x = zeros(N,1);
    x(kp) = xk;

    % Evaluation metric: MSE for convergence, RRE for forward error
    MSE(iter) = sqrt(real((prev_x - x)'*(prev_x - x)) / real(x'*x));
    RRE(iter) = sum(abs(A*xk - y)) / sum(abs(E_s));
    fprintf('iteration %d | RRE %.5g | MSE %.5g | max|x| %.3f\n', ...
            iter, RRE(iter), MSE(iter), max(abs(x)));
end
fprintf('BIM done in %.1f s\n', toc);

contrast = [x_0 + x, x];
fields_out.E_o_new = scale * E(:, src_idx);
fields_out.E_s_new = scale * (A*xk + (E_s - y));   % = -GD*((x_0 + x).*E)
params_out.MSE   = MSE;
params_out.RRE   = RRE;
params_out.gamma = gamma;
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


function E = solve_fields(B, E0, chi, GS, Gii, tol, wid)
% (I + GS*diag(chi)) E = B column by column, GMRES(50) to tol with the EBA preconditioner
op = @(v) v + GS(chi .* v);
P  = 1 ./ (1 + Gii*chi);
E  = E0;  worst = 0;
for s = 1:size(B,2)
    [E(:,s), ~, rr] = gmres_right(op, B(:,s), E0(:,s), P, 50, tol, 40);
    worst = max(worst, rr);
end
if worst > tol, warning(wid, 'field of x_0: worst GMRES relres %.1e', worst); end
end


function [x, mv, relres] = gmres_right(op, b, x, P, m, tol, n_cycles)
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