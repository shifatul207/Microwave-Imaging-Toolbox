function [contrast, fields_out, params_out] = VBIM2D_TM_grouped(params, fields)
%VBIM2D_TM_GROUPED  2-D TM variational Born iterative method 
%   params.f          1 x K frequencies [Hz]
%   params.eb         1 x K complex background permittivity, one per frequency
%   params.rec_coord  M x 2 receiver coordinate of each measurement (same for every frequency);
%                     measurement c = transmitter i, receiver j > i, i in the outer loop
%   params.x_nE, y_nE, masking, niter, gamma_rel, tol_CG, n_cg_max   as in VBIM2D_TM
%                     defaults: gamma_rel = 1e-5, tol_CG = 1e-8, n_cg_max = 100
%   fields.E_ref_o    1 x K cell: E_ref_o{k} = incident field on the grid (N x n_src) at f(k)
%   fields.E_s        1 x K cell: E_s{k}     = measured scattered field (M values) at f(k)
%   fields.x_0        optional starting contrast (N x 1), e.g. the result of the previous group
%   For a single frequency, E_ref_o and E_s may be passed without cells (= VBIM2D_TM).
%   params.src_idx    optional M x 1 transmitter of each row of rec_coord (from get_rec_coord
%                     with an active-receiver file); default: i with receivers j > i, as above
%
%   [n_green Inf]     iterations between reference (Green's function) updates:
%                      =1 in DBIM, inf is BIM

c0 = 3e8;

f  = params.f(:).';
eb = params.eb(:).';
K  = numel(f);
assert(numel(eb) == K, 'params.eb needs one value per frequency in params.f');

E_inc_all = fields.E_ref_o;
E_s_all   = fields.E_s;
if ~iscell(E_inc_all), E_inc_all = {E_inc_all}; end
if ~iscell(E_s_all),   E_s_all   = {E_s_all};   end
assert(numel(E_inc_all) == K && numel(E_s_all) == K, ...
    'fields.E_ref_o and fields.E_s need one cell per frequency in params.f');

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
    error('VBIM2D_TM_grouped:forward', 'forward must be ''lu'', ''ns'' or ''gmres''.');
end
if ~(n_green >= 1), error('VBIM2D_TM_grouped:n_green', 'n_green must be >= 1 (Inf: never update).'); end
is_lu = strcmp(forward, 'lu');

x_nE = params.x_nE(:);
y_nE = params.y_nE(:);
N    = numel(x_nE);
masking = getfielddef(params, 'masking', false(N,1));
masking = logical(masking(:));
kp   = find(~masking);
nk   = numel(kp);

x_0 = getfielddef(fields, 'x_0', zeros(N,1));
x_0 = x_0(:);
if any(x_0(masking) ~= 0)
    warning('VBIM2D_TM_grouped:x0mask', 'x_0 is nonzero on masked cells; those cells are set to zero.');
    x_0(masking) = 0;
end

%% measurement pairs: params.src_idx, or by default (reciprocity) transmitter i, receiver j > i, as in BIM2D_TM
n_src = size(E_inc_all{1}, 2);
M     = size(rec, 1);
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
if numel(src_idx) ~= M || any(src_idx < 1 | src_idx > n_src)
    error('VBIM2D_TM_grouped:src_idx', 'size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, numel(src_idx), n_src);
end
[rec_u, ~, rec_idx] = unique(rec, 'rows');                    % distinct receiver positions
rec_idx = rec_idx(:);
meas = sub2ind([size(rec_u,1), n_src], rec_idx, src_idx);   % (receiver, transmitter) of each measurement

%% data, one block per frequency
E_inc = cell(1,K);  y = cell(1,K);  w = zeros(1,K);  ys = zeros(1,K);
for k = 1:K
    assert(isequal(size(E_inc_all{k}), [N n_src]), 'E_ref_o{%d} must be N x n_src', k);
    assert(numel(E_s_all{k}) == M, 'E_s{%d} must have %d values', k, M);
    E_inc{k} = E_inc_all{k}(kp,:);
    y{k}     = E_s_all{k}(:);
    w(k)     = 1/norm(y{k});
    ys(k)    = sum(abs(y{k}));
end

%% Green's operators, one set per frequency (unmasked cells only)
dx = abs(x_nE(2) - x_nE(1));
an = dx/sqrt(pi);
ix_all = round((x_nE - min(x_nE))/dx);
iy_all = round((y_nE - min(y_nE))/dx);
Nx = max(ix_all) + 1;
Ny = max(iy_all) + 1;
ix = ix_all(kp);  iy = iy_all(kp);
px = (-(Nx-1):(Nx-1)).' * dx;
py = (-(Ny-1):(Ny-1))   * dx;
GS = cell(1,K);  GD = cell(1,K);  Gii = zeros(1,K);
if is_lu        % dense GS_k
    IDX = sub2ind([2*Nx-1, 2*Ny-1], ix - ix.' + Nx, iy - iy.' + Ny);
else            % GS_k by circular convolution on a padded grid (never formed)
    Lx = good_fft_size(2*Nx - 1);
    Ly = good_fft_size(2*Ny - 1);
    pad_k = sub2ind([Lx Ly], ix + 1, iy + 1);                  % unmasked pixel -> padded grid
end
for k = 1:K
    kb = 2*pi*f(k)*sqrt(eb(k))/c0;
    Gfull = G2D(kb, hypot(px, py), an);
    if is_lu
        GS{k} = Gfull(IDX);                                                    % nk x nk
    else
        Gpad = zeros(Lx, Ly);
        Gpad(1:2*Nx-1, 1:2*Ny-1) = Gfull;
        Ghat  = fft2(circshift(Gpad, [-(Nx-1), -(Ny-1)]));
        GS{k} = @(V) apply_G(V, Ghat, pad_k, Lx, Ly);
        Gii(k) = G2D(kb, 0, an);                                               % diagonal of GS_k
    end
    GD{k} = G2D(kb, hypot(rec_u(:,1) - x_nE(kp).', rec_u(:,2) - y_nE(kp).'), an);  % receivers x nk
end
clear IDX Gfull Gpad Ghat

%% starting values, per frequency: U_inc = [E_inc, GD.'] (sources: transmitters, then the
%% receivers by reciprocity), or those of x_0 by GMRES to 1e-8
U_inc = cell(1,K);  U = cell(1,K);  E = cell(1,K);  GDref = cell(1,K);
for k = 1:K
    U_inc{k} = [E_inc{k}, GD{k}.'];
    U{k} = U_inc{k};
    if ~is_lu && any(x_0 ~= 0)
        U{k} = solve_fields(U_inc{k}, U_inc{k}, x_0(kp), GS{k}, Gii(k), 1e-8, 'VBIM2D_TM_grouped:x0field');
    end
    E{k} = U{k}(:, 1:n_src);
end

%% VBIM
chi = x_0;
x   = zeros(nk,1);
MSE = zeros(1,niter);  RRE = zeros(1,niter);  RRE_f = zeros(K,niter);
state_relres = zeros(K,niter);  state_mv = zeros(K,niter);  green_iters = [];
J = zeros(K*M, nk);  r = zeros(K*M, 1);

% absolute gamma from the homogeneous-background Jacobian (same for any x_0)
for k = 1:K
    rows = (k-1)*M + (1:M);
    J(rows,:) = -w(k) * GD{k}(rec_idx,:) .* E_inc{k}(:,src_idx).';
end
gamma = gamma_rel * norm(J)^2;

tic
for iter = 1:niter
    prev_chi = chi;
    if iter == 1 || (isfinite(n_green) && mod(iter-1, n_green) == 0)
        % reference update: chi_ref = chi; per frequency its fields, data Green's function
        % and scattered field, and what x has to explain on top of chi_ref
        chi_ref = chi;  x = zeros(nk,1);  green_iters(end+1) = iter;
        cr = chi_ref(kp);
        for k = 1:K
            if ~any(cr)
                U{k} = U_inc{k};
            elseif is_lu
                U{k} = state_solve(cr, U_inc{k}, GS{k});
            elseif isempty(green_tol)       % the state update of every column, as DBIM
                op = @(v) v + GS{k}(cr .* v);
                if use_eba, P = 1 ./ (1 + Gii(k)*cr); else, P = []; end
                n_col = size(U{k}, 2);
                rr = zeros(1,n_col);  mv = zeros(1,n_col);
                for s = 1:n_col
                    [U{k}(:,s), mv(s), rr(s)] = state_update(forward, op, U_inc{k}(:,s), U{k}(:,s), P, n_max, state_tol);
                end
                state_relres(k,iter) = max(rr);  state_mv(k,iter) = mean(mv);
            else                            % accurate reference
                [U{k}, state_relres(k,iter), mvs] = solve_fields(U_inc{k}, U{k}, cr, GS{k}, Gii(k), green_tol, 'VBIM2D_TM_grouped:reference');
                state_mv(k,iter) = mean(mvs);
            end
            E{k}     = U{k}(:, 1:n_src);
            GDref{k} = U{k}(:, n_src+1:end).';      % receivers x nk
            Pm   = -GD{k} * (cr .* E{k});           % E_s(chi_ref): receivers x transmitters
            rows = (k-1)*M + (1:M);
            r(rows) = w(k) * (y{k} - Pm(meas));
        end
    else
        % forward: the total fields in chi = chi_ref + x at every frequency; GD_ref fixed
        chik = chi(kp);
        for k = 1:K
            if is_lu
                E{k} = state_solve(chik, E_inc{k}, GS{k});
            else
                op = @(v) v + GS{k}(chik .* v);
                if use_eba, P = 1 ./ (1 + Gii(k)*chik); else, P = []; end
                rr = zeros(1,n_src);  mv = zeros(1,n_src);
                for s = 1:n_src
                    [E{k}(:,s), mv(s), rr(s)] = state_update(forward, op, E_inc{k}(:,s), E{k}(:,s), P, n_max, state_tol);
                end
                state_relres(k,iter) = max(rr);  state_mv(k,iter) = mean(mv);
            end
        end
    end
    for k = 1:K
        rows = (k-1)*M + (1:M);
        J(rows,:) = -w(k) * GDref{k}(rec_idx,:) .* E{k}(:,src_idx).';
    end

    % inverse: BIM over the reference, warm-started from the previous x
    x = cgls(J, r, gamma, x, delta_cg, n_cg_max);

    % passivity at every frequency
    chi = chi_ref;
    chi(kp) = passive(chi_ref(kp) + x, eb);
    x = chi(kp) - chi_ref(kp);              % x actually applied

    % after the update
    res = J*x - r;
    for k = 1:K
        rows = (k-1)*M + (1:M);
        RRE_f(k,iter) = sum(abs(res(rows))) / (w(k)*ys(k));
    end
    MSE(iter) = norm(chi - prev_chi) / norm(chi);
    RRE(iter) = sum(abs(res)) / sum(w .* ys);
    fprintf('iteration %d | RRE %.5g | MSE %.5g | max|chi| %.3f\n', ...
            iter, RRE(iter), MSE(iter), max(abs(chi)));
end

%% returned contrast and its fields
contrast = [chi, chi - x_0];
fields_out.E_o_new = cell(1,K);  fields_out.E_s_new = cell(1,K);
chik = chi(kp);
for k = 1:K
    if is_lu
        Ek = state_solve(chik, E_inc{k}, GS{k});
    else
        Ek = solve_fields(E_inc{k}, E{k}, chik, GS{k}, Gii(k), 1e-6, 'VBIM2D_TM_grouped:field');
    end
    Pm = -GD{k} * (chik .* Ek);
    E_full = nan(N, n_src);  E_full(kp,:) = Ek;     % total field; not computed on masked cells
    fields_out.E_o_new{k} = E_full;
    fields_out.E_s_new{k} = reshape(Pm(meas), size(E_s_all{k}));
end
fprintf('VBIM done in %.1f s\n', toc);

params_out.f     = f;
params_out.MSE   = MSE;
params_out.RRE   = RRE;           % 1 x niter, all frequencies together
params_out.RRE_f = RRE_f;         % K x niter, per frequency
params_out.gamma = gamma;
params_out.n_green         = n_green;
params_out.green_tol       = green_tol;
params_out.green_iters     = green_iters;
params_out.forward         = forward;
params_out.eba             = use_eba;
params_out.state_niter_max = n_max;
params_out.state_tol       = state_tol;
params_out.state_relres    = state_relres;   % K x niter
params_out.state_mv        = state_mv;       % K x niter
end


%% ======================================================================
function E = state_solve(chi, E_inc, GS)
% (I + GS*diag(chi)) E = E_inc, solved on the cells where chi ~= 0
s = find(chi);
E = E_inc;
if isempty(s), return, end
Kmat = GS(s,s) .* chi(s).';
Kmat(1:numel(s)+1:end) = Kmat(1:numel(s)+1:end) + 1;
E(s,:) = Kmat \ E_inc(s,:);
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
function chi = passive(chi, eb)
% imag(eps) <= 0 (e^{jwt}) at every frequency, eps = eb(k)*(1 + chi)
for k = 1:numel(eb)
    ep  = eb(k) * (1 + chi);
    ep  = complex(real(ep), min(imag(ep), 0));
    chi = ep / eb(k) - 1;
end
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