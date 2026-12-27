function [contrast, fields_out, params_out] = VBIM3D_grouped(params, fields)
%VBIM3D_GROUPED  3-D vector variational Born iterative method, one group of K frequencies
%   params.f          1 x K frequencies [Hz]
%   params.eb         1 x K complex background permittivity, one per frequency
%   params.rec_coord  M x 3 receiver coordinate of each measurement (same for every frequency);
%                     measurement c = transmitter i, receiver j > i, i in the outer loop
%   params.geom, Nx, Ny, Nz, masking, niter, gamma_rel, tol_CG, n_cg_max   as in VBIM3D
%                     defaults: gamma_rel = 1e-5, tol_CG = 1e-8, n_cg_max = 100
%   fields.E_ref_o    1 x K cell: E_ref_o{k} = incident field on the grid (3N x n_src) at f(k)
%   fields.E_s        1 x K cell: E_s{k}     = measured scattered field (3M values) at f(k)
%   fields.x_0        optional starting contrast (N x 1), e.g. the result of the previous group
%   For a single frequency, E_ref_o and E_s may be passed without cells (= VBIM3D).
%   params.src_idx    optional M x 1 transmitter of each row of rec_coord (from get_rec_coord
%                     with an active-receiver file); default: i with receivers j > i, as above
%
%   [n_green Inf]     iterations between reference (Green's function) updates:
%                      =1 in DBIM, inf is BIM
%   [green_tol 1e-6], [green_niter_max 50]   the reference updates, as in VBIM3D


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
green_tol = getfielddef(params, 'green_tol', 1e-6);
green_niter_max = getfielddef(params, 'green_niter_max', 50);
if ~any(strcmp(forward, {'ns','gmres'}))
    error('VBIM3D_grouped:forward', 'forward must be ''ns'' or ''gmres'' (no ''lu'' in 3D).');
end
if ~(n_green >= 1), error('VBIM3D_grouped:n_green', 'n_green must be >= 1 (Inf: never update).'); end

x_nE = params.geom.x(:);
y_nE = params.geom.y(:);
z_nE = params.geom.z(:);
Nx   = params.Nx;  Ny = params.Ny;  Nz = params.Nz;
N    = Nx*Ny*Nz;
masking = getfielddef(params, 'masking', false(N,1));
masking = logical(masking(:));
kp   = find(~masking);
nk   = numel(kp);
kk   = [kp; kp+N; kp+2*N];          % the three field components on the unmasked voxels

x_0 = getfielddef(fields, 'x_0', zeros(N,1));
x_0 = double(x_0(:));
if any(x_0(masking) ~= 0)
    warning('VBIM3D_grouped:x0mask', 'x_0 is nonzero on masked voxels; those voxels are set to zero.');
    x_0(masking) = 0;
end

%% measurement pairs: params.src_idx, or by default (reciprocity) transmitter i, receiver j > i, as in VBIM3D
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
    error('VBIM3D_grouped:src_idx', 'size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, numel(src_idx), n_src);
end
[ru, ~, ir] = unique(rec, 'rows');  ir = ir(:);         % distinct receiver positions
n_ru = size(ru, 1);
meas = sub2ind([n_ru, n_src], ir, src_idx);           % (receiver, transmitter) of each measurement

%% data, one block per frequency
E_inc = cell(1,K);  y = cell(1,K);  scale = zeros(1,K);  w = zeros(1,K);  ys = zeros(1,K);
for k = 1:K
    assert(isequal(size(E_inc_all{k}), [3*N n_src]), 'E_ref_o{%d} must be 3N x n_src', k);
    assert(numel(E_s_all{k}) == 3*M, 'E_s{%d} must have 3M = %d values', k, 3*M);
    scale(k) = max(abs(E_inc_all{k}(:)));
    E_inc{k} = double(E_inc_all{k}(kk,:)) / scale(k);     % incident fields on the unmasked voxels
    y{k}     = double(E_s_all{k}(:)) / scale(k);
    w(k)     = 1/norm(y{k});
    ys(k)    = sum(abs(y{k}));
end

%% Green's operators, one set per frequency (unmasked voxels only)
dx = abs(x_nE(2) - x_nE(1));
an = getfielddef(params.geom, 'an', dx*(3/(4*pi))^(1/3));
% GS_k by circular convolution on the bounding box of the unmasked voxels
[i1, i2, i3] = ind2sub([Nx Ny Nz], kp);
lo  = [min(i1) min(i2) min(i3)];
bsz = [max(i1) max(i2) max(i3)] - lo + 1;
pad = sub2ind(bsz, i1 - lo(1) + 1, i2 - lo(2) + 1, i3 - lo(3) + 1);
GS = cell(1,K);  GDu = cell(1,K);  Gii = zeros(1,K);
for k = 1:K
    kb = 2*pi*f(k)*sqrt(eb(k))/c0;
    Ghat   = compute_G3D_kernel_fft(bsz(1), bsz(2), bsz(3), dx, dx, dx, f(k), eb(k), an);
    GS{k}  = @(V) apply_G(V, Ghat, pad, bsz);
    Gii(k) = self_term(f(k), eb(k), an);                   % diagonal of GS_k
    % homogeneous data Green's function: field of a unit x-, y-, z-dipole at each distinct
    % receiver (columns: x-dipoles of all receivers, then y, then z)
    GDu{k} = complex(zeros(3*nk, 3*n_ru));
    for q = 1:3
        u = zeros(1,3);  u(q) = 1;
        for j = 1:n_ru
            GDu{k}(:, (q-1)*n_ru + j) = dipole_field(ru(j,:), u, x_nE(kp), y_nE(kp), z_nE(kp), kb, an);
        end
    end
end
clear Ghat

%% starting values, per frequency: U_inc = [E_inc, GDu] (sources: transmitters, then the
%% receiver dipoles by reciprocity), or those of x_0 by GMRES to 1e-8
U_inc = cell(1,K);  U = cell(1,K);  E = cell(1,K);  GDref = cell(1,K);  Es_ref = cell(1,K);
for k = 1:K
    U_inc{k} = [E_inc{k}, GDu{k}];
    U{k} = U_inc{k};
    if any(x_0 ~= 0)
        U{k} = solve_fields(U_inc{k}, U_inc{k}, x_0(kp), GS{k}, Gii(k), 1e-8, 50, 40, 'VBIM3D_grouped:x0field');
    end
    E{k} = U{k}(:, 1:n_src);
end

%% VBIM
chi = x_0;
x   = zeros(nk,1);
MSE = zeros(1,niter);  RRE = zeros(1,niter);  RRE_f = zeros(K,niter);
state_relres = zeros(K,niter);  state_mv = zeros(K,niter);  green_iters = [];
J = complex(zeros(K*3*M, nk));  r = zeros(K*3*M, 1);

% absolute gamma from the homogeneous-background Jacobian (same for any x_0)
for k = 1:K
    rows = (k-1)*3*M + (1:3*M);
    J(rows,:) = w(k) * data_matrix(GDu{k}, E_inc{k}, nk, n_ru, src_idx, ir);
end
gamma = gamma_rel * norm2_est(J);

tic
for iter = 1:niter
    prev_chi = chi;
    if iter == 1 || (isfinite(n_green) && mod(iter-1, n_green) == 0)
        % reference update: chi_ref = chi; per frequency its fields, data Green's function
        % and scattered field, and what x has to explain on top of chi_ref
        chi_ref = chi;  x = zeros(nk,1);  green_iters(end+1) = iter;
        cr  = chi_ref(kp);
        cr3 = repmat(cr, 3, 1);
        for k = 1:K
            if ~any(cr)
                U{k} = U_inc{k};
            elseif isempty(green_tol)       % the state update of every column, as DBIM
                op = @(v) v - GS{k}(cr3 .* v);
                if use_eba, P = 1 ./ (1 - Gii(k)*cr3); else, P = []; end
                n_col = size(U{k}, 2);
                rr = zeros(1,n_col);  mv = zeros(1,n_col);
                for s = 1:n_col
                    [U{k}(:,s), mv(s), rr(s)] = state_update(forward, op, U_inc{k}(:,s), U{k}(:,s), P, n_max, state_tol);
                end
                state_relres(k,iter) = max(rr);  state_mv(k,iter) = mean(mv);
            else                            % accurate reference: to green_tol, at most green_niter_max GMRES iterations
                [U{k}, state_relres(k,iter), mvs] = solve_fields(U_inc{k}, U{k}, cr, GS{k}, Gii(k), green_tol, green_niter_max, 1, '');
                state_mv(k,iter) = mean(mvs);
            end
            E{k}      = U{k}(:, 1:n_src);
            GDref{k}  = U{k}(:, n_src+1:end);
            Es_ref{k} = data_of(cr3 .* E{k}, GDu{k}, n_ru, meas);   % E_s(chi_ref)
            rows = (k-1)*3*M + (1:3*M);
            r(rows) = w(k) * (y{k} - Es_ref{k});
        end
    else
        % forward: the total fields in chi = chi_ref + x at every frequency; GD_ref fixed
        chi3 = repmat(chi(kp), 3, 1);
        for k = 1:K
            op = @(v) v - GS{k}(chi3 .* v);
            if use_eba, P = 1 ./ (1 - Gii(k)*chi3); else, P = []; end
            rr = zeros(1,n_src);  mv = zeros(1,n_src);
            for s = 1:n_src
                [E{k}(:,s), mv(s), rr(s)] = state_update(forward, op, E_inc{k}(:,s), E{k}(:,s), P, n_max, state_tol);
            end
            state_relres(k,iter) = max(rr);  state_mv(k,iter) = mean(mv);
        end
    end
    for k = 1:K
        rows = (k-1)*3*M + (1:3*M);
        J(rows,:) = w(k) * data_matrix(GDref{k}, E{k}, nk, n_ru, src_idx, ir);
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
        rows = (k-1)*3*M + (1:3*M);
        RRE_f(k,iter) = sum(abs(res(rows))) / (w(k)*ys(k));
    end
    MSE(iter) = norm(chi - prev_chi) / norm(chi);
    RRE(iter) = sum(abs(res)) / sum(w .* ys);
    fprintf('iteration %d | RRE %.5g | MSE %.5g | max|chi| %.3f\n', ...
            iter, RRE(iter), MSE(iter), max(abs(chi)));
end
fprintf('VBIM3D_grouped done in %.1f s\n', toc);

%% returned contrast and its fields (those of the last iteration, as in VBIM3D)
contrast = [chi, chi - x_0];
fields_out.E_o_new = cell(1,K);  fields_out.E_s_new = cell(1,K);
for k = 1:K
    rows = (k-1)*3*M + (1:3*M);
    fields_out.E_o_new{k} = full_grid(scale(k) * E{k}, kk, N);    % NaN on the masked voxels
    fields_out.E_s_new{k} = reshape(scale(k) * (Es_ref{k} + J(rows,:)*x / w(k)), size(E_s_all{k}));   % after the last update
end

params_out.f     = f;
params_out.MSE   = MSE;
params_out.RRE   = RRE;           % 1 x niter, all frequencies together
params_out.RRE_f = RRE_f;         % K x niter, per frequency
params_out.gamma = gamma;
params_out.n_green         = n_green;
params_out.green_tol       = green_tol;
params_out.green_niter_max = green_niter_max;
params_out.green_iters     = green_iters;
params_out.forward         = forward;
params_out.eba             = use_eba;
params_out.state_niter_max = n_max;
params_out.state_tol       = state_tol;
params_out.state_relres    = state_relres;   % K x niter
params_out.state_mv        = state_mv;       % K x niter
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


function [E, worst, mvs] = solve_fields(B, E0, chi, GS, Gii, tol, m, n_cycles, wid)
% (I - GS*diag(chi)) E = B column by column, GMRES(m) with at most n_cycles cycles to tol, with
% the EBA preconditioner, warm-started from E0; worst relres and the FFT products per column.
% A warning if tol is not reached, unless wid is empty (capped reference updates)
chi3 = repmat(chi, 3, 1);
op = @(v) v - GS(chi3 .* v);
P  = 1 ./ (1 - Gii*chi3);
E  = E0;  worst = 0;  mvs = zeros(1, size(B,2));
for s = 1:size(B,2)
    [E(:,s), mvs(s), rr] = gmres_right(op, B(:,s), E0(:,s), P, m, tol, n_cycles);
    worst = max(worst, rr);
end
if worst > tol && ~isempty(wid), warning(wid, 'worst GMRES relres %.1e (tolerance %.0e)', worst, tol); end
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


function out = apply_G(V, Ghat, pad, bsz)
% GS*V by circular convolution on the padded bounding box, V = [Vx; Vy; Vz] on the unmasked voxels
nk = numel(pad);
L  = 2*bsz;
F  = cell(1,3);
for q = 1:3
    a = zeros(bsz);
    a(pad) = V((q-1)*nk + (1:nk));
    F{q} = fftn(a, L);
end
Ex = ifftn(Ghat.xx.*F{1} + Ghat.xy.*F{2} + Ghat.zx.*F{3});
Ey = ifftn(Ghat.xy.*F{1} + Ghat.yy.*F{2} + Ghat.yz.*F{3});
Ez = ifftn(Ghat.zx.*F{1} + Ghat.yz.*F{2} + Ghat.zz.*F{3});
Ex = Ex(1:bsz(1), 1:bsz(2), 1:bsz(3));
Ey = Ey(1:bsz(1), 1:bsz(2), 1:bsz(3));
Ez = Ez(1:bsz(1), 1:bsz(2), 1:bsz(3));
out = [Ex(pad); Ey(pad); Ez(pad)];
end


function A = data_matrix(GD, E, nk, n_ru, src_idx, rec_idx)
% A(c + (q-1)M, n) = sum_p GD_{q-dipole at rec(c)}^p(n) * E_{src(c)}^p(n), in row blocks
M  = numel(src_idx);
A  = complex(zeros(3*M, nk));
ix = 1:nk;  iy = nk+1:2*nk;  iz = 2*nk+1:3*nk;
for c0 = 1:256:M
    rows = c0:min(c0+255, M);
    Ex = E(ix, src_idx(rows)).';  Ey = E(iy, src_idx(rows)).';  Ez = E(iz, src_idx(rows)).';
    for q = 1:3
        cols = (q-1)*n_ru + rec_idx(rows);
        A((q-1)*M + rows, :) = GD(ix, cols).'.*Ex + GD(iy, cols).'.*Ey + GD(iz, cols).'.*Ez;
    end
end
end


function F = full_grid(Fk, kk, N)
% fields on the unmasked voxels -> whole grid, NaN on the masked voxels
F = nan(3*N, size(Fk,2)) + 1i*nan;
F(kk,:) = Fk;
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


function s2 = norm2_est(A)
% ||A||^2 by power iteration (no full SVD)
v  = full(sum(abs(A),1)).';
v  = v / norm(v);
s2 = 0;
for it = 1:100
    w   = A' * (A * v);
    s2n = real(v' * w);
    v   = w / norm(w);
    if abs(s2n - s2) <= 1e-8 * s2n, s2 = s2n; break; end
    s2  = s2n;
end
end


function y = data_of(V, GDu, n_rec, lin_m)
% data of the sources V (3nk x n_src): for every measurement c and component q, the field at
% receiver rec(c) of the sources of transmitter src(c)
y = zeros(3*numel(lin_m), 1);
M = numel(lin_m);
for q = 1:3
    S = GDu(:, (q-1)*n_rec + (1:n_rec)).' * V;          % receivers x transmitters
    y((q-1)*M + (1:M)) = S(lin_m);
end
end


function chi = passive(chi, eb)
% imag(eps) <= 0 (e^{jwt}) at every frequency, eps = eb(k)*(1 + chi)
for k = 1:numel(eb)
    ep  = eb(k) * (1 + chi);
    ep  = complex(real(ep), min(imag(ep), 0));
    chi = ep / eb(k) - 1;
end
end


%% ======================================================================
function E = dipole_field(p, u, xn, yn, zn, kb, an)
% field of a unit dipole at p along u, from the same dyadic as the solver
ddx = xn(:) - p(1);  ddy = yn(:) - p(2);  ddz = zn(:) - p(3);
r = sqrt(ddx.^2 + ddy.^2 + ddz.^2);
[gxx,gyy,gzz,gxy,gyz,gzx] = compute_G3D_dyadic(kb, r, ddx, ddy, ddz, an);
E = [gxx*u(1) + gxy*u(2) + gzx*u(3); gxy*u(1) + gyy*u(2) + gyz*u(3); gzx*u(1) + gyz*u(2) + gzz*u(3)];
end


function Gii = self_term(f,epsc_b,a)
c0 = 3e8;
kb = -2*pi*f*sqrt(epsc_b)/c0;
jk = 1i*kb;
Gii = (1/3)*(2*(1 - jk*a)*exp(jk*a) - 3);
end


function G_kernel_fft = compute_G3D_kernel_fft(Nx,Ny,Nz,dx,dy,dz,f,epsc_b,a)
c0 = 3e8;
kb = 2*pi*f*sqrt(epsc_b)/c0;
[X,Y,Z] = ndgrid([0:Nx-1,-Nx:-1]*dx,[0:Ny-1,-Ny:-1]*dy,[0:Nz-1,-Nz:-1]*dz);
R = sqrt(X.^2 + Y.^2 + Z.^2);
[gxx,gyy,gzz,gxy,gyz,gzx] = compute_G3D_dyadic(kb,R,X,Y,Z,a);
G_kernel_fft.xx = fftn(gxx);
G_kernel_fft.yy = fftn(gyy);
G_kernel_fft.zz = fftn(gzz);
G_kernel_fft.xy = fftn(gxy);
G_kernel_fft.yz = fftn(gyz);
G_kernel_fft.zx = fftn(gzx);
end


function [gxx,gyy,gzz,gxy,gyz,gzx] = compute_G3D_dyadic(kb,r,dx,dy,dz,a)
kb  = -kb;
jk  = 1i*kb;
gxx = zeros(size(r));
gyy = gxx;  gzz = gxx;  gxy = gxx;  gyz = gxx;  gzx = gxx;

sing = (r == 0);
if any(sing(:))
    Gii = (1/3)*(2*(1 - jk*a)*exp(jk*a) - 3);
    gxx(sing) = Gii;  gyy(sing) = Gii;  gzz(sing) = Gii;
end

idx = ~sing;
if ~any(idx(:))
    return;
end

r0 = r(idx);  dx0 = dx(idx);  dy0 = dy(idx);  dz0 = dz(idx);
jkr = jk.*r0;
te  = exp(jkr)./r0;
fp  = exp(jkr).*(jkr-1)./r0.^2;
f2p = exp(jkr).*(2 - 2*jkr + jkr.^2)./r0.^3;
c3  = a/kb^2*(sin(kb*a)/(kb*a) - cos(kb*a));

gxx(idx) = c3.*((dx0./r0).^2.*f2p + fp.*(1-(dx0./r0).^2)./r0 + kb^2.*te);
gyy(idx) = c3.*((dy0./r0).^2.*f2p + fp.*(1-(dy0./r0).^2)./r0 + kb^2.*te);
gzz(idx) = c3.*((dz0./r0).^2.*f2p + fp.*(1-(dz0./r0).^2)./r0 + kb^2.*te);
gxy(idx) = c3.*(dx0.*dy0./r0.^2.*f2p - fp.*dx0.*dy0./r0.^3);
gyz(idx) = c3.*(dy0.*dz0./r0.^2.*f2p - fp.*dy0.*dz0./r0.^3);
gzx(idx) = c3.*(dz0.*dx0./r0.^2.*f2p - fp.*dz0.*dx0./r0.^3);
end


function s = getfielddef(st, fn, d)
if isfield(st, fn) && ~isempty(st.(fn)), s = st.(fn); else, s = d; end
end