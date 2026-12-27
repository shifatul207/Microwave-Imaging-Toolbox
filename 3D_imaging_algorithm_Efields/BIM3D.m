function [contrast, fields_out, params_out] = BIM3D(params, fields)
%BIM3D  3-D vector Born iterative method.
%   Forward: (I - GS*diag(chi)) E = E_inc at every Born iteration, by params.forward:
%     ['gmres']  GMRES, right-preconditioned by P, GS applied by FFT
%     'ns'       Neumann (Born-series) sweeps, GS applied by FFT:
%                    E <- E + P.*r,  r = E_inc - (E - GS*(chi.*E))
%     [eba true]             P = 1./(1 - Gii*chi), Gii the self term (diagonal) of GS;
%                            false: P = 1
%     [state_niter_max 1]    state budget: at most this many sweeps ('ns') or Krylov vectors
%                            ('gmres') per source per Born iteration (1 FFT product each,
%                            plus 1 for the residual)
%     [state_tol 1e-6]       tolerance for state equation: ||r|| / ||E_inc|| <= state_tol
%   E = [Ex; Ey; Ez] has three components per voxel. The forward problem is solved on the
%   unmasked voxels only (chi = 0 elsewhere), with GS applied by FFT on their bounding box.

%   optional fields.x_0 is the starting contrast (default=0; zero on the masked voxels).
%     If x_0 is nonzero, its field is first solved by GMRES to tol=1e-8

%   Inverse: CGLS on (A'A + gamma I) x = A'y, gamma = gamma_rel*||A||^2 set
%   at iteration 1 (||A||^2 by power iteration) and held fixed
%   fields.E_s is the total measured scattered field, 3M values [Ex(1..M); Ey(1..M); Ez(1..M)];
%   measurement c = transmitter src_idx(c), receiver params.rec_coord(c,:)
%   optional params.src_idx (M x 1): transmitter of each measurement, i.e. of each row of
%     params.rec_coord and value of E_s (from get_rec_coord with an active-receiver file);
%     default: transmitter i with receivers j > i, i in the outer loop (reciprocity).

%   Defaults: gamma_rel = 1e-5, tol_CG = 1e-6, n_cg_max = 100.
%   Output: contrast = [x_0 + x, x]: column 1 is the absolute contrast, column 2 the
%   differential contrast with respect to the initial guess x_0.
%   fields_out.E_o_new: total field of each source on the grid (3N x n_src), NaN on the
%   masked voxels
%   params_out.state_relres: worst relative state residual over the columns, per iteration
%   params_out.state_mv:     mean FFT products per column, per iteration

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
if ~any(strcmp(forward, {'ns','gmres'}))
    error('BIM3D:forward', 'forward must be ''ns'' or ''gmres'' (no ''lu'' in 3D).');
end

x_nE = params.geom.x(:);
y_nE = params.geom.y(:);
z_nE = params.geom.z(:);
Nx   = params.Nx;  Ny = params.Ny;  Nz = params.Nz;
N    = Nx*Ny*Nz;
masking = logical(getfielddef(params, 'masking', false(N,1)));
kp   = find(~masking(:));
nk   = numel(kp);
kk   = [kp; kp+N; kp+2*N];          % the three field components on the unmasked voxels

E_inc = double(fields.E_ref_o);
E_s   = double(fields.E_s(:));
scale = max(abs(E_inc(:)));
E_inc = E_inc(kk,:) / scale;        % incident fields on the unmasked voxels
E_s   = E_s / scale;
n_src = size(E_inc, 2);
M     = numel(E_s)/3;
x_0   = getfielddef(fields, 'x_0', zeros(N,1));
x_0   = double(x_0(:));
if any(x_0(masking(:)) ~= 0)
    error('BIM3D:x_0', 'x_0 must be zero on the masked voxels.');
end

%% Green's operators
dx = abs(x_nE(2) - x_nE(1));
an = getfielddef(params.geom, 'an', dx*(3/(4*pi))^(1/3));
kb = 2*pi*f*sqrt(eb)/c0;

% GS by circular convolution on the bounding box of the unmasked voxels
[i1, i2, i3] = ind2sub([Nx Ny Nz], kp);
lo  = [min(i1) min(i2) min(i3)];
bsz = [max(i1) max(i2) max(i3)] - lo + 1;
pad = sub2ind(bsz, i1 - lo(1) + 1, i2 - lo(2) + 1, i3 - lo(3) + 1);
Ghat = compute_G3D_kernel_fft(bsz(1), bsz(2), bsz(3), dx, dx, dx, f, eb, an);
GS  = @(V) apply_G(V, Ghat, pad, bsz);
Gii = self_term(f, eb, an);

% data Green's function: field of a unit x-, y-, z-dipole at each receiver, on the unmasked voxels
[rec_u, ~, rec_idx] = unique(rec, 'rows');  rec_idx = rec_idx(:);
n_ru = size(rec_u, 1);
GD = complex(zeros(3*nk, 3*n_ru));
for q = 1:3
    u = zeros(1,3);  u(q) = 1;
    for j = 1:n_ru
        GD(:, (q-1)*n_ru + j) = dipole_field(rec_u(j,:), u, x_nE(kp), y_nE(kp), z_nE(kp), kb, an);
    end
end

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
    error('BIM3D:src_idx', 'numel(E_s)/3 = %d, size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, size(rec, 1), numel(src_idx), n_src);
end

%% starting field for 'ns' and 'gmres': E_inc, or the field of x_0 solved by GMRES
E = E_inc;
if any(x_0 ~= 0)
    E = solve_fields(E_inc, E_inc, x_0(kp), GS, Gii, 1e-8, 'BIM3D:x0field');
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
    chi3 = repmat(chi(kp), 3, 1);
    op = @(v) v - GS(chi3 .* v);
    if use_eba, P = 1 ./ (1 - Gii*chi3); else, P = []; end
    rr = zeros(1,n_src);  mv = zeros(1,n_src);
    for s = 1:n_src
        [E(:,s), mv(s), rr(s)] = state_update(forward, op, E_inc(:,s), E(:,s), P, n_max, state_tol);
    end
    state_relres(iter) = max(rr);  state_mv(iter) = mean(mv);

    A = data_matrix(GD, E, nk, n_ru, src_idx, rec_idx);
    y = E_s - A*x_0(kp);            % what x has to explain on top of x_0

    if iter == 1
        gamma = gamma_rel * norm2_est(A);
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
fprintf('BIM3D done in %.1f s\n', toc);

contrast = [x_0 + x, x];
fields_out.E_o_new = full_grid(scale * E, kk, N);
fields_out.E_s_new = scale * (A*xk + (E_s - y));   % = G_D((x_0 + x).*E)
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
% (I - GS*diag(chi)) E = B column by column, GMRES(50) to tol with the EBA preconditioner
chi3 = repmat(chi, 3, 1);
op = @(v) v - GS(chi3 .* v);
P  = 1 ./ (1 - Gii*chi3);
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