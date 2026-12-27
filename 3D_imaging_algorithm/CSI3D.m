function [contrast, fields_out, params_out] = CSI3D(params, fields)
%   CSI3D  3-D vector contrast source inversion: CSI or MR-CSI.
%   E_p = [Ex; Ey; Ez] and the contrast sources W_p = chi.*E_p have three components per voxel;
%   fields.E_s has 3M values [Ex(1..M); Ey(1..M); Ez(1..M)], measurement 
%   c = transmitter
%   src_idx(c), receiver params.rec_coord(c,:).
%   optional params.src_idx (M x 1): transmitter of each measurement, i.e. of each row of
%     params.rec_coord and value of E_s (from get_rec_coord with an active-receiver file);
%     default: transmitter i with receivers j > i, i in the outer loop (reciprocity).
%          params.mr = false: chi = sum_p W_p.*conj(E_p) ./ sum_p |E_p|^2  (CSI)
%          params.mr = true : one preconditioned CG step on F_CSI*F_MR,
%                             F_MR the weighted L2-norm total variation,
%                             with exact (quartic) line search      (MR-CSI)
%        (sums over the sources p and the three field components)
%   Starting point: fields.W_0 (3N x n_src) if given; else, if fields.x_0 is nonzero, its fields
%   solved by GMRES to 1e-6 and W = x_0.*E; else backpropagation.
%   [gamma_rel 0]  the first chi = sum W.*conj(E) ./ (sum |E|^2 + gamma), gamma relative to the
%                  incident field power
%   [n_print 50]   print every n_print iterations
%   Output: contrast = [chi, chi - x_0]; fields_out.W (3N x n_src), fields_out.E_o_new

c0 = 3e8;

f         = params.f;
eb        = params.eb;
rec       = params.rec_coord;
niter     = params.niter;
gamma_rel = getfielddef(params, 'gamma_rel', 0);
mr        = getfielddef(params, 'mr', false);
n_print   = getfielddef(params, 'n_print', 50);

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

E_inc = double(fields.E_ref_o);
E_s   = double(fields.E_s(:));
scale = max(abs(E_inc(:)));
E_inc = E_inc / scale;
E_s   = E_s / scale;
n_src = size(E_inc, 2);
M     = numel(E_s)/3;
W_0   = getfielddef(fields, 'W_0', []);
x_0   = getfielddef(fields, 'x_0', zeros(N,1));
x_0   = double(x_0(:));
if any(x_0(masking) ~= 0)
    warning('CSI3D:x0mask', 'x_0 is nonzero on masked voxels; those voxels are set to zero.');
    x_0(masking) = 0;
end
has_x0 = any(x_0 ~= 0);

vsum = @(A) sum(reshape(A, nk, []), 2);      % per voxel: sum over the 3 components and the sources
ch3  = @(c) repmat(c, 3, 1);                 % a voxel quantity on the 3 components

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
GSH = @(V) conj(GS(conj(V)));                 % GS is (complex) symmetric
Gii = self_term(f, eb, an);                   % self term = diagonal of GS

% GD: the field of a unit x-, y-, z-dipole at each distinct receiver, on the unmasked voxels
% (columns: x-dipoles of all receivers, then y, then z); by reciprocity, row c of the data
% operator, as in BIM3D and DBIM3D
[ru, ~, ir] = unique(rec, 'rows');  ir = ir(:);
n_rec = size(ru, 1);
GDu = complex(zeros(3*nk, 3*n_rec));
for q = 1:3
    u = zeros(1,3);  u(q) = 1;
    for j = 1:n_rec
        GDu(:, (q-1)*n_rec + j) = dipole_field(ru(j,:), u, x_nE(kp), y_nE(kp), z_nE(kp), kb, an);
    end
end

%% measurements: c = transmitter src_idx(c), receiver rec(c,:)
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
    error('CSI3D:src_idx', 'numel(E_s)/3 = %d, size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, size(rec, 1), numel(src_idx), n_src);
end
lin_m = sub2ind([n_rec n_src], ir, src_idx);             % measurement c -> (receiver, transmitter)
GDW   = @(V) data_of(V, GDu, n_rec, lin_m);              % data of the contrast sources V: 3M x 1
GDH   = @(r) data_adj(r, GDu, n_rec, n_src, ir, src_idx);  % adjoint of GDW: 3nk x n_src
eta_S = 1 / sum(abs(E_s).^2);

%% initial contrast sources and contrast
Ei  = E_inc(kk, :);
x0k = x_0(kp);
if ~isempty(W_0)
    W = double(W_0(kk, :)) / scale;
elseif has_x0
    E0 = solve_fields(Ei, Ei, x0k, GS, Gii, 1e-6, 'CSI3D:x0field');
    W  = ch3(x0k) .* E0;
else
    % backpropagation, per transmitter: W_p = (||g_p||^2/||GD g_p||^2) g_p, g_p = GD_p'*f_p
    G   = GDH(E_s);
    GDg = GDW(G);                                % measurement c holds GD_c * g_{src(c)}
    num = sum(abs(G).^2, 1);
    den = accumarray(repmat(src_idx, 3, 1), abs(GDg).^2, [n_src 1]).';
    a   = zeros(1, n_src);
    a(den > 0) = num(den > 0) ./ den(den > 0);   % a transmitter with no measurements starts at zero
    W = G .* a;
end
E = Ei + GS(W);
gamma = gamma_rel * mean(vsum(abs(Ei).^2));
if has_x0
    chi = x0k;
else
    chi = vsum(W .* conj(E)) ./ (vsum(abs(E).^2) + gamma);
    chi = passive(chi, eb);
end

%% CSI / MR-CSI
rho = E_s - GDW(W);                           % data error
r   = ch3(chi) .* E - W;                      % object error
v = [];  g_prev = [];                         % CG memory, contrast sources
d = [];  gc_prev = [];  gcp_prev = [];        % CG memory, contrast
F_cost = zeros(1,niter);  MSE = zeros(1,niter);  RRE = zeros(1,niter);
ref_f  = sum(abs(E_s));

tic
for iter = 1:niter
    eta_D = 1 / sum(sum(abs(ch3(chi) .* Ei).^2));

    % 1. contrast sources
    g = -eta_S * GDH(rho) - eta_D * (r - GSH(ch3(conj(chi)) .* r));
    if isempty(g_prev)
        v = -g;
    else
        beta = max(real(sum(conj(g(:)) .* (g(:) - g_prev(:)))) / sum(abs(g_prev(:)).^2), 0);
        v = -g + beta * v;
    end
    g_prev = g;
    GDv = GDW(v);
    GSv = GS(v);
    Lv  = v - ch3(chi) .* GSv;                % object-error operator applied to v
    alpha = real(eta_S * sum(conj(GDv(:)) .* rho(:)) + eta_D * sum(conj(Lv(:)) .* r(:))) ...
          / (eta_S * sum(abs(GDv(:)).^2) + eta_D * sum(abs(Lv(:)).^2));
    W   = W + alpha * v;
    rho = rho - alpha * GDv;

    % 2. total fields
    E = E + alpha * GSv;

    % 3. contrast
    prev_chi = chi;
    if mr
        [chi, d, gc_prev, gcp_prev] = mr_step(chi, W, E, rho, eta_S, eta_D, ...
                                              d, gc_prev, gcp_prev, kp, Nx, Ny, Nz);
    else
        chi = vsum(W .* conj(E)) ./ vsum(abs(E).^2);
    end

    % 4. passivity
    chi = passive(chi, eb);
    r = ch3(chi) .* E - W;

    % after the update
    eta_D = 1 / sum(sum(abs(ch3(chi) .* Ei).^2));
    F_cost(iter) = eta_S * sum(abs(rho(:)).^2) + eta_D * sum(abs(r(:)).^2);
    RRE(iter) = sum(abs(rho(:))) / ref_f;
    MSE(iter) = norm(chi - prev_chi) / norm(chi);
    if iter == 1 || mod(iter, n_print) == 0 || iter == niter
        fprintf('iteration %d | RRE %.5g | MSE %.5g | max|chi| %.3f\n', ...
                iter, RRE(iter), MSE(iter), max(abs(chi)));
    end
end
if mr, name = 'MR-CSI3D'; else, name = 'CSI3D'; end
fprintf('%s done in %.1f s\n', name, toc);

chi_full = zeros(N,1);
chi_full(kp) = chi;
contrast = [chi_full, chi_full - x_0];

W_full = zeros(3*N, n_src);
W_full(kk,:) = W;
Es_k = GDW(W);

fields_out.W       = scale * W_full;
fields_out.E_o_new = full_grid(scale * E, kk, N);     % total fields, NaN on the masked voxels
fields_out.E_s_new = scale * Es_k;
params_out.F     = F_cost;
params_out.MSE   = MSE;
params_out.RRE   = RRE;      % data error of W (not of chi)
params_out.gamma = gamma;
end


%% ======================================================================
function [chi, d, g_prev, gp_prev] = mr_step(chi, W, E, rho, eta_S, eta_D, ...
                                             d, g_prev, gp_prev, kp, Nx, Ny, Nz)
% one preconditioned Polak-Ribiere step on F(chi) = F_CSI(chi)*F_MR(chi),
% F_MR normalized so that F_MR(chi_{n-1}) = 1
nk   = numel(chi);
vsum = @(A) sum(reshape(A, nk, []), 2);
r   = repmat(chi, 3, 1) .* E - W;
F_D = eta_D * sum(abs(r(:)).^2);
F_C = eta_S * sum(abs(rho(:)).^2) + F_D;

[Dx, Dy, Dz] = grad3(chi, kp, Nx, Ny, Nz);
delta2 = F_D;                                 % steering parameter (differences in voxels)
b2 = zeros(Nx, Ny, Nz);
b2(kp) = 1 ./ (nk * (abs(Dx(kp)).^2 + abs(Dy(kp)).^2 + abs(Dz(kp)).^2 + delta2));

gD = eta_D * vsum(conj(E) .* r);
gR = div3(b2 .* Dx, b2 .* Dy, b2 .* Dz, kp);  % D'*(b^2 .* D*chi)
g  = gD + F_C * gR;
gp = g ./ vsum(abs(E).^2);                    % preconditioned gradient
if isempty(g_prev)
    d = -gp;
else
    beta = max(real(sum(conj(g) .* (gp - gp_prev))) / real(sum(conj(g_prev) .* gp_prev)), 0);
    d = -gp + beta * d;
end
g_prev = g;  gp_prev = gp;

% exact line search: F(a) = (a0 + a1*a + a2*a^2)*(c0 + c1*a + c2*a^2)
dE = repmat(d, 3, 1) .* E;
a0 = F_C;
a1 = 2 * eta_D * real(sum(conj(dE(:)) .* r(:)));
a2 = eta_D * sum(abs(dE(:)).^2);
[Ddx, Ddy, Ddz] = grad3(d, kp, Nx, Ny, Nz);
c0 = 1;
c1 = 2 * real(sum(b2(:) .* (conj(Dx(:)) .* Ddx(:) + conj(Dy(:)) .* Ddy(:) + conj(Dz(:)) .* Ddz(:))));
c2 = sum(b2(:) .* (abs(Ddx(:)).^2 + abs(Ddy(:)).^2 + abs(Ddz(:)).^2));
rts = roots([4*a2*c2, 3*(a1*c2 + a2*c1), 2*(a1*c1 + a2*c0 + a0*c2), a1*c0 + a0*c1]);
rts = real(rts(abs(imag(rts)) <= 1e-8 * max(abs(rts), 1)));
if isempty(rts)
    return
end
Fa = (a0 + a1*rts + a2*rts.^2) .* (c0 + c1*rts + c2*rts.^2);
[~, ib] = min(Fa);
chi = chi + rts(ib) * d;
end


%% ======================================================================
function [Dx, Dy, Dz] = grad3(u, kp, Nx, Ny, Nz)
% forward differences on the voxel grid; u is given on the support, zero elsewhere
U = zeros(Nx, Ny, Nz);
U(kp) = u;
Dx = cat(1, U(2:end,:,:) - U(1:end-1,:,:), zeros(1, Ny, Nz));
Dy = cat(2, U(:,2:end,:) - U(:,1:end-1,:), zeros(Nx, 1, Nz));
Dz = cat(3, U(:,:,2:end) - U(:,:,1:end-1), zeros(Nx, Ny, 1));
end


function u = div3(Px, Py, Pz, kp)
% adjoint of grad3, returned on the support
[Nx, Ny, Nz] = size(Px);
U = cat(1, zeros(1, Ny, Nz), Px(1:end-1,:,:)) - cat(1, Px(1:end-1,:,:), zeros(1, Ny, Nz)) ...
  + cat(2, zeros(Nx, 1, Nz), Py(:,1:end-1,:)) - cat(2, Py(:,1:end-1,:), zeros(Nx, 1, Nz)) ...
  + cat(3, zeros(Nx, Ny, 1), Pz(:,:,1:end-1)) - cat(3, Pz(:,:,1:end-1), zeros(Nx, Ny, 1));
u = U(kp);
end


%% ======================================================================
function y = data_of(V, GDu, n_rec, lin_m)
% data of the contrast sources V (3nk x n_src): for every measurement c and component q,
% the field at receiver rec(c) of the sources of transmitter src(c)
y = zeros(3*numel(lin_m), 1);
M = numel(lin_m);
for q = 1:3
    S = GDu(:, (q-1)*n_rec + (1:n_rec)).' * V;          % receivers x transmitters
    y((q-1)*M + (1:M)) = S(lin_m);
end
end


function G = data_adj(r, GDu, n_rec, n_src, ir, src_idx)
% adjoint of data_of: 3nk x n_src
M = numel(ir);
G = zeros(size(GDu, 1), n_src);
for q = 1:3
    R = sparse(ir, src_idx, r((q-1)*M + (1:M)), n_rec, n_src);
    G = G + conj(GDu(:, (q-1)*n_rec + (1:n_rec))) * R;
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
% GS*V by circular convolution on the padded bounding box, column by column,
% V = [Vx; Vy; Vz] on the unmasked voxels
nk  = numel(pad);
L   = 2*bsz;
out = complex(zeros(size(V)));
for s = 1:size(V, 2)
    F = cell(1,3);
    for q = 1:3
        a = zeros(bsz);
        a(pad) = V((q-1)*nk + (1:nk), s);
        F{q} = fftn(a, L);
    end
    Ex = ifftn(Ghat.xx.*F{1} + Ghat.xy.*F{2} + Ghat.zx.*F{3});
    Ey = ifftn(Ghat.xy.*F{1} + Ghat.yy.*F{2} + Ghat.yz.*F{3});
    Ez = ifftn(Ghat.zx.*F{1} + Ghat.yz.*F{2} + Ghat.zz.*F{3});
    Ex = Ex(1:bsz(1), 1:bsz(2), 1:bsz(3));
    Ey = Ey(1:bsz(1), 1:bsz(2), 1:bsz(3));
    Ez = Ez(1:bsz(1), 1:bsz(2), 1:bsz(3));
    out(:, s) = [Ex(pad); Ey(pad); Ez(pad)];
end
end


function F = full_grid(Fk, kk, N)
% fields on the unmasked voxels -> whole grid, NaN on the masked voxels
F = nan(3*N, size(Fk,2)) + 1i*nan;
F(kk,:) = Fk;
end


function chi = passive(chi, eb)
ep  = eb*(1 + chi);
ep  = complex(real(ep), min(imag(ep), 0));
chi = ep/eb - 1;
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