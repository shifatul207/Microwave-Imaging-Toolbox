function [contrast, fields_out, params_out] = CSI2D_TM(params, fields)
%   CSI2D_TM  2-D TM contrast source inversion: CSI or MR-CSI.
%   params.mr= true -> MR-CSI otherwise CSI
%   contrast chi. At each iteration:
%     1. Update W by one Polak-Ribiere CG step, with exact line search, on
%          F = eta_S*sum_p||f_p - GD*W_p||^2 + eta_D*sum_p||chi.*E_p - W_p||^2,
%          E_p = E_inc_p + GS*W_p.
%     2. Update the total fields E_p = E_inc_p + GS*W_p.
%     3. Update chi:
%          params.mr = false: chi = sum_p W_p.*conj(E_p) ./ sum_p |E_p|^2  (CSI)
%          params.mr = true : one preconditioned CG step on F_CSI*F_MR,
%                             F_MR the weighted L2-norm total variation,
%                             with exact (quartic) line search      (MR-CSI)
%   optional params.src_idx (M x 1): transmitter of each measurement, i.e. of each row of
%     params.rec_coord and value of E_s (from get_rec_coord with an active-receiver file);
%     default: transmitter i with receivers j > i, i in the outer loop (reciprocity).


c0 = 3e8;

f         = params.f;
eb        = params.eb;
rec       = params.rec_coord;
niter     = params.niter;
gamma_rel = getfielddef(params, 'gamma_rel', 0);
mr        = getfielddef(params, 'mr', false);
n_print   = getfielddef(params, 'n_print', 50);

x_nE = params.x_nE(:);
y_nE = params.y_nE(:);
N    = numel(x_nE);
masking = getfielddef(params, 'masking', false(N,1));
masking = logical(masking(:));
kp   = find(~masking);
nk   = numel(kp);

E_inc = fields.E_ref_o;
E_s   = fields.E_s(:);
scale = max(abs(E_inc(:)));
E_inc = E_inc / scale;
E_s   = E_s / scale;
n_src = size(E_inc, 2);
M     = numel(E_s);
W_0   = getfielddef(fields, 'W_0', []);
x_0   = getfielddef(fields, 'x_0', zeros(N,1));
x_0   = x_0(:);
if any(x_0(masking) ~= 0)
    warning('CSI2D_TM:x0mask', 'x_0 is nonzero on masked pixels; those pixels are set to zero.');
    x_0(masking) = 0;
end
has_x0 = any(x_0 ~= 0);

%% Green's operators
dx = abs(x_nE(2) - x_nE(1));
an = dx/sqrt(pi);
kb = 2*pi*f*sqrt(eb)/c0;

ix = round((x_nE - min(x_nE))/dx);
iy = round((y_nE - min(y_nE))/dx);
Nx = max(ix) + 1;
Ny = max(iy) + 1;
lin = sub2ind([Nx Ny], ix + 1, iy + 1);    
lin_k = lin(kp);

% GS by circular convolution on a padded grid
Lx = good_fft_size(2*Nx - 1);
Ly = good_fft_size(2*Ny - 1);
pad   = sub2ind([Lx Ly], ix + 1, iy + 1);    
pad_k = pad(kp);
px = (-(Nx-1):(Nx-1)).' * dx;
py = (-(Ny-1):(Ny-1))   * dx;
Gpad = zeros(Lx, Ly);
Gpad(1:2*Nx-1, 1:2*Ny-1) = -G2D(kb, hypot(px, py), an);
Ghat = fft2(circshift(Gpad, [-(Nx-1), -(Ny-1)]));
clear Gpad px py
GS  = @(V) apply_G(V, Ghat, pad_k, pad_k, Lx, Ly);
GSH = @(V) conj(GS(conj(V)));                 % GS is symmetric
Gii = -G2D(kb, 0, an);                        % self term = diagonal of GS

% GD: one row per measurement, at its receiver params.rec_coord(c,:), as in BIM2D_TM and DBIM2D_TM
[ru, ~, ir] = unique(rec, 'rows');
GDu = -G2D(kb, hypot(ru(:,1) - x_nE(kp).', ru(:,2) - y_nE(kp).'), an);   % n_rec x nk
GD  = GDu(ir, :);                                                         % M x nk

%% transmitter receiver pairs (reciprocity mode by default)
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
    error('CSI2D_TM:src_idx', 'numel(E_s) = %d, size(rec_coord,1) = %d and numel(src_idx) = %d must be equal, with src_idx in 1..%d', ...
          M, size(rec, 1), numel(src_idx), n_src);
end
n_rec = size(GDu, 1);
lin_m = sub2ind([n_rec n_src], ir, src_idx);             % measurement c -> (receiver, transmitter)
GDW   = @(V) take(GDu * V, lin_m);                       % data of the contrast sources V: M x 1
GDH   = @(r) GDu' * sparse(ir, src_idx, r, n_rec, n_src); % adjoint of GDW: nk x n_src
eta_S = 1 / sum(abs(E_s).^2);

%% initial contrast sources and contrast
Ei  = E_inc(kp, :);
x0k = x_0(kp);
if ~isempty(W_0)
    W = W_0(kp, :) / scale;
elseif has_x0
    op  = @(v) v - GS(x0k .* v);
    pre = @(v) v ./ (1 - Gii*x0k);            % EBA preconditioner, as M1\v
    W = zeros(nk, n_src);
    for p = 1:n_src
        [Ep, fl, rr] = gmres(op, Ei(:,p), [], 1e-6, min(200, nk), pre, [], Ei(:,p));
        if fl ~= 0
            warning('CSI2D_TM:x0field', 'field of x_0, source %d: GMRES relres %.1e', p, rr);
        end
        W(:,p) = x0k .* Ep;
    end
else
    % backpropagation
    W = zeros(nk, n_src);
    for p = 1:n_src
        q   = (src_idx == p);                     % the measurements of transmitter p
        g   = GD(q,:)' * E_s(q);
        GDg = GD(q,:) * g;
        if norm(GDg) > 0                          % a transmitter with no measurements starts at zero
            W(:,p) = (norm(g)^2 / norm(GDg)^2) * g;
        end
    end
end
E = Ei + GS(W);
gamma = gamma_rel * mean(sum(abs(Ei).^2, 2));
if has_x0
    chi = x0k;
else
    chi = sum(W .* conj(E), 2) ./ (sum(abs(E).^2, 2) + gamma);
    chi = passive(chi, eb);
end

%% CSI / MR-CSI
rho = E_s - GDW(W);                           % data error
r   = chi .* E - W;                           % object error
v = [];  g_prev = [];                         % CG memory, contrast sources
d = [];  gc_prev = [];  gcp_prev = [];        % CG memory, contrast
F_cost = zeros(1,niter);  MSE = zeros(1,niter);  RRE = zeros(1,niter);
ref_f  = sum(abs(E_s));

tic
for iter = 1:niter
    eta_D = 1 / sum(sum(abs(chi .* Ei).^2));

    % 1. contrast sources
    g = -eta_S * GDH(rho) - eta_D * (r - GSH(conj(chi) .* r));
    if isempty(g_prev)
        v = -g;
    else
        beta = max(real(sum(conj(g(:)) .* (g(:) - g_prev(:)))) / sum(abs(g_prev(:)).^2), 0);
        v = -g + beta * v;
    end
    g_prev = g;
    GDv = GDW(v);
    GSv = GS(v);
    Lv  = v - chi .* GSv;                     % object-error operator applied to v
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
                                              d, gc_prev, gcp_prev, lin_k, Nx, Ny);
    else
        chi = sum(W .* conj(E), 2) ./ sum(abs(E).^2, 2);
    end

    % 4. passivity
    chi = passive(chi, eb);
    r = chi .* E - W;

    % after the update
    eta_D = 1 / sum(sum(abs(chi .* Ei).^2));
    F_cost(iter) = eta_S * sum(abs(rho(:)).^2) + eta_D * sum(abs(r(:)).^2);
    RRE(iter) = sum(abs(rho(:))) / ref_f;
    MSE(iter) = norm(chi - prev_chi) / norm(chi);
    if iter == 1 || mod(iter, n_print) == 0 || iter == niter
        fprintf('iteration %d | RRE %.5g | MSE %.5g | max|chi| %.3f\n', ...
                iter, RRE(iter), MSE(iter), max(abs(chi)));
    end
end
if mr, name = 'MR-CSI'; else, name = 'CSI'; end
fprintf('%s done in %.1f s\n', name, toc);

chi_full = zeros(N,1);
chi_full(kp) = chi;
contrast = [chi_full, chi_full - x_0];

W_full = zeros(N, n_src);
W_full(kp,:) = W;
E_full = E_inc + apply_G(W, Ghat, pad_k, pad, Lx, Ly);   % total fields on all pixels
Es_k = GDW(W);

fields_out.W       = scale * W_full;
fields_out.E_o_new = scale * E_full(:, src_idx);
fields_out.E_s_new = scale * Es_k;
params_out.F     = F_cost;
params_out.MSE   = MSE;
params_out.RRE   = RRE;      % data error of W (not of chi)
params_out.gamma = gamma;
end


%% ======================================================================
function [chi, d, g_prev, gp_prev] = mr_step(chi, W, E, rho, eta_S, eta_D, ...
                                             d, g_prev, gp_prev, lin_k, Nx, Ny)
% one preconditioned Polak-Ribiere step on F(chi) = F_CSI(chi)*F_MR(chi),
% F_MR normalized so that F_MR(chi_{n-1}) = 1
nk  = numel(chi);
r   = chi .* E - W;
F_D = eta_D * sum(abs(r(:)).^2);
F_C = eta_S * sum(abs(rho(:)).^2) + F_D;

[Dx, Dy] = grad2(chi, lin_k, Nx, Ny);
delta2 = F_D;                                 % steering parameter (differences in pixels)
b2 = zeros(Nx, Ny);
b2(lin_k) = 1 ./ (nk * (abs(Dx(lin_k)).^2 + abs(Dy(lin_k)).^2 + delta2));

gD = eta_D * sum(conj(E) .* r, 2);
gR = div2(b2 .* Dx, b2 .* Dy, lin_k);         % D'*(b^2 .* D*chi)
g  = gD + F_C * gR;
gp = g ./ sum(abs(E).^2, 2);                  % preconditioned gradient
if isempty(g_prev)
    d = -gp;
else
    beta = max(real(sum(conj(g) .* (gp - gp_prev))) / real(sum(conj(g_prev) .* gp_prev)), 0);
    d = -gp + beta * d;
end
g_prev = g;  gp_prev = gp;

% exact line search: F(a) = (a0 + a1*a + a2*a^2)*(c0 + c1*a + c2*a^2)
dE = d .* E;
a0 = F_C;
a1 = 2 * eta_D * real(sum(conj(dE(:)) .* r(:)));
a2 = eta_D * sum(abs(dE(:)).^2);
[Ddx, Ddy] = grad2(d, lin_k, Nx, Ny);
c0 = 1;
c1 = 2 * real(sum(sum(b2 .* (conj(Dx) .* Ddx + conj(Dy) .* Ddy))));
c2 = sum(sum(b2 .* (abs(Ddx).^2 + abs(Ddy).^2)));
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
function [Dx, Dy] = grad2(u, lin_k, Nx, Ny)
% forward differences on the image grid; u is given on the support, zero elsewhere
U = zeros(Nx, Ny);
U(lin_k) = u;
Dx = [U(2:end,:) - U(1:end-1,:); zeros(1, Ny)];
Dy = [U(:,2:end) - U(:,1:end-1), zeros(Nx, 1)];
end


function u = div2(Px, Py, lin_k)
% adjoint of grad2, returned on the support
Nx = size(Px, 1);  Ny = size(Px, 2);
U = [zeros(1, Ny); Px(1:end-1,:)] - [Px(1:end-1,:); zeros(1, Ny)] ...
  + [zeros(Nx, 1), Py(:,1:end-1)] - [Py(:,1:end-1), zeros(Nx, 1)];
u = U(lin_k);
end


%% ======================================================================
function W_out = apply_G(V, Ghat, pad_in, pad_out, Lx, Ly)
% GS*V by circular convolution: V on the pixels pad_in, result on pad_out
nc = size(V, 2);
Vp = zeros(Lx*Ly, nc);
Vp(pad_in, :) = V;
Sp = ifft2(Ghat .* fft2(reshape(Vp, Lx, Ly, nc)));
Sp = reshape(Sp, Lx*Ly, nc);
W_out = Sp(pad_out, :);
end


function y = take(A, idx)
% the entries idx of A, as a column
y = A(idx);
y = y(:);
end


function chi = passive(chi, eb)
ep  = eb*(1 + chi);
ep  = complex(real(ep), min(imag(ep), 0));
chi = ep/eb - 1;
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