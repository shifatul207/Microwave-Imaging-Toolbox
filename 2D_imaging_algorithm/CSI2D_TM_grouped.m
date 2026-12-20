function [contrast, fields_out, params_out] = CSI2D_TM_grouped(params, fields)

%   params.mr= true -> MR-CSI otherwise CSI
%   One contrast chi, shared by every frequency in params.f, and contrast sources W_k per
%   frequency. At each iteration:
%     1. At every frequency, update W_k by one Polak-Ribiere CG step, with exact line search, on
%          F = sum_k [ eta_S(k)*sum_p||f_kp - GD_k*W_kp||^2 + eta_D(k)*sum_p||chi.*E_kp - W_kp||^2 ],
%          E_kp = E_inc_kp + GS_k*W_kp   (the frequencies are independent in this step).
%     2. Update the total fields E_kp = E_inc_kp + GS_k*W_kp.
%     3. Update chi, from all frequencies together:
%          params.mr = false: chi = sum_k eta_D(k)*sum_p W_kp.*conj(E_kp) ./ sum_k eta_D(k)*sum_p |E_kp|^2  (CSI)
%          params.mr = true : one preconditioned CG step on F_CSI*F_MR,
%                             F_MR the weighted L2-norm total variation,
%                             with exact (quartic) line search      (MR-CSI)
%     4. Passivity (Im(eps) <= 0) at every frequency.
%   eta_S(k) = 1/sum|f_k|^2, eta_D(k) = 1/sum_p||chi.*E_inc_kp||^2 (chi of the previous
%   iteration), so every frequency counts equally whatever its field strength.
%   MR-CSI preconditioner: 1 ./ sum_k c_k*sum_p |E_kp|^2, c_k = eta_D(k)/sum_j eta_D(j).
%
%   params.f          1 x K frequencies [Hz]
%   params.eb         1 x K complex background permittivity, one per frequency
%   params.rec_coord  M x 2 receiver of each measurement (same for every frequency), as in
%                     CSI2D_TM: measurement c = transmitter i, receiver j > i, i in the outer loop
%   fields.E_ref_o    1 x K cell: incident field on the grid (N x n_src) at f(k)
%   fields.E_s        1 x K cell: measured scattered field (M values) at f(k)
%   fields.x_0        optional starting contrast (N x 1), e.g. the result of the previous group
%   fields.W_0        optional 1 x K cell of starting contrast sources (N x n_src)
%   For a single frequency, E_ref_o, E_s and W_0 may be passed without cells (= CSI2D_TM).


c0 = 3e8;

f         = params.f(:).';
eb        = params.eb(:).';
rec       = params.rec_coord;
niter     = params.niter;
gamma_rel = getfielddef(params, 'gamma_rel', 0);
mr        = getfielddef(params, 'mr', false);
n_print   = getfielddef(params, 'n_print', 50);
K = numel(f);
if numel(eb) ~= K
    error('CSI2D_TM_grouped: params.eb needs one value per frequency in params.f');
end

x_nE = params.x_nE(:);
y_nE = params.y_nE(:);
N    = numel(x_nE);
masking = getfielddef(params, 'masking', false(N,1));
masking = logical(masking(:));
kp   = find(~masking);
nk   = numel(kp);

E_ref = fields.E_ref_o;
E_s_in = fields.E_s;
if ~iscell(E_ref),  E_ref  = {E_ref};  end
if ~iscell(E_s_in), E_s_in = {E_s_in}; end
if numel(E_ref) ~= K || numel(E_s_in) ~= K
    error('CSI2D_TM_grouped: fields.E_ref_o and fields.E_s need one entry per frequency in params.f');
end
W_0 = getfielddef(fields, 'W_0', []);
if ~isempty(W_0) && ~iscell(W_0), W_0 = {W_0}; end
x_0 = getfielddef(fields, 'x_0', zeros(N,1));
x_0 = x_0(:);
if any(x_0(masking) ~= 0)
    warning('CSI2D_TM_grouped:x0mask', 'x_0 is nonzero on masked pixels; those pixels are set to zero.');
    x_0(masking) = 0;
end
has_x0 = any(x_0 ~= 0);
n_src  = size(E_ref{1}, 2);
M      = size(rec, 1);

%% grid (shared by the frequencies)
dx = abs(x_nE(2) - x_nE(1));
an = dx/sqrt(pi);

ix = round((x_nE - min(x_nE))/dx);
iy = round((y_nE - min(y_nE))/dx);
Nx = max(ix) + 1;
Ny = max(iy) + 1;
lin = sub2ind([Nx Ny], ix + 1, iy + 1);
lin_k = lin(kp);

Lx = good_fft_size(2*Nx - 1);
Ly = good_fft_size(2*Ny - 1);
pad   = sub2ind([Lx Ly], ix + 1, iy + 1);
pad_k = pad(kp);
px = (-(Nx-1):(Nx-1)).' * dx;
py = (-(Ny-1):(Ny-1))   * dx;

%% measurements: c = transmitter src_idx(c) (pairs i < j, i in the outer loop), receiver rec(c,:)
[ru, ~, ir] = unique(rec, 'rows');
n_rec = size(ru, 1);
src_idx = zeros(M,1);  c = 1;
for i = 1:n_src
    for j = i+1:n_src
        src_idx(c) = i;  c = c + 1;
    end
end
if c - 1 ~= M
    error('CSI2D_TM_grouped: size(rec_coord,1) = %d, expected n_src*(n_src-1)/2 = %d', M, c - 1);
end
lin_m = sub2ind([n_rec n_src], ir, src_idx);             % measurement c -> (receiver, transmitter)

%% per frequency: Green's operators and data
scale = zeros(1,K);  Gii = zeros(1,K);  eta_S = zeros(1,K);
Ghat = cell(1,K);  GDu = cell(1,K);  Ei = cell(1,K);  Es = cell(1,K);
for k = 1:K
    kb = 2*pi*f(k)*sqrt(eb(k))/c0;
    if size(E_ref{k}, 2) ~= n_src || numel(E_s_in{k}) ~= M
        error('CSI2D_TM_grouped: frequency %d: E_ref_o has %d sources and E_s %d values, expected %d and %d', ...
              k, size(E_ref{k}, 2), numel(E_s_in{k}), n_src, M);
    end
    scale(k) = max(abs(E_ref{k}(:)));
    Ei{k} = E_ref{k}(kp, :) / scale(k);
    Es{k} = E_s_in{k}(:) / scale(k);
    Gpad = zeros(Lx, Ly);
    Gpad(1:2*Nx-1, 1:2*Ny-1) = -G2D(kb, hypot(px, py), an);
    Ghat{k} = fft2(circshift(Gpad, [-(Nx-1), -(Ny-1)]));
    Gii(k)  = -G2D(kb, 0, an);                    % self term = diagonal of GS_k
    GDu{k}  = -G2D(kb, hypot(ru(:,1) - x_nE(kp).', ru(:,2) - y_nE(kp).'), an);   % n_rec x nk
    eta_S(k) = 1 / sum(abs(Es{k}).^2);
end
clear Gpad
GS  = @(k, V) apply_G(V, Ghat{k}, pad_k, pad_k, Lx, Ly);
GSH = @(k, V) conj(GS(k, conj(V)));               % GS is symmetric
GDW = @(k, V) take(GDu{k} * V, lin_m);            % data of the contrast sources V: M x 1
GDH = @(k, r) GDu{k}' * sparse(ir, src_idx, r, n_rec, n_src);   % adjoint of GDW: nk x n_src

%% initial contrast sources and contrast, per frequency
x0k = x_0(kp);
W = cell(1,K);  E = cell(1,K);
for k = 1:K
    if ~isempty(W_0)
        W{k} = W_0{k}(kp, :) / scale(k);
    elseif has_x0
        op  = @(v) v - GS(k, x0k .* v);
        pre = @(v) v ./ (1 - Gii(k)*x0k);         % EBA preconditioner, as M1\v
        W{k} = zeros(nk, n_src);
        for p = 1:n_src
            [Ep, fl, rr] = gmres(op, Ei{k}(:,p), [], 1e-6, min(200, nk), pre, [], Ei{k}(:,p));
            if fl ~= 0
                warning('CSI2D_TM_grouped:x0field', 'field of x_0, frequency %d, source %d: GMRES relres %.1e', k, p, rr);
            end
            W{k}(:,p) = x0k .* Ep;
        end
    else
        % backpropagation
        W{k} = zeros(nk, n_src);
        for p = 1:n_src
            q   = (src_idx == p);                 % the measurements of transmitter p
            GDq = GDu{k}(ir(q), :);
            g   = GDq' * Es{k}(q);
            GDg = GDq * g;
            if norm(GDg) > 0                      % a transmitter with no measurements starts at zero
                W{k}(:,p) = (norm(g)^2 / norm(GDg)^2) * g;
            end
        end
    end
    E{k} = Ei{k} + GS(k, W{k});
end
gamma = zeros(1,K);
for k = 1:K
    gamma(k) = gamma_rel * mean(sum(abs(Ei{k}).^2, 2));
end
if has_x0
    chi = x0k;
else
    num = zeros(nk,1);  den = zeros(nk,1);
    for k = 1:K
        ck  = 1 / sum(abs(Ei{k}(:)).^2);
        num = num + ck * sum(W{k} .* conj(E{k}), 2);
        den = den + ck * (sum(abs(E{k}).^2, 2) + gamma(k));
    end
    chi = num ./ den;
    chi = passive(chi, eb);
end

%% CSI / MR-CSI
rho = cell(1,K);  r = cell(1,K);
for k = 1:K
    rho{k} = Es{k} - GDW(k, W{k});                % data error
    r{k}   = chi .* E{k} - W{k};                  % object error
end
v = cell(1,K);  g_prev = cell(1,K);               % CG memory, contrast sources
d = [];  gc_prev = [];  gcp_prev = [];            % CG memory, contrast
F_cost = zeros(1,niter);  MSE = zeros(1,niter);  RRE = zeros(1,niter);  RRE_f = zeros(K,niter);
w_f   = sqrt(eta_S);                              % 1/||f_k||
ref_f = zeros(1,K);
for k = 1:K, ref_f(k) = sum(abs(Es{k})); end

tic
for iter = 1:niter
    eta_D = zeros(1,K);
    for k = 1:K, eta_D(k) = 1 / sum(sum(abs(chi .* Ei{k}).^2)); end

    for k = 1:K
        % 1. contrast sources
        g = -eta_S(k) * GDH(k, rho{k}) - eta_D(k) * (r{k} - GSH(k, conj(chi) .* r{k}));
        if isempty(g_prev{k})
            v{k} = -g;
        else
            beta = max(real(sum(conj(g(:)) .* (g(:) - g_prev{k}(:)))) / sum(abs(g_prev{k}(:)).^2), 0);
            v{k} = -g + beta * v{k};
        end
        g_prev{k} = g;
        GDv = GDW(k, v{k});
        GSv = GS(k, v{k});
        Lv  = v{k} - chi .* GSv;                  % object-error operator applied to v
        alpha = real(eta_S(k) * sum(conj(GDv(:)) .* rho{k}(:)) + eta_D(k) * sum(conj(Lv(:)) .* r{k}(:))) ...
              / (eta_S(k) * sum(abs(GDv(:)).^2) + eta_D(k) * sum(abs(Lv(:)).^2));
        W{k}   = W{k} + alpha * v{k};
        rho{k} = rho{k} - alpha * GDv;

        % 2. total fields
        E{k} = E{k} + alpha * GSv;
    end

    % 3. contrast
    prev_chi = chi;
    if mr
        [chi, d, gc_prev, gcp_prev] = mr_step(chi, W, E, rho, eta_S, eta_D, ...
                                              d, gc_prev, gcp_prev, lin_k, Nx, Ny);
    else
        num = zeros(nk,1);  den = zeros(nk,1);
        for k = 1:K
            num = num + eta_D(k) * sum(W{k} .* conj(E{k}), 2);
            den = den + eta_D(k) * sum(abs(E{k}).^2, 2);
        end
        chi = num ./ den;
    end

    % 4. passivity
    chi = passive(chi, eb);
    for k = 1:K, r{k} = chi .* E{k} - W{k}; end

    % after the update
    F_cost(iter) = 0;  err_w = 0;
    for k = 1:K
        eta_Dk = 1 / sum(sum(abs(chi .* Ei{k}).^2));
        F_cost(iter) = F_cost(iter) + eta_S(k) * sum(abs(rho{k}(:)).^2) + eta_Dk * sum(abs(r{k}(:)).^2);
        RRE_f(k,iter) = sum(abs(rho{k}(:))) / ref_f(k);
        err_w = err_w + w_f(k) * sum(abs(rho{k}(:)));
    end
    RRE(iter) = err_w / sum(w_f .* ref_f);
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

fields_out.W = cell(1,K);  fields_out.E_o_new = cell(1,K);  fields_out.E_s_new = cell(1,K);
for k = 1:K
    W_full = zeros(N, n_src);
    W_full(kp,:) = W{k};
    E_full = E_ref{k} / scale(k) + apply_G(W{k}, Ghat{k}, pad_k, pad, Lx, Ly);   % total fields on all pixels
    fields_out.W{k}       = scale(k) * W_full;
    fields_out.E_o_new{k} = scale(k) * E_full(:, src_idx);
    fields_out.E_s_new{k} = scale(k) * GDW(k, W{k});
end
params_out.f     = f;
params_out.F     = F_cost;
params_out.MSE   = MSE;
params_out.RRE   = RRE;      % data error of W (not of chi), all frequencies together
params_out.RRE_f = RRE_f;    % K x niter, per frequency
params_out.gamma = gamma;
end


%% ======================================================================
function [chi, d, g_prev, gp_prev] = mr_step(chi, W, E, rho, eta_S, eta_D, ...
                                             d, g_prev, gp_prev, lin_k, Nx, Ny)
% one preconditioned Polak-Ribiere step on F(chi) = F_CSI(chi)*F_MR(chi), all frequencies,
% F_MR normalized so that F_MR(chi_{n-1}) = 1
K   = numel(W);
nk  = numel(chi);
r   = cell(1,K);
F_D = 0;  F_S = 0;  gD = zeros(nk,1);  Pw = zeros(nk,1);
cw  = eta_D / sum(eta_D);                     % preconditioner weights, summing to 1
for k = 1:K
    r{k} = chi .* E{k} - W{k};
    F_D  = F_D + eta_D(k) * sum(abs(r{k}(:)).^2);
    F_S  = F_S + eta_S(k) * sum(abs(rho{k}(:)).^2);
    gD   = gD + eta_D(k) * sum(conj(E{k}) .* r{k}, 2);
    Pw   = Pw + cw(k) * sum(abs(E{k}).^2, 2);
end
F_C = F_S + F_D;

[Dx, Dy] = grad2(chi, lin_k, Nx, Ny);
delta2 = F_D;                                 % steering parameter (differences in pixels)
b2 = zeros(Nx, Ny);
b2(lin_k) = 1 ./ (nk * (abs(Dx(lin_k)).^2 + abs(Dy(lin_k)).^2 + delta2));

gR = div2(b2 .* Dx, b2 .* Dy, lin_k);         % D'*(b^2 .* D*chi)
g  = gD + F_C * gR;
gp = g ./ Pw;                                 % preconditioned gradient
if isempty(g_prev)
    d = -gp;
else
    beta = max(real(sum(conj(g) .* (gp - gp_prev))) / real(sum(conj(g_prev) .* gp_prev)), 0);
    d = -gp + beta * d;
end
g_prev = g;  gp_prev = gp;

% exact line search: F(a) = (a0 + a1*a + a2*a^2)*(c0 + c1*a + c2*a^2)
a0 = F_C;  a1 = 0;  a2 = 0;
for k = 1:K
    dE = d .* E{k};
    a1 = a1 + 2 * eta_D(k) * real(sum(conj(dE(:)) .* r{k}(:)));
    a2 = a2 + eta_D(k) * sum(abs(dE(:)).^2);
end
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
% imag(eps) <= 0 (e^{jwt}) at every frequency, eps = eb(k)*(1 + chi)
for k = 1:numel(eb)
    ep  = eb(k) * (1 + chi);
    ep  = complex(real(ep), min(imag(ep), 0));
    chi = ep / eb(k) - 1;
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