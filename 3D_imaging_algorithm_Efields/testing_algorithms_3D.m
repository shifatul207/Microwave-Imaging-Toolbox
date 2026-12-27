clc
clear, close all

%% load the dataset
foldername= fullfile('synthetic_datasets_3D', 'shepplogan_3D_nsrc60'); % one .mat file per frequency
datatag= 'SNR60dB_polxyz';   % which dataset in the folder: the end of its file names (SNR, dipole direction)
files= dir(fullfile(foldername, ['MW_shepplogan3D_f*MHz_' datatag '.mat']));   % the summary file does not match

f_MHz= cellfun(@(s) sscanf(s, 'MW_shepplogan3D_f%dMHz'), {files.name});
[f_MHz, order]= sort(f_MHz);  files= files(order);
n_freq= numel(files);
f_array= f_MHz*1e6;
load_freq= @(k) load(fullfile(foldername, files(k).name), 'params', 'fields', 'contrast_true');   % one frequency at a time
load(fullfile(foldername, files(1).name), 'ant');   % antenna positions ant.ant_coord, the same at every frequency

active_Rx_file= ['active_Rx_nsrc' num2str(size(ant.ant_coord,1)) '.txt'];

%% define the frequency of operation (single) / the maximum hopping frequency

f_idx_max= 10; %________________________________ minimum 1 maximum n_freq (16), dafault 8

S= load_freq(f_idx_max);
chi_true= S.contrast_true(:);

%% visualization options
ix= []; %_________________________________________________________y-z plane at x index ix (1..Nx), [] for the centre
iy= []; %_________________________________________________________x-z plane at y index iy (1..Ny), [] for the centre
iz= []; %_________________________________________________________x-y plane at z index iz (1..Nz), [] for the centre
make_gif= true; %_________________________________________________also save a GIF of all x-y slices along z

%% load the parameters from the dataset
params= S.params;   % grid (Nx, Ny, Nz), masking, geometry (geom.x/y/z/an); f and eb are set per frequency below
clear S

use_active_Rx= true; %_________________________
% true: the active receivers of each transmitter are read from active_Rx_file (written by define_active_Rx3D.m), false: reciprocity, all pairs
if use_active_Rx
    [params.rec_coord, params.src_idx, data_idx]= get_rec_coord(ant.ant_coord, active_Rx_file);
else
    [params.rec_coord, params.src_idx, data_idx]= get_rec_coord(ant.ant_coord); % Get the receiver coordinates
end

%% Choice for algorithms
alg_idx= 3; %___________________________________choose the algorithm from the list below, default 2: DBIM

alg_list= {'BIM'; %1
            'DBIM'; %2
             'VBIM'; %3
                'CSI'; %4
                 'MRCSI' %5
                 };

alg = alg_list{alg_idx};

%% choice of modes, single, multiple of groups
singlefreq= true; %______________________________________________ for single freqeuncy algorithms, default only singlefrequency
hopping=true; %________________________________________________ for single frequency hopping
group= false; %_____________________________________________________for grouped frequecny hopping

%% loading params for imaging algorithms, set params_BIM and params_CSI separately
params_BIM=params;
params_CSI=params;

% __________________________________If BIM/ D/VBIM chosen, tune these_____
params_BIM.niter=10;
params_BIM.gamma_rel= 1e-2; % this needs to be set properly depending on the algorithm and the setup
params_BIM.forward= 'gmres'; % gmres | ns
params_BIM.eba= true;
params_BIM.n_green= 5;  % for VBIM only
params_BIM.state_niter_max=1;
params_BIM.state_tol= 1e-4;

% __________________________________If CSI or MRCSI is chosen, tune these__
params_CSI.niter=500;
params_CSI.gamma_rel= 1e-4; % this needs to be set properly depending on the algorithm and the setup
params_CSI.mr= strcmp(alg, 'MRCSI');   % true -> MR-CSI, false -> CSI

%% the settings for the chosen algorithm
if alg_idx<4
    params_alg= params_BIM;
else
    params_alg= params_CSI;
end

%% 01: apply single frequency algorithm
if singlefreq
    f_idx= f_idx_max;
    S= load_freq(f_idx);

    params_run= params_alg;
    params_run.f= S.params.f;
    params_run.eb= S.params.eb;

    fields_run= struct();
    fields_run.E_ref_o= S.fields.E_ref_o;
    fields_run.E_s= select_pairs(S.fields.E_s, data_idx);   % the measured fields of the chosen pairs
    clear S

    fields_run.x_0= [];     % start from zero contrast
    [contrast, fields_out, params_out] = imaging_singefreq(alg, params_run, fields_run);
    contrast_alg= contrast(:,1);
    plot_contrast(alg, chi_true,contrast_alg,params_run, ix, iy, iz);
    if make_gif, gif_zslices(alg, chi_true,contrast_alg,params_run); end
end

%% 02: frequency hopping with single frequencies, from f_array(1) up to f_array(f_idx_max)
if hopping
    x_0= zeros(params.Nx*params.Ny*params.Nz,1);
    for f_idx= 1:f_idx_max
        S= load_freq(f_idx);

        params_run= params_alg;
        params_run.f= S.params.f;
        params_run.eb= S.params.eb;

        fields_run= struct();
        fields_run.E_ref_o= S.fields.E_ref_o;
        fields_run.E_s= select_pairs(S.fields.E_s, data_idx);   % the measured fields of the chosen pairs
        clear S
        fields_run.x_0= x_0;    % the previous frequency's contrast is the starting contrast

        disp(['frequency hopping: f= ' num2str(params_run.f/1e6) ' MHz'])
        [contrast, fields_out, params_out] = imaging_singefreq(alg, params_run, fields_run);
        x_0= contrast(:,1);
    end
    contrast_alg= x_0;
    plot_contrast([alg ' hopping'], chi_true,contrast_alg,params_run, ix, iy, iz);
    if make_gif, gif_zslices([alg ' hopping'], chi_true,contrast_alg,params_run); end
end

%% 03: grouped frequency hopping, groups of group_size frequencies up to f_array(f_idx_max)
if group
    hop_step= 1;      % how far the lowest frequency moves up between groups
    group_size= 2;    % frequencies inverted together in each group

    starts= 1:hop_step:f_idx_max-group_size+1;
    x_0= zeros(params.Nx*params.Ny*params.Nz,1);
    for g= 1:numel(starts)
        idx= starts(g):starts(g)+group_size-1;
        params_run= params_alg;
        params_run.f= zeros(1,group_size);
        params_run.eb= zeros(1,group_size);

        fields_run= struct();
        fields_run.E_ref_o= cell(1,group_size);
        fields_run.E_s= cell(1,group_size);
        for kk= 1:group_size
            S= load_freq(idx(kk));
            params_run.f(kk)= S.params.f;
            params_run.eb(kk)= S.params.eb;
            fields_run.E_ref_o{kk}= S.fields.E_ref_o;
            fields_run.E_s{kk}= select_pairs(S.fields.E_s, data_idx);
        end
        clear S
        fields_run.x_0= x_0;    % the previous group's contrast is the starting contrast

        disp(['grouped frequency hopping: f= ' num2str(params_run.f/1e6) ' MHz'])
        [contrast, fields_out, params_out] = imaging_grouped(alg, params_run, fields_run);
        x_0= contrast(:,1);
    end
    contrast_alg= x_0;
    plot_contrast([alg ' grouped'], chi_true,contrast_alg,params_run, ix, iy, iz);
    if make_gif, gif_zslices([alg ' grouped'], chi_true,contrast_alg,params_run); end
end

%% _____________functions_______________
function [rec_coords, src_idx, data_idx]= get_rec_coord(ant_coord, active_Rx_file)
%getting the receiver coordinates of each measurement, its transmitter (src_idx) and
%its pair in the stored data (data_idx). The datasets store the field vector [Ex; Ey; Ez]
%of each pair i < j, transmitter i (the outer loop) and receiver j. The vector field is not
%reciprocal component by component, so a listed pair (j,i) is used as the stored (i,j):
%transmitter i, receiver j; if both are active only the first listed is used.
%default: reciprocity, transmitter i with receivers j > i (every stored pair)
%with active_Rx_file (written by define_active_Rx3D.m): row i lists the active receivers
%of transmitter i
n_src=size(ant_coord,1);
pair_col= zeros(n_src);                 % stored pair of (i,j)
c= 0;
for i= 1:n_src-1
    for j= i+1:n_src
        c= c+1;  pair_col(i,j)= c;  pair_col(j,i)= c;
    end
end

active_Rx= cell(n_src,1);
if nargin < 2 || isempty(active_Rx_file)
    for idx= 1: n_src-1
        active_Rx{idx}= idx+1:n_src;
    end
else
    fid= fopen(active_Rx_file, 'r');
    if fid < 0
        error('cannot open %s: run define_active_Rx3D.m first', active_Rx_file);
    end
    rows= {};
    line= fgetl(fid);
    while ischar(line)
        if ~strncmp(strtrim(line), '%', 1)          % lines starting with % are comments
            rows{end+1,1}= sscanf(line, '%d').';
        end
        line= fgetl(fid);
    end
    fclose(fid);
    if numel(rows) ~= n_src
        error('%s has %d rows of receivers, expected one per transmitter (%d)', active_Rx_file, numel(rows), n_src);
    end
    for idx= 1: n_src
        r= rows{idx};
        if any(r < 1 | r > n_src) || any(r == idx) || numel(unique(r)) < numel(r)
            error('row %d of %s: the receivers must be different antennas 1..%d, other than %d', idx, active_Rx_file, n_src, idx);
        end
        active_Rx{idx}= r;
    end
end

src_idx= [];  rec_idx= [];
for idx= 1: n_src
    src_idx= [src_idx; idx*ones(numel(active_Rx{idx}),1)];
    rec_idx= [rec_idx; active_Rx{idx}(:)];
end
data_idx= pair_col(sub2ind([n_src n_src], src_idx, rec_idx));
[~, first]= unique(data_idx, 'first');   % (i,j) and (j,i) are the same measurement: keep the first listed
keep= sort(first);
data_idx= data_idx(keep);
i_tx= min(src_idx(keep), rec_idx(keep));  j_rx= max(src_idx(keep), rec_idx(keep));   % as stored: i < j
src_idx= i_tx;
rec_coords= ant_coord(j_rx,:);
end

function E_s= select_pairs(E_s_all, data_idx)
%the measured field vectors [Ex; Ey; Ez] of the chosen pairs, from the 3M values of all
%stored pairs [Ex(1..M); Ey(1..M); Ez(1..M)]
M_all= numel(E_s_all)/3;
E_s= E_s_all([data_idx; data_idx + M_all; data_idx + 2*M_all]);
end

function [contrast_alg, fields_out, params_out] = imaging_singefreq(alg, params, fields)
fn= struct('BIM','BIM3D', 'DBIM','DBIM3D', 'VBIM','VBIM3D', 'CSI','CSI3D', 'MRCSI','CSI3D');
if ~exist(fn.(alg), 'file')
    error('%s.m is not available yet; choose another algorithm', fn.(alg))
end
switch alg
    case 'BIM'
        [contrast, fields_out, params_out] = BIM3D(params, fields); %3D vector BIM algorithm
    case 'DBIM'
        [contrast, fields_out, params_out] = DBIM3D(params, fields); %3D vector DBIM algorithm
    case 'VBIM'
        [contrast, fields_out, params_out] = VBIM3D(params, fields); %3D vector VBIM algorithm
    case {'CSI', 'MRCSI'}
        [contrast, fields_out, params_out] = CSI3D(params, fields); %3D vector CSI / MR-CSI algorithm
end
contrast_alg= contrast(:,1);
end

function [contrast_alg, fields_out, params_out] = imaging_grouped(alg, params, fields)
if strcmp(alg, 'BIM')
    error('For grouped hopping choose DBIM, VBIM, CSI or MRCSI')
end
switch alg
    case 'DBIM'
        [contrast, fields_out, params_out] = DBIM3D_grouped(params, fields); %3D grouped DBIM
    case 'VBIM'
        [contrast, fields_out, params_out] = VBIM3D_grouped(params, fields); %3D grouped VBIM
    case {'CSI', 'MRCSI'}
        [contrast, fields_out, params_out] = CSI3D_grouped(params, fields); %3D grouped CSI / MR-CSI
end
contrast_alg= contrast(:,1);
end


function plot_contrast(alg, chi_true,contrast_alg, params, ix, iy, iz)
% x-y, y-z and x-z planes through voxel (ix, iy, iz), stacked as in the paper; true contrast and
% reconstruction side by side. An empty index means the centre of the grid.
Nx= params.Nx;  Ny= params.Ny;  Nz= params.Nz;
x= unique(params.geom.x);  y= unique(params.geom.y);  z= unique(params.geom.z);
ic= round([Nx Ny Nz]/2);
idx= {ix, iy, iz};  Nmax= [Nx Ny Nz];  name= 'xyz';
for d= 1:3
    if ~isempty(idx{d})
        if idx{d} < 1 || idx{d} > Nmax(d) || idx{d} ~= round(idx{d})
            error('i%s must be an integer from 1 to %d (or [] for the centre).', name(d), Nmax(d));
        end
        ic(d)= idx{d};
    end
end
chi_true= real(reshape(chi_true, Nx, Ny, Nz));
cl= [min(chi_true(:)) max(chi_true(:))];
contrast_alg= smooth3(real(reshape(contrast_alg, Nx, Ny, Nz)), 'gaussian', 3);
fs=10;
f_MHz= params.f(end)/1e6;
show_planes_stacked({chi_true, contrast_alg}, {sprintf('True @%g MHz', f_MHz), sprintf('%s @%g MHz', alg, f_MHz)}, ...
                    x, y, z, ic, cl, fs, sprintf('%s, Re(chi) @f = %g MHz', alg, f_MHz));
end

function gif_zslices(alg, chi_true,contrast_alg, params)
% all x-y slices along z, true contrast and reconstruction side by side, one GIF frame per slice,
% saved in the current folder as <alg>_f<MHz>MHz_zslices.gif
Nx= params.Nx;  Ny= params.Ny;  Nz= params.Nz;
x= unique(params.geom.x);  y= unique(params.geom.y);  z= unique(params.geom.z);
chi_true= real(reshape(chi_true, Nx, Ny, Nz));
cl= [min(chi_true(:)) max(chi_true(:))];
contrast_alg= smooth3(real(reshape(contrast_alg, Nx, Ny, Nz)), 'gaussian', 3);
fs=10;
f_MHz= params.f(end)/1e6;
gifname= sprintf('%s_f%gMHz_zslices.gif', strrep(alg, ' ', '_'), f_MHz);
delay= 0.2;                                           % seconds per frame

fig= figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 760 360], 'Name', gifname);
set(fig, 'Colormap', jet(256))
ax= [subplot(1,2,1), subplot(1,2,2)];
C= {chi_true, contrast_alg};  lab= {'True', alg};
h= gobjects(1,2);  t= gobjects(1,2);
for k= 1:2
    h(k)= imagesc(ax(k), x, y, C{k}(:,:,1).');
    axis(ax(k), 'xy');  axis(ax(k), 'image');  caxis(ax(k), cl);
    xlabel(ax(k), 'x (m)');  ylabel(ax(k), 'y (m)');
    t(k)= title(ax(k), '');
    set(ax(k), 'FontSize', fs);
    colorbar(ax(k));
end
for iz= 1:Nz
    for k= 1:2
        set(h(k), 'CData', C{k}(:,:,iz).');
        set(t(k), 'String', sprintf('%s @%g MHz\nz = %.3g m (iz = %d)', lab{k}, f_MHz, z(iz), iz));
    end
    drawnow
    im= frame2im(getframe(fig));
    if iz == 1
        [A, map]= rgb2ind(im, 256, 'nodither');       % one colour table for all frames
        imwrite(A, map, gifname, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
    else
        A= rgb2ind(im, map, 'nodither');
        imwrite(A, map, gifname, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
    end
end
fprintf('GIF of the %d x-y slices saved to %s\n', Nz, fullfile(pwd, gifname));
end

function show_planes_stacked(Cs, names, x, y, z, ic, cl, fs, figname)
% x-y, y-z and x-z planes through voxel ic = [ix iy iz], stacked top to bottom at their true aspect ratio,
% one column per image in Cs, labelled names{k}, each column with a colorbar over the range cl
d  = [x(2)-x(1), y(2)-y(1), z(2)-z(1)];
L  = [x(end)-x(1), y(end)-y(1), z(end)-z(1)] + d;     % extents, voxel edges included
w  = 220;                                             % axes width (pixels)
h  = w*[L(2)/L(1), L(3)/L(2), L(3)/L(1)];             % heights of the x-y, y-z, x-z axes
ml = 60;  mb = 42;  gap = 58;  mt = 28;  cw = 95;     % left, bottom, between rows, top, colorbar room
y0 = mb + [h(3) + h(2) + 2*gap, h(3) + gap, 0];       % bottoms of the x-y, y-z, x-z axes
W  = numel(Cs)*(ml + w + cw);  H = y0(1) + h(1) + mt;
fig = figure('Color', 'w', 'Units', 'pixels', 'Name', figname);
fig.Position = [60 60 W H];
colormap(fig, jet)
lab = {'x (m)', 'y (m)'; 'y (m)', 'z (m)'; 'x (m)', 'z (m)'};
hs  = gobjects(0);
for k = 1:numel(Cs)
    C  = Cs{k};
    x0 = (k-1)*(ml + w + cw) + ml;
    P  = {C(:,:,ic(3)).', squeeze(C(ic(1),:,:)).', squeeze(C(:,ic(2),:)).'};
    ttl = {sprintf('x-y plane, z = %.3g m', z(ic(3))), sprintf('y-z plane, x = %.3g m', x(ic(1))), ...
           sprintf('x-z plane, y = %.3g m', y(ic(2)))};
    hc = {x, y, x};  vc = {y, z, z};
    ax = gobjects(1,3);
    for r = 1:3
        ax(r) = axes(fig, 'Units', 'pixels', 'Position', [x0 y0(r) w h(r)]);
        imagesc(ax(r), hc{r}, vc{r}, P{r});
        axis(ax(r), 'xy');  axis(ax(r), 'image');  caxis(ax(r), cl);
        title(ax(r), ttl{r});  xlabel(ax(r), lab{r,1});  ylabel(ax(r), lab{r,2});
        set(ax(r), 'FontSize', fs, 'Layer', 'top');
    end
    text(ax(1), 0, 1, names{k}, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', fs+1, ...
         'BackgroundColor', 'w', 'Margin', 1);
    cb = colorbar(ax(1));
    ax(1).Position = [x0 y0(1) w h(1)];               % keep the axes where they were
    cb.Units = 'pixels';
    cb.Position = [x0 + w + 12, mb, 14, y0(1) + h(1) - mb];   % one colorbar over all three planes
    cb.FontSize = fs;
    hs = [hs, ax, cb];
end
set(hs, 'Units', 'normalized')                         % the layout scales if the window is resized
end