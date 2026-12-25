clc
clear, close all

%% load the dataset
nsrc= 32; % use nsrc= 32 for high fidelity images
foldername= ['Shepplogan_' num2str(nsrc)];
folderloc= ['synthetic_datasets_2D\' foldername] ; 
filename= 'MW_CS_shepplogan.mat';
load([folderloc '\' filename]);   

active_Rx_file= ['active_Rx_nsrc' num2str(nsrc) '.txt'];

%% define the frequency of operation (single) / the maximum hopping frequency
f_idx_max= 12; %________________________________ minimum 1 maximum 16, dafault 10
chi_true= reshape(contrast_true(f_idx_max,:,:), [], 1);

%% load the frequencies and the parameters from the dataset
use_active_Rx= false; %_________________________ 
% true: the active receivers of each transmitter are read from active_Rx_file, false: reciprocity, all pairs
if use_active_Rx
    [params.rec_coord, params.src_idx, data_idx]= get_rec_coord(params.ant_coord, active_Rx_file);
else
    [params.rec_coord, params.src_idx, data_idx]= get_rec_coord(params.ant_coord); % Get the receiver coordinates
end
Ez_m_all= Ez_m;
Ez_m= Ez_m_all(:, data_idx);   % the measured values of these pairs, one column per row of params.rec_coord
f_array= params.f_array;

%% Choice for algorithms
alg_idx= 3; %___________________________________choose the algorithm from the list below, default 3: VBIM

alg_list= {'BIM'; %1
            'DBIM'; %2
             'VBIM'; %3
                'CSI'; %4
                 'MRCSI' %5
                 };

alg = alg_list{alg_idx};

%% choice of modes, single, multiple of groups
singlefreq= true; %_____________________________________________ for single freqeuncy algorithms, default 
hopping= true; %_________________________________________________ for single frequency hopping
group= true; %_____________________________________________________ for grouped frequecny hopping

%% loading params for imaging algorithms, set params_BIM and params_CSI separately
params_BIM=params;
params_CSI=params;

% __________________________________If BIM/ D/VBIM chosen, tune these_____
params_BIM.niter=10;
params_BIM.gamma_rel= 1e-2; % this needs to be set properly depending on the algorithm and the setup
params_BIM.forward= 'ns'; % ns| gmres | lu
params_BIM.eba= true;
params_BIM.n_green= 5;  % for VBIM only
params_BIM.state_niter_max=1;

% __________________________________If CSI or MRCSI is chosen, tune these__
params_CSI.niter=500;
params_CSI.gamma_rel= 1e-8; % this needs to be set properly depending on the algorithm and the setup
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

    params_run= params_alg;
    params_run.f= params.f_array(f_idx);
    params_run.eb= squeeze(params.epsc_b(f_idx));

    fields_run= struct();
    fields_run.E_ref_o= squeeze(fields.E_ref_o(f_idx,:,:));
    fields_run.E_s= Ez_m(f_idx,:);

    fields_run.x_0= [];     % start from zero contrast
    [contrast, fields_out, params_out] = imaging_singefreq(alg, params_run, fields_run);
    contrast_alg= contrast(:,1);
    plot_contrast(alg, chi_true,contrast_alg,params_run);
end

%% 02: frequency hopping with single frequencies, from f_array(1) up to f_array(f_array_idx_max)
if hopping
    x_0= zeros(params.N^2,1);
    for f_idx= 1:f_idx_max
        params_run= params_alg;
        params_run.f= params.f_array(f_idx);
        params_run.eb= squeeze(params.epsc_b(f_idx));

        fields_run= struct();
        fields_run.E_ref_o= squeeze(fields.E_ref_o(f_idx,:,:));
        fields_run.E_s= Ez_m(f_idx,:);
        fields_run.x_0= x_0;    % the previous frequency's contrast is the starting contrast

        disp(['frequency hopping: f= ' num2str(params_run.f/1e6) ' MHz'])
        [contrast, fields_out, params_out] = imaging_singefreq(alg, params_run, fields_run);
        x_0= contrast(:,1);
    end
    contrast_alg= x_0;
    plot_contrast([alg ' hopping'], chi_true,contrast_alg,params_run);
end

%% 03: grouped frequency hopping, groups of group_size frequencies up to f_array(f_idx_max)
if group
    hop_step= 1;      % how far the lowest frequency moves up between groups
    group_size= 2;    % frequencies inverted together in each group

    starts= 1:hop_step:f_idx_max-group_size+1;
    x_0= zeros(params.N^2,1);
    for g= 1:numel(starts)
        idx= starts(g):starts(g)+group_size-1;
        params_run= params_alg;
        params_run.f= params.f_array(idx);
        params_run.eb= params.epsc_b(idx);

        fields_run= struct();
        fields_run.E_ref_o= cell(1,group_size);
        fields_run.E_s= cell(1,group_size);
        for kk= 1:group_size
            fields_run.E_ref_o{kk}= squeeze(fields.E_ref_o(idx(kk),:,:));
            fields_run.E_s{kk}= Ez_m(idx(kk),:);
        end
        fields_run.x_0= x_0;    % the previous group's contrast is the starting contrast

        disp(['grouped frequency hopping: f= ' num2str(params_run.f/1e6) ' MHz'])
        [contrast, fields_out, params_out] = imaging_grouped(alg, params_run, fields_run);
        x_0= contrast(:,1);
    end
    contrast_alg= x_0;
    plot_contrast([alg ' grouped'], chi_true,contrast_alg,params_run);
end

%% _____________functions_______________
function [rec_coords, src_idx, data_idx]= get_rec_coord(ant_coord, active_Rx_file)
%getting the receiver coordinates of each measurement, its transmitter (src_idx) and
%its column in the stored data (data_idx). The datasets store one value per pair i < j,
%i in the outer loop; a pair (j,i) takes the value of (i,j) by reciprocity, and if both
%are active only the first listed is used.
%default: reciprocity, transmitter i with receivers j > i (every stored pair), also
%assumes multiillumination across all the examples
%with active_Rx_file (written by define_active_Rx.m): row i lists the active receivers
%of transmitter i
n_src=size(ant_coord,1);
pair_col= zeros(n_src);                 % column of pair (i,j) in the stored data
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
        error('cannot open %s: run define_active_Rx.m first', active_Rx_file);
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
src_idx= src_idx(keep);  rec_idx= rec_idx(keep);  data_idx= data_idx(keep);
rec_coords= ant_coord(rec_idx,:);
end

function [contrast_alg, fields_out, params_out] = imaging_singefreq(alg, params, fields)
switch alg
    case 'BIM'
        [contrast, fields_out, params_out] = BIM2D_TM(params, fields); %TM 2D BIM algorithm
    case 'DBIM'
        [contrast, fields_out, params_out] = DBIM2D_TM(params, fields); %TM 2D DBIM algorithm
    case 'VBIM'
        [contrast, fields_out, params_out] = VBIM2D_TM(params, fields); %TM 2D VBIM algorithm
    case {'CSI', 'MRCSI'}
        [contrast, fields_out, params_out] = CSI2D_TM(params, fields); %TM 2D CSI / MR-CSI algorithm
end
contrast_alg= contrast(:,1);
end

function [contrast_alg, fields_out, params_out] = imaging_grouped(alg, params, fields)
switch alg
    case 'BIM'
        error('For grouped hopping choose DBIM, VBIM, CSI or MRCSI')
    case 'DBIM'
        [contrast, fields_out, params_out] = DBIM2D_TM_grouped(params, fields); %TM 2D grouped DBIM
    case 'VBIM'
        [contrast, fields_out, params_out] = VBIM2D_TM_grouped(params, fields); %TM 2D grouped VBIM
    case {'CSI', 'MRCSI'}
        [contrast, fields_out, params_out] = CSI2D_TM_grouped(params, fields); %TM 2D grouped CSI / MR-CSI
end
contrast_alg= contrast(:,1);
end


function plot_contrast(alg, chi_true,contrast_alg, params)
N= params.N;
x= unique(params.x_nE);
cl= [min(real(chi_true)) max(real(chi_true))];
contrast_alg= smoothdata2(real(reshape(contrast_alg, N, N)),'sgolay', 4);
fs=10;
figure;  set(gcf, 'Units', 'pixels', 'Position', [100 550 520 420])
subplot 121, imagesc(x, x,  real(reshape(chi_true, N, N))), axis xy equal tight, caxis(cl)
title(sprintf('True Contrast\n@f = %g MHz', params.f(end)/1e6))
xlabel('x(m)'), ylabel('y(m)');
set(gca, 'fontsize', fs)
colormap jet

subplot 122, imagesc(x, x,  real(reshape(contrast_alg, N, N))), axis xy equal tight, caxis(cl)
title(sprintf('%s\n@f = %g MHz', alg, params.f(end)/1e6))
xlabel('x(m)'), ylabel('y(m)');
set(gca, 'fontsize', fs)
colormap jet
end