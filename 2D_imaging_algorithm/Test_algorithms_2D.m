clc
clear, close all

%% load the dataset
foldername= 'synthetic_datasets_2D\Shepplogan_32_SNR100'; % high fidelity images, but there are two other folders
% foldername= 'synthetic_datasets_2D\Shepplogan_12_SNR40';
% foldername= 'synthetic_datasets_2D\Shepplogan_16_SNR40';
filename= 'MW_CS_shepplogan.mat';
load([foldername '\' filename]);   

%% define the frequency of operation (single) / the maximum hopping frequency

f_array_idx_max= 16; %________________________________ minimum 1 maximum 16, dafault 8

chi_true= reshape(contrast_true(f_array_idx_max,:,:), [], 1);

%% load the frequencies and the parameters from the dataset
params.rec_coord= get_rec_coord(params.ant_coord); % Get the receiver coordinates
Ez_m_all= Ez_m;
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
singlefreq= false; %_____________________________________________ for single freqeuncy algorithms, default only singlefrequency
hopping= true; %_________________________________________________ for single frequency hopping
group= false; %_____________________________________________________for grouped frequecny hopping

%% loading params for imaging algorithms, set params_BIM and params_CSI separately
params_BIM=params;
params_CSI=params;

% __________________________________If BIM/ D/VBIM chosen, tune these_____
params_BIM.niter=15;
params_BIM.gamma_rel= 1e-3; % this needs to be set properly depending on the algorithm and the setup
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
    f_idx= f_array_idx_max;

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
    for f_idx= 1:f_array_idx_max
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

%% 03: grouped frequency hopping, groups of group_size frequencies up to f_array(f_array_idx_max)
if group
    hop_step= 1;      % how far the lowest frequency moves up between groups
    group_size= 2;    % frequencies inverted together in each group

    starts= 1:hop_step:f_array_idx_max-group_size+1;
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
function rec_coords= get_rec_coord(ant_coord)
%getting the receiver coordinates based on the reciprocity principle, also
%assumes multiillumination across all the examples
n_src=size(ant_coord,1);
rec_coords=[];
for idx= 1: n_src-1
    rec_coords= [rec_coords; ant_coord(idx+1:end,:)];
end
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
