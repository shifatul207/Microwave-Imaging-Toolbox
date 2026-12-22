clc
clear, close all

%% load the dataset
f_array_idx_max= 16; % the working frequency for single freuqency algorithm

foldername= 'synthetic_datasets_2D\Shepplogan_32_SNR100'; % high fidelity images, but there are two other folders 
% foldername= 'synthetic_datasets_2D\Shepplogan_12_SNR40'; 
% foldername= 'synthetic_datasets_2D\Shepplogan_16_SNR40'; 
filename= 'MW_CS_shepplogan.mat';

load([foldername '\' filename]);

%% load the frequencies and the parameters
n_freq= length(params.f_array);
params_all= params;
N= params_all.N; x= unique(params_all.x_nE);
fields_all= fields;
Ez_m_all= Ez_m;
f_array= params_all.f_array;
params.rec_coord= get_rec_coord(params.ant_coord); % Get the receiver coordinates

% for the BIM variants, comment lines 30-32
params.niter=10;
params.gamma_rel= 1e-3; %% this needs to be set properly depending on the algorithm and the setup
params.forward= 'ns';
params.eba= true;
params.n_green= 5; 
params.state_niter_max=1;

% for the CSI variants, comment lines 22-27
params.niter=500;
params.gamma_rel= 1e-8; %% this needs to be set properly depending on the algorithm and the setup
params.mr= true;

%% 01: apply single frequency algorithm, comment out the whole blocks for 02, 03
f_idx= f_array_idx_max;
params.f= f_array(f_idx);
params.eb= squeeze(params_all.epsc_b(f_idx));
fields.E_ref_o= squeeze(fields_all.E_ref_o(f_idx,:,:));
fields.E_s= Ez_m_all(f_idx,:);
fields.x_0= [];     % start from zero contrast (clears any x_0 left by the hopping section)


%__________Please choose any of the four (BIM or CSI variants) by
% uncommenting
% [contrast, fields_out1, params_out1] = BIM2D_TM(params, fields); %TM 2D BIM algorithm
% [contrast, fields_out1, params_out1] = DBIM2D_TM(params, fields); %TM 2D BIM algorithm
% [contrast, fields_out1, params_out1] = VBIM2D_TM(params, fields); %TM 2D BIM algorithm


% [contrast, fields_out1, params_out1] =  CSI2D_TM(params, fields); %TM 2D CSI algorithm


%% 02: Apply Frequency hopping, comment out the whole blocks for 01, 03

x_0= zeros(params.N^2,1);
for f_idx= 1:f_array_idx_max
    params.f= f_array(f_idx);
    disp(['frequency hopping: f= ' num2str(params.f/1e6) 'MHz'])
    params.eb= squeeze(params_all.epsc_b(f_idx));
    fields.E_ref_o= squeeze(fields_all.E_ref_o(f_idx,:,:));
    fields.E_s= Ez_m_all(f_idx,:);
    % single frequency hopping: the previous frequency's contrast is the starting contrast
    fields.x_0= x_0;

    %__________Please choose any of the four (BIM or CSI variants) by
% uncommenting
    % [contrast, fields_out2, params_out2] = BIM2D_TM(params, fields); % Frequency hopping BIM
    % [contrast, fields_out2, params_out2] = DBIM2D_TM(params, fields); % Frequency hopping DBIM
    % [contrast, fields_out2, params_out2] = VBIM2D_TM(params, fields); % Frequency hopping DBIM
    [contrast, fields_out1, params_out1] =  CSI2D_TM(params, fields); %TM 2D CSI algorithm

    x_0= contrast(:,1);
end


%% 03 apply grouped frequency hopping, comment out the whole blocks for 01, 02

hopping= 1;                  % how far the lowest frequency moves up between groups
group= 2;                    % frequencies inverted together in each group

starts= 1:hopping:f_array_idx_max-group+1;
x_0= zeros(params.N^2,1);
for g= 1:numel(starts)
    idx= starts(g):starts(g)+group-1;
    params.f= f_array(idx);
    disp(['grouped frequency hopping: f= ' num2str(params.f/1e6) ' MHz'])
    params.eb= params_all.epsc_b(idx);
    Ez_ref_o= cell(1,group);  Ez_s= cell(1,group);
    for k= 1:group
        Ez_ref_o{k}= squeeze(fields_all.E_ref_o(idx(k),:,:));
        Ez_s{k}= Ez_m_all(idx(k),:);
    end
    fields.E_ref_o= Ez_ref_o;
    fields.E_s= Ez_s;
    fields.x_0= x_0;           % previous group's contrast is the starting contrast

        %__________Please choose any of the four (BIM or CSI variants) by
% uncommenting
    % [contrast, fields_out3, params_out3] = DBIM2D_TM_grouped(params, fields);
    % [contrast, fields_out3, params_out3] = VBIM2D_TM_grouped(params, fields);
    % [contrast, fields_out1, params_out1] =  CSI2D_TM_grouped(params, fields);

    x_0= contrast(:,1);
end

%% plotting
contrast_alg= contrast(:,1);
chi_true= reshape(contrast_true(f_array_idx_max,:,:), [], 1);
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
title(sprintf('Reconstructed Contrast\n@f = %g MHz', params.f(end)/1e6))
xlabel('x(m)'), ylabel('y(m)');
set(gca, 'fontsize', fs)
colormap jet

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
