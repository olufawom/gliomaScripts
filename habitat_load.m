function [WT_time,CE_time,Edema_time, inv_CE_time, inv_WT_time,inverse_edema_time,nontumor_time] = habitat_load(subID)
%% Get Tumor Habitats
%Data already in 147456 space /mnt/leuthardte/Active/Patrick/BOLDDATA/tumors/data
% time_series_path2 = (['Z:/Active/Patrick/BOLDDATA/tumors/data/' RT_ID '_MR_Pre_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7_lpss.mat']); 
addpath 'C:\Users\Michael\OneDrive - Washington University in St. Louis\Research\GBM Database\Scripts'
% subID = 'I3CR0023'
% subID = 'I3CR1124';
% RT_ID = 'RT086';

%% Read Timeseriess 
time_series_path = (['Z:/Active/Patrick/BOLDDATA/tumors/data/' subID '_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7_lpss.mat']); 
% time_series_path = (['Z:/Active/Mike/bold_frames_filt/frames_fillt_new/bold_frames_filt/' subID '_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7_lpss.mat']); 
if isfile(time_series_path)
    disp('Loading Bold Frames')
    time_series = load(time_series_path);
% elseif isfile(time_series_path2)
%     disp('Loading Bold Frames ')
%     time_series = load(time_series_path2); 
else 
    disp('No Bold Frames Found')
end 
%% Read and manipulate Tumor Mask
seg_WT_path = (['Z:\Active\Mike\tumor_seg\' subID '\seg_WT_111_ants_WTM.nii']);
if isfile(seg_WT_path)
    disp('Processing WT Segmentation')
    WT_volume = niftiread(seg_WT_path);
    WT_volume = imresize3(WT_volume,[48 64 48]);
else 
    disp('NO WT Mask Found')
end 

% Read and Manipulate Contrast + Necrosis Mask 
seg_CE_path = (['Z:\Active\Mike\tumor_seg\' subID '\seg_CE_111_ants_WTM.nii']);
if isfile(seg_CE_path)
    disp('Processing CE Segmentation')
    CE_volume = niftiread(seg_CE_path);
    CE_volume = imresize3(CE_volume,[48 64 48]);
else 
    disp('NO Contrast Mask Found')
end 


%% Logical arrays for tumor and non-tumor masks and extract their Time Series
WT_array = WT_volume(:);
CE_array = CE_volume(:);
Edema_array = WT_array - CE_array(); 

WT_time = time_series.img(WT_array>=1,:);
CE_time = time_series.img(CE_array>=1,:);
Edema_time = time_series.img(Edema_array>=1,:);

nontumor_time = time_series.img(WT_array==0,:);

% Mirror Tumor Segments 
inv_WT = fliplr(WT_volume); 
inv_CE = fliplr(CE_volume);
inv_WT_array = inv_WT(:);
inv_CE_array = inv_CE(:);
inv_edema_array = inv_WT_array - inv_CE_array; 

% Inv Tumor Time Series 
inv_WT_time = time_series.img(inv_WT_array>1,:);
inv_CE_time = time_series.img(inv_CE_array>1,:);
inverse_edema_time = time_series.img(inv_edema_array>1,:);
