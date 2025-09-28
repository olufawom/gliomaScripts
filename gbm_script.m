% Get Files in Directory 
ts_dir = 'Z:\Active\Patrick\BOLDDATA\tumors\data'; 
d = dir([ts_dir, '\*.mat']);
n=length(d);
file_list = struct2cell(d);
file_list = file_list(1,:)';

mask_dir = 'Z:\Active\Mike\Completed_I3CR_tumseg';
e = dir([mask_dir, '\I3CR*']);
m = length(e);

% Get Subject_ids 
suffix1 = '_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7_lpss.mat';
suffix2 = '_MR_Pre_NC';
suffix3 = '_MR_Pre';
suffix4 = '_2';
suffix5 = '_Con';

sub_list = strrep(file_list, suffix1, ''); 
sub_list = strrep(sub_list, suffix2, ''); 
sub_list = strrep(sub_list, suffix3, ''); 
sub_list = strrep(sub_list, suffix4, ''); 
sub_list = strrep(sub_list, suffix5, ''); 

s = length(sub_list);
for c = 1:s 
    subID = sub_list;
end