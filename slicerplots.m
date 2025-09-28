data_folder = [fileparts(which('slicer')),'/examples/data/'];
% Also, close open figures, if any:
close all


slicer(2,mr_path),...
    'limits',[],[3.5 6],... % when a layer's limit is empty, limits will be adjusted automatically
    'minClusterSize',{0,50},....
    'output','example_1')

slicer({2},'output','example_1')


slicer({2,[data_folder,'spmT_0001.nii']},...
    'limits',{[],[3.5 6]},... % when a layer's limit is empty, limits will be adjusted automatically
    'minClusterSize',{0,50},....
    'output','example_1')

tumor_path = (['Z:\Active\Mike\']);

slicer({2,[tumor_path,'seg_WT.nii']},...
    'limits',{[],[3.5 6]},... % when a layer's limit is empty, limits will be adjusted automatically
    'minClusterSize',{0,50},....
    'output','example_1')
x = length(TemporalFullStupp.I3CrId);

for i = length(TemporalFullStupp.I3CrId)
    subID = TemporalFullStupp.I3CrId(i);
    subdir = (['Z:\Active\Mike\tumor_seg\' subID]);
    mkdir(subdir)
end 


