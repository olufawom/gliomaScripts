function [rmdoselag]=computeLagsVgsig_mike(subID,thresh,scan)
% load([subID '_QC.mat'])
addpath /data/cn/data1/scripts/fcimage_analysis/fcimage_analysis_v2/
% leave scan empty in the input arguments if there is no second scan i.e no suffix "_2" etc.

if nargin == 3 
    %load files
    tumor_mask = nifti_read(['/data/shimony/shimony/bidhan/I3CR_tum_seg/Completed_I3CR_tumseg/I3CR' subID '/manseg.nii.gz']);     
    mask = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID scan '/nusseeds/aparc+aseg_brainmask_mask_333.4dfp.img']);
    maskWM = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID scan '/nusseeds/aparc+aseg_cerebralwm_ero4_mask_333.4dfp.img']);
    maskCSF = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID scan '/nusseeds/aparc+aseg_CSF_ero1_mask_333.4dfp.img']);
    tumor = read_4dfpimg(['/data/shimony/shimony4/Tim/Lag/RT_Cohort/Masks/Extracted/' subID '_tumormask_333.4dfp.img']);
    dose = read_4dfpimg(['/data/shimony/shimony4/Tim/Lag/RT_Cohort/' subID '/RegDose/RD_toAtlas.4dfp.img']);
else 
    mask = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID '/nusseeds/aparc+aseg_brainmask_mask_333.4dfp.img']);
    maskWM = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID '/nusseeds/aparc+aseg_cerebralwm_ero4_mask_333.4dfp.img']);
    maskCSF = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID '/nusseeds/aparc+aseg_CSF_ero1_mask_333.4dfp.img']);
    tumor = read_4dfpimg(['/data/shimony/shimony4/Tim/Lag/RT_Cohort/Masks/Extracted/' subID '_tumormask_333.4dfp.img']);
    dose = read_4dfpimg(['/data/shimony/shimony4/Tim/Lag/RT_Cohort/' subID '/RegDose/RD_toAtlas.4dfp.img']);
end
% Turn tumor mask image into a logical array 
tumormask = single(tumor ~=0);

% Turn dose into an array and threshold regions that 
% have received radiation above the threshold
dosevector = dose;
dosemask = dosevector;
dosemask(dosemask <thresh) = 1;
dosemask(dosemask >= thresh) = 0;


% Apply masks 
mask = mask - maskCSF - tumormask - dosemask;
% mask = mask - maskWM - maskCSF - tumormask - dosemask;
mask(mask<0) = 0;
clear maskWM maskCSF 

% maskdose = padcat(mask,dosevector);

%load resting state
if nargin ==3
    alldata = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID scan '/' subID scan '_333_zmdt_resid_ntrpl_bpss_zmdt_g7.4dfp.img']);
    tmask = dlmread(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID scan '/total_tmask.txt']);
    load(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/QC/' subID scan '_QC.mat'])
else
    alldata = read_4dfpimg(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID '/' subID '_333_zmdt_resid_ntrpl_bpss_zmdt_g7.4dfp.img']);
    tmask = dlmread(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/' subID '/total_tmask.txt']);
    load(['/data/cn4/collaborators/PediatricTumors/restingState/FINAL_Filtered_FDp1_30fr_3contig/QC/' subID '_QC.mat'])
end 

gsig = QC.sigregs(:,1);
TR = QC.TR;
assignin('base','x',QC.TR)
clear QC

%apply masks
gsig = gsig(tmask>0);
alldata = alldata(mask>0,tmask>0);
doseimage = dosevector(mask>0);
peakLag = zeros(size(alldata,1),1);


%compute lags
for i=1:size(alldata,1)
    lags = lagged_cov(alldata(i,:)',gsig,5);
    peakLag(i,1) =  parabolic_interp(lags,TR); %second number is TR, change for your data
    
end
doselag = padcat(peakLag,doseimage);
rmdoselag = rmmissing(doselag);
% assignin('base', 'doselag' ,rmdoselag);
[R] = corrcoef(rmdoselag)
end


function  r = lagged_cov(Avg1,Avg2,L)
% Computes (unnormalized) cross-covariance function out to +/- L lags 
% (TR shifts) between each column of Avg1 and Avg2

% Avg1 and Avg2 are time x region matrices/vectors

% See tdmx_template.m for appropriate normalization of lagged_cov output   
L1 = size(Avg1,2);
L2 = size(Avg2,2);
r = single(zeros(L1,L2,2*L+1));

k = 1;
for i = -L:L
    tau = abs(i);

    if i >=0
        Avg1_lagged = Avg1(1:end-tau,:);
        Avg2_lagged = Avg2(1+tau:end,:);
    else
        Avg1_lagged = Avg1(1+tau:end,:);
        Avg2_lagged = Avg2(1:end-tau,:);
    end    

    r(:,:,k) = Avg1_lagged'*Avg2_lagged;
    k = k+1;
end

end

function peak_lag = parabolic_interp(lcc,tr)
%This function uses parabolic interpolation to find the lag using the
%extremum of the lagged cross correlation.

%The function first uses the sign of the cross correlation at zero to 
% decide whether to find a maximum or minmum. Next, we look for the 
% global max/min.

%lcc is the empirical lagged covariance curve, i.e. a vector with the
%lag values in each temporal direction (e.g. -8:2:8 for +/- 8 seconds with 
%a 2 second TR). 
	
s = size(lcc);
peak_lag = nan([1,s(1)*s(2)]);
% peak_cov = peak_lag;

% linearize
lcc = reshape(lcc,[s(1)*s(2),s(3)])';

% find index of extremum (max or min determined by sign at zero-lag)
[~,I]= max(bsxfun(@times,lcc,sign(lcc((s(3)+1)/2,:))),[],1);

% ensure extremum is not at an endpoint (this would preclude parabolic interpolation)
use = I>1 & I<length(lcc);
if use==0
%     peak_lag = (I-(s(3)+1)/2)*tr;
    return
end
lcc = lcc(:,use);

% place peaks at center
x0 = I(use) - (s(3)+1)/2;

% set up three-point ccf for interpolation (y1,y2,y3)
i = sub2ind([size(lcc),sum(use)],I(use),1:sum(use));
lcc = [lcc(i-1);lcc(i);lcc(i+1)];

% fit parabola: tau = TR * (y1-y3) / (2*(y1-2y2+y3))
b = (lcc(3,:) - lcc(1,:))/2;
a = (lcc(1,:) + lcc(3,:) - 2*lcc(2,:))/2;
peak_lag(use) =  (-b./(2*a));

% construct parabola to get covariance (y = ax^2 + bx + c)
% peak_cov(use) = a.*(peak_lag(use).^2) + b.*peak_lag(use) + lcc(2,:);

% put back TR information
peak_lag(use) = (peak_lag(use) + x0)*tr;

peak_lag = reshape(peak_lag,[s(1) s(2)]);
% peak_cov = reshape(peak_cov,[s(1) s(2)]);
	
end