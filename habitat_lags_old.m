mr_path = (['Z:\Active\Mike\I3CR_tumseg\' subID '\T1_on_sri24.nii.gz']);
% mr_path = (['Z:\Active\Mike\Completed_I3CR_tumseg\' subID '\' subID '_T1.nii.gz']);
if isfile(mr_path)
    disp('Displaying Structural Image')
    t1_image = niftiread(mr_path);
    sliceViewer(t1_image)
else 
    disp('No Structural Image Found')
end 

tumor_array = tumor_volume(:);
nontumor_logical = tumor_array ~= 1;
time_matrix = time_series.img;
all_nontumor = time_matrix(nontumor_logical==1,:);
all_tumor = time_matrix(tumor_array==1,:);

%extract Segmentation voxels and make mask arrays
Seg1 = (tumor_volume==1);
Seg2 = (tumor_volume==2);
Seg4 = (tumor_volume==4);

Seg1_mask = Seg1(:);
Seg2_mask = Seg2(:);
Seg4_mask = Seg4(:);


% Segment- Non Tumor Lags 
[d,lagsd] = xcorr(avg_nontumor,Seg1_avg,'normalized',20);
[e,lagse] = xcorr(avg_nontumor,Seg2_avg,'normalized',20);
[f,lagsf] = xcorr(avg_nontumor,Seg4_avg,'normalized',20);
% Plot Lags
plot(lagsd,d)
hold on
plot(lagse,e)
plot(lagsf,f)
title('Tumor Segment Global Signal Lag')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('GS - S1','GS - S2','GS - S4') 
hold off 

% ------------- Segment to Whole Tumors Lags------------
[g,lagsg] = xcorr(avg_tumor,Seg1_avg,'normalized',20);
[h,lagsh] = xcorr(avg_tumor,Seg2_avg,'normalized',20);
[i,lagsi] = xcorr(avg_tumor,Seg4_avg,'normalized',20);
% Plot Lags
plot(lagsg,g)
hold on 
plot(lagsh,h)
plot(lagsi,i)
title('Segmentation Vs Whole Tumor Lag')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('Necrotic - Tumor','Edema - Tumor','Contrast Enhancing - Tumor') 
hold off
