%% Mean of Segmental Time Series 
%Average Tumor TS
WT_avg = mean(WT_time);
CE_avg = mean(CE_time);
nontumor_avg = mean(nontumor_time);

% Average of Mirror TS
avg_inv_WT = mean(inv_WT_time);
avg_inv_CE = mean(inv_CE_time);

corrgram(WT_avg,avg_inv_WT)
hold on
colormap jet