%%  Correlation Based Analysis % Static Correlation of Tumor Activity 

WT_corr = corrcoef(WT_time');
WT_corr = atanh(WT_corr);  

imagesc(WT_corr)
title('GBM Intratumor Correlation', 'FontSize', 10); % set title
colormap('jet'); % Choose jet or any other color scheme

% Windowed Correlogram Between Pairwise Singlas
corrgram(WT_avg,avg_inv_WT)
corrgram(WT_avg,CE_avg)
corrgram(avg_inv_WT,avg_inv_CE)
hold on
colormap(brewermap([],'Spectral'))

corrgram(avg_inv_CE,avg_inv_WT)

% Correlate Time Courses 
% gbm_mask = Seg1_mask + Seg2_mask + Seg4_mask;
% Seg1_corr = corrcoef(Seg1_time');
% Seg2_corr = corrcoef(Seg2_time');
% Seg4_corr = corrcoef(Seg4_time');


% % Plot intratumor and intrasegment correlation matrices 

% saveas(gcf,'Intratumor_cor.png')
% 
% imagesc(Seg1_corr)
% title('Intrasegment Correlation 1', 'FontSize', 10); % set title
% colormap('jet'); % Choose jet or any other color scheme
% saveas(gcf,'Intraseg1_cor.png')
% 
% imagesc(Seg2_corr)
% title('Intrasegment Correlation 2', 'FontSize', 10); % set title
% colormap('jet'); % Choose jet or any other color scheme
% saveas(gcf,'Intraseg2_cor.png')
% 
% imagesc(Seg4_corr)
% title('Intrasegment 4 Correlation', 'FontSize', 10); % set title
% colormap('jet'); % Choose jet or any other color scheme
% saveas(gcf,'Intraseg4_cor.png')
% 
% % Cross Segment Correlation
% gbm_seg_mat= [Seg1_avg' Seg2_avg' Seg4_avg'];
% gbm_seg_corr = corrcoef(gbm_seg_mat);
% Labels = ['Segment 1' 'Segment 2' 'Segment 4'];
% imagesc(gbm_seg_corr)
% set(gca, 'XTick', 1:3); % center x-axis ticks on bins
% set(gca, 'YTick', 1:3); % center y-axis ticks on bins
% 
% exportgraphics(f,'barchart.png','Resolution',300)