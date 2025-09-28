% Cross Segment Lags
[a,lagsa] = xcorr(WT_avg,CE_avg,'normalized',20);
[b,lagsb] = xcorr(WT_avg,nontumor_avg,'normalized',20);
[c,lagsc] = xcorr(CE_avg,nontumor_avg,'normalized',20);
% Plot Lags 
plot(lagsa,a)
hold on 
plot(lagsb,b)
plot(lagsc,c)
title('Intersegment Lag')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('S1 - S2','S1 - S4','S2 - S4') 
hold off

% ---------- Homotopic Lagged Cross Correlations -------------
% Segment vs Homotopic Segment 
[a,lagsa] = xcorr(WT_avg,avg_inv_WT,'normalized',15);
[b,lagsb] = xcorr(CE_avg,avg_inv_CE,'normalized',15);

% Plot Lags 
plot(lagsa,a)
hold on 
plot(lagsb,b)
title('Homotopic Lags')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('Necrotic Tumor - Homotopic Necrosis','Edema - Homotopic Edema') 
hold off

% Homotopic Segment vs Nontumor Voxels
[d,lagsd] = xcorr(avg_nontumor,Inv_Seg1_avg,'normalized',20);
[e,lagse] = xcorr(avg_nontumor,Inv_Seg2_avg,'normalized',20);
[f,lagsf] = xcorr(avg_nontumor,Inv_Seg4_avg,'normalized',20);
% Plot Lags
plot(lagsd,d)
hold on
plot(lagse,e)
plot(lagsf,f)
title('Inverse Tumor Segments V Global Signal Lag')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('non_tumor - inv_seg_1','non_tumor - inv_seg_2','non_tumor - inv_seg_4') 
hold off 

% Homotopic Virtual Segments compared to Homotopic Virtual Tumor
[d,lagsd] = xcorr(avg_inv_tumor,Inv_Seg1_avg,'normalized',20);
[e,lagse] = xcorr(avg_inv_tumor,Inv_Seg2_avg,'normalized',20);
[f,lagsf] = xcorr(avg_inv_tumor,Inv_Seg4_avg,'normalized',20);
% Plot Lags
plot(lagsd,d)
hold on
plot(lagse,e)
plot(lagsf,f)
title('Homotopic Virtual Segments Compared to Homotopic Virtual Tumor')
xlabel('TR')
ylabel('Correlation Coefficient')
legend('Virtual Tumor - Virtual Necrotic Region','Virtual Tumor - Virtul Edema','Virtual Tumor - Virtual Contrast') 
hold off 
