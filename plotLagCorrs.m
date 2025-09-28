load doselags.mat  
grayVal = [5 10 40];
subjects = {'004','006','036','040','043','045','047','048','049','052','055','056','061','065'};
clear storeCorr legendStore storeLag

for i=1:length(grayVal)
    voxMask = rmdoselag004(:,2)>grayVal(i);
    try
        storeCorr(i,1) = corr(rmdoselag004(voxMask,1),rmdoselag004(voxMask,2));
        storeLag{i,1} = rmdoselag004(voxMask,1);
    catch ME
        storeCorr(i,1) = NaN;
    end

    voxMask = rmdoselag006(:,2)>grayVal(i);
    try
        storeCorr(i,2) = corr(rmdoselag006(voxMask,1),rmdoselag006(voxMask,2));
        storeLag{i,2} = rmdoselag006(voxMask,1);
    catch ME
        storeCorr(i,2) = NaN;
    end
    
    voxMask = rmdoselag036(:,2)>grayVal(i);
    try
        storeCorr(i,3) = corr(rmdoselag036(voxMask,1),rmdoselag036(voxMask,2));
        storeLag{i,3} = rmdoselag036(voxMask,1);
    catch ME
        storeCorr(i,3) = NaN;
    end
    
    voxMask = rmdoselag040(:,2)>grayVal(i);
    try
        storeCorr(i,4) = corr(rmdoselag040(voxMask,1),rmdoselag040(voxMask,2));
        storeLag{i,4} = rmdoselag040(voxMask,1);
    catch ME
        storeCorr(i,4) = NaN;
    end

    voxMask = rmdoselag043(:,2)>grayVal(i);
    try
        storeCorr(i,5) = corr(rmdoselag043(voxMask,1),rmdoselag043(voxMask,2));
        storeLag{i,5} = rmdoselag043(voxMask,1);
    catch ME
        storeCorr(i,5) = NaN;
    end

    voxMask = rmdoselag045(:,2)>grayVal(i);
    try
        storeCorr(i,6) = corr(rmdoselag045(voxMask,1),rmdoselag045(voxMask,2));
        storeLag{i,6} = rmdoselag045(voxMask,1);
    catch ME
        storeCorr(i,6) = NaN;
    end

    voxMask = rmdoselag047(:,2)>grayVal(i);
    try
        storeCorr(i,7) = corr(rmdoselag047(voxMask,1),rmdoselag047(voxMask,2));
        storeLag{i,7} = rmdoselag047(voxMask,1);
    catch ME
        storeCorr(i,7) = NaN;
    end

    voxMask = rmdoselag048(:,2)>grayVal(i);
    try
        storeCorr(i,8) = corr(rmdoselag048(voxMask,1),rmdoselag048(voxMask,2));
        storeLag{i,8} = rmdoselag048(voxMask,1);
    catch ME
        storeCorr(i,8) = NaN;
    end

    voxMask = rmdoselag049(:,2)>grayVal(i);
    try
        storeCorr(i,9) = corr(rmdoselag049(voxMask,1),rmdoselag049(voxMask,2));
        storeLag{i,9} = rmdoselag049(voxMask,1);
    catch ME
        storeCorr(i,9) = NaN;
    end

    voxMask = rmdoselag052(:,2)>grayVal(i);
    try
        storeCorr(i,10) = corr(rmdoselag052(voxMask,1),rmdoselag052(voxMask,2));
        storeLag{i,10} = rmdoselag052(voxMask,1);
    catch ME
        storeCorr(i,10) = NaN;
    end

    voxMask = rmdoselag055(:,2)>grayVal(i);
    try
        storeCorr(i,11) = corr(rmdoselag055(voxMask,1),rmdoselag055(voxMask,2));
        storeLag{i,11} = rmdoselag055(voxMask,1);
    catch ME
        storeCorr(i,11) = NaN;
    end

    voxMask = rmdoselag056(:,2)>grayVal(i);
    try
        storeCorr(i,12) = corr(rmdoselag056(voxMask,1),rmdoselag056(voxMask,2));
        storeLag{i,12} = rmdoselag056(voxMask,1);
    catch ME
        storeCorr(i,12) = NaN;
    end

    voxMask = rmdoselag061(:,2)>grayVal(i);
    try
        storeCorr(i,13) = corr(rmdoselag061(voxMask,1),rmdoselag061(voxMask,2));
        storeLag{i,13} = rmdoselag061(voxMask,1);
    catch ME
        storeCorr(i,13) = NaN;
    end

    voxMask = rmdoselag065(:,2)>grayVal(i);
    try
        storeCorr(i,14) = corr(rmdoselag065(voxMask,1),rmdoselag065(voxMask,2));
        storeLag{i,14} = rmdoselag065(voxMask,1);
    catch ME
        storeCorr(i,14) = NaN;
    end

end

figure;
hold on
colorVals = distinguishable_colors(14);
for i=1:length(grayVal)
    plot(storeCorr(i,:),'o','color',colorVals(i,:),'markerfacecolor',colorVals(i,:))
    legendStore{i} = num2str(grayVal(i));
end
legend(legendStore)
ylabel('correlation','fontname','arial','fontsize',16)
xlabel('subject','fontname','arial','fontsize',16)
set(gca,'fontname','arial','fontsize',16,'xtick',1:14,'xticklabel',subjects)



for i=1:length(subjects)
    figure; 
    hold on
    for j=1:length(grayVal)
        tempStore{j} = storeLag{j,i};
    end
    nhist(tempStore,'smooth');
    legend(legendStore)
    clear tempStore
    title(['Subject ' subjects{i}],'fontname','arial','fontsize',16)
    ylabel('pdf','fontname','arial','fontsize',16)
    xlabel('lag (s)','fontname','arial','fontsize',16)  
    set(gca,'fontname','arial','fontsize',16,'xlim',[-10 10])
end

load ../Lag_NoRT/noRT.mat
clear pad ans x NoRTvector 
subjects = vertcat(CBM020,CBM022,CBM029,CBM030,CBM031,CBM033,CBM034,CBM037,CBM038,CBM039,CBM046,CBM058);
subs = vertcat(rmdoselag004(:,1),rmdoselag006(:,1),rmdoselag036(:,1),rmdoselag040(:,1),rmdoselag043(:,1),rmdoselag045(:,1),rmdoselag047(:,1),rmdoselag048(:,1),rmdoselag049(:,1),rmdoselag052(:,1),rmdoselag055(:,1),rmdoselag056(:,1),rmdoselag061(:,1),rmdoselag065(:,1));

figure;
nhist({subs,subjects},'smooth');
ylabel('pdf','fontname','arial','fontsize',16)
xlabel('lag (s)','fontname','arial','fontsize',16)  
set(gca,'fontname','arial','fontsize',16,'xlim',[-10 10])

% subjects = {CBM020,CBM022,CBM029,CBM030,CBM031,CBM033,CBM034,CBM037,CBM038,CBM039,CBM046,CBM058};
% subs = {rmdoselag004(:,1),rmdoselag006(:,1),rmdoselag036(:,1),rmdoselag040(:,1),rmdoselag043(:,1),rmdoselag045(:,1),rmdoselag047(:,1),rmdoselag048(:,1),rmdoselag049(:,1),rmdoselag052(:,1),rmdoselag055(:,1),rmdoselag056(:,1),rmdoselag061(:,1),rmdoselag065(:,1)};
% 
% figure;
% nhist(subjects,'smooth','samebins');
% ylabel('pdf','fontname','arial','fontsize',16)
% xlabel('lag (s)','fontname','arial','fontsize',16)  
% set(gca,'fontname','arial','fontsize',16,'xlim',[-10 10])

% figure;
% nhist(subs,'smooth','samebins');
% ylabel('pdf','fontname','arial','fontsize',16)
% xlabel('lag (s)','fontname','arial','fontsize',16)  
% set(gca,'fontname','arial','fontsize',16,'xlim',[-10 10])
clear ans colorVals i j voxMask ME legendStore subjects subs rmdose* CBM*