%% First Run SVD

%% First Run SVD 
X_tumor = WT_time(:,186:end);
[U_tumor,S_tumor,V_tumor] = svd(X_tumor,'econ');
% SVD of Mirror Tumor 
X_mirror = inv_WT_time(:,186:end);
[U_mirror,S_mirror,V_mirror] = svd(X_mirror,'econ');