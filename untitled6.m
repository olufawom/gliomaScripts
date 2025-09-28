%%  Windowed Correlations 

data = WT_time; % data must be column oriented (number of rows = number of samples)
buffer = 25;    % nb of samples in one buffer
overlap = 10; % overlap expressed in samples
%%%% main loop %%%%
[m,n] = size(data);
shift = buffer-overlap;    % nb of samples between 2 contiguous buffers
for ci=1:fix((m-buffer)/shift +1)
start_index = 1+(ci-1)*shift;
stop_index = min(start_index+ buffer-1,m);
time_index(ci) = round((start_index+stop_index)/2);  % time index expressed as sample unit (dt = 1 in this simulation)
avg_data(ci,:) = mean(data(start_index:stop_index,:));  %
end
figure(2),
plot(time_index,avg_data,'+-');

%% averaging with overlap  
data = WT_time; % data must be column oriented (number of rows = number of samples)
buffer = 25;    % nb of samples in one buffer 
overlap = 10; % overlap expressed in samples
%%%% main loop %%%%
[m,n] = size(data);
shift = buffer-overlap;    % nb of samples between 2 contiguous buffers  
for ci=1:fix((m-buffer)/shift +1)
    start_index = 1+(ci-1)*shift;
    stop_index = min(start_index+ buffer-1,m);
    time_index(ci) = round((start_index+stop_index)/2);  % time index expressed as sample unit (dt = 1 in this simulation)
    avg_data(ci,:) = mean(data(start_index:stop_index,:));  % 
end
figure(2),
plot(time_index,avg_data,'+-');


corrgram(avg_data',avg_data)

newone = corrcoef([avg_data,time_index],[avg_data,time_index]);
imagesc(newone)
title('GBM Intratumor Correlation', 'FontSize', 10); % set title
colormap('jet'); % Choose jet or any other color scheme

% Generate some pretend data. Use your real data here.

[M,N] = size(data');
window = 30;
numberCovarianceMatrices = M - window + 1;
covarianceMatrices = zeros(N,N,numberCovarianceMatrices);
for nc = 1:numberCovarianceMatrices
    covarianceMatrices(:,:,nc) = corrcoef(data(nc:(nc+window-1),:));
end


mean_times = mean(WT_time');
mean_contra = mean(inv_WT_time');
i
for i=1:size(WT_time(1,:))
   tmp = corrcoef(WT_time(:,i),WT_time(:,i));
   C(i) = tmp(1,2);
end

avg_data = avg_data';

ind = 1:19:size(avg_data,1); % create the starting indices of the rows
R = [size(avg_data,1), size(avg_data, 1), numel(ind)]; % preallocate resulting matrix for speed
for i = 1:numel(ind)
    R(:,:,i) = corrcoef(avg_data(ind(i):ind(i)+18,:)); % compute the i'th correlation matrix
 end

 
ind = 1:19:size(avg_data,1); % create the starting indices of the rows
R = [size(avg_data,1), size(avg_data, 1), numel(ind)]; % preallocate resulting matrix for speed
for i = 1:numel(ind)
    R(:,:,i) = corrcoef(avg_data(ind(i):ind(i)+18,:)); % compute the i'th correlation matrix
 end

 R(:,:,i)


ind = 1:19:size(WT_time,2); % create the starting indices of the rows
R = nan(n, n, numel(ind)); % preallocate resulting matrix for speed
for i = 1:numel(ind)
    R(:,:,i) = corrcoef(WT_time(ind(i):ind(i)+18)); % compute the i'th correlation matrix
 end

 imagesc(R(:,:,1))
