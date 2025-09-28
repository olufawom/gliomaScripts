%% lowpass filtering at 0.08 Hz

% read the TR data from params file

% bidhan
% idx = find(contains(test, 'TR_vol'))
% testid = test(idx)
% temp = extractAfter(testid, 'set')
% temp2 = extractBefore(temp, '#')
% eval(temp2{:})

% kay
% test.data(1)
clc

procdir = '/data/nil-bluearc/shimony/bidhan/rsFC_PreProc';
datdir = '/data/nil-bluearc/shimony/Park/rsFC_PreProc/temp_filt_data';
patrickdir = '/data/nil-bluearc/shimony/Park/rsFC_PreProc/Patrick';
mkdir(patrickdir)
d = dir(sprintf('%s/*.mat', datdir));

clc
nf = 320; % number of frames

for f = 1:numel(d)
    
    tic
    patname = d(f).name(1:end-46);
    load(d(f).name)
    
    % read TR_vol 
    if contains(d(f).name, 'I3CR')        
        paramfn = sprintf('%s/%s/%s.params', procdir, patname, patname);
        pfile = importdata(paramfn); idx = find(contains(pfile, 'TR_vol'));
        temp = extractAfter(pfile(idx),'set'); temp = extractBefore(temp, '#');
        eval(temp{:});
    elseif contains(d(f).name, 'RT')
        paramfn = sprintf('%s/%s/%s.params', procdir, patname, patname);
        pfile = importdata(paramfn); 
        TR_vol = pfile.data(1);
    else
        error('check filename')
    end

    if size(bold_frames,2) ~= nf
%         error('check # bold frames')
        continue
    end
    
    bold_frames = double(bold_frames); boldimg_sub_lpss = [];
    for i = 1:2
        boldimg_sub_lpss = [boldimg_sub_lpss; butter_lowpass_filtering(double(bold_frames(:,nf/2*(i-1)+1:nf/2*i)'),1/TR_vol,0.1,4)];        
    end
    
    outname = sprintf('%s/%s_lpss.mat', patrickdir, d(f).name(1:end-4));
    save(outname, 'boldimg_sub_lpss', 'fin_frames');
    
    clear fin_frames boldimg_sub_lpss bold_frames TR_vol 
    fprintf('processed %f \n', toc)
    
end

% I3CR0961 - 307 frames

