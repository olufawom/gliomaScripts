%% 072922

% KYP

% 1) check the number of subjects w/ available resting-state data

I3CR_dirs = dir('/data/nil-bluearc/shimony/bidhan/rsFC_PreProc/I3CR*');

rs_fin_lst = []; y = 1; 

for f = 1:numel(I3CR_dirs)
    
    patdir = [I3CR_dirs(f).folder,'/', I3CR_dirs(f).name,'/FCmaps'];
    chk = dir(sprintf('%s/*WTM_resid_g7.conc', patdir))
    if ~isempty(chk)
        rs_fin_lst{y} = I3CR_dirs(f).name; 
        y = y+1;
    end
    
end

RT_dirs = dir('/data/nil-bluearc/shimony/bidhan/rsFC_PreProc/RT*');

RT_fin_lst = []; y = 1; 

for f = 1:numel(RT_dirs)
    
    patdir = [RT_dirs(f).folder,'/', RT_dirs(f).name,'/FCmaps'];
    chk = dir(sprintf('%s/*WTM_resid_g7.conc', patdir))
    if ~isempty(chk)
        RT_fin_lst{y} = RT_dirs(f).name; 
        y = y+1;
    end
    
end

% excluding the duplicates (compare RT_order.lst and I3CR_order.lst), 230
% available GBM pts resting-state data


%% save 4dfp bold images to mat file in outdir

% 072922 KYP

clc

addpath(genpath('/data/nil-bluearc/shimony/Park/Matlab'))
% Load GLM mask, atlas image, and grey matter mask
[glmmask frames voxelsize] = read_4dfpimg_v1(['glm_atlas_mask_333.4dfp.img'],1,'littleendian');
glmmask(find(glmmask))=1;

sublst = importdata(sprintf('/data/nil-bluearc/shimony/Park/rsFC_PreProc/codes/I3CR_RT_all.lst'));
RTlst = importdata(sprintf('/data/nil-bluearc/shimony/Park/rsFC_PreProc/codes/RT_order.lst'));
I3CRlst = importdata(sprintf('/data/nil-bluearc/shimony/Park/rsFC_PreProc/codes/I3CR_order.lst'));

datdir = '/data/nil-bluearc/shimony/bidhan/rsFC_PreProc';
cd(datdir)

% read conc file and save bold_frames_nobpss
outdir = '/data/nil-bluearc/shimony/Park/rsFC_PreProc/bold_frames';

if ~exist(outdir)
    mkdir(outdir)
end

checklst = ones(1,numel(sublst));

for f = 1:numel(sublst) % I3CR
    tic
    
    patid = sublst{f};
    subdir = sprintf('%s/%s/FCmaps', datdir, patid);
    concfile = sprintf('%s/%s_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7.conc', subdir, patid);
    fid = fopen(concfile);
    if fid < 0
        checklst(f) = 0; 
        continue
    end
    x=textscan(fid,'%s\n','HeaderLines',1);x=x{1}; fclose(fid); 

    % check the number of bold scans; if less than two, continue
    if numel(x) <2
        checklst(f) = 0;
        continue
    end
    
    clear boldrun_fnames
    for i = 1:length(x)
        start_ind=strfind(x{i},'file:');    
        boldrun_fnames{i}= sprintf('%s',x{i}(start_ind+5:end)); 
    end

    % for RT subjects - have to change their conc file, because they were
    % previously processed in Bidhan's hawasli folder
    
    for i = 1:numel(boldrun_fnames)
        keep = extractAfter(boldrun_fnames{i}, patid);
        boldrun_fnames{i} = sprintf('%s/%s/%s', datdir, patid, keep);
    end
    
    
    if ~exist(boldrun_fnames{1})
        error
    end

    format_name=sprintf('%s/%s_faln_dbnd_xr3d_atl.format', subdir, patid);
    fid = fopen(format_name,'r');
    formstr = fscanf(fid,'%s'); fclose(fid);
    fin_frames = parse_format(formstr);

    bold_frames= []; 
    fprintf('Processing runs:\n')
    for i = 1:length(boldrun_fnames)

        fprintf('Loading %s\n',boldrun_fnames{i})
        [NX, NY, NZ, NT, scal1, scal2, scal3, mmppix, center, endian, ifh_header] = Get4dfpSize(boldrun_fnames{i});
        [runchunk frames voxelsize] = read_4dfpimg_v1(boldrun_fnames{i},NT,endian);
        bold_frames=[bold_frames runchunk];

    end

    % for RT processed subjects - save it using their I3CR codes
    
    if contains(patid,'RT')
        
        temp = strsplit(patid,'_');
        RTind = find(strcmp(RTlst,temp{1})); 
        if ~isempty(RTind) && contains(I3CRlst{RTind}, 'I3CR')
            patid = I3CRlst{RTind};
        end
    end
    
    bold_frames = bold_frames(find(glmmask),:);
    save(sprintf('%s/%s_faln_dbnd_xr3d_atl_bpss_ants_WTM_resid_g7.mat', outdir, patid), 'bold_frames','fin_frames')
    fprintf('%s processed %f \n', patid, toc)

end

%% lowpass filtering at 0.08 Hz

% read the TR data from params file

clc

procdir = '/data/nil-bluearc/shimony/bidhan/rsFC_PreProc';
datdir = '/data/nil-bluearc/shimony/Park/rsFC_PreProc/bold_frames';
filtdir = '/data/nil-bluearc/shimony/Park/rsFC_PreProc/bold_frames_filt';
if ~exist(filtdir)
    mkdir(filtdir)
end
d = dir(sprintf('%s/*.mat', datdir));

nf = 320; % number of frames
cd(datdir)

for f = 1:numel(d)
    
    tic
    patname = d(f).name(1:end-46);
    load(d(f).name)
    
    % read TR_vol 
    if contains(d(f).name, 'I3CR')        
        paramfn = sprintf('%s/%s/%s.params', procdir, patname, patname);
        if exist(paramfn) 
            pfile = importdata(paramfn); idx = find(contains(pfile, 'TR_vol'));
            temp = extractAfter(pfile(idx),'set'); temp = extractBefore(temp, '#');
            eval(temp{:});
        else ~exist(paramfn); % find matching index btw I3CR and RT
            I3CRind = find(strcmp(I3CRlst, patname));
            rtpatid = RTlst{I3CRind}; temp = dir(sprintf('%s/%s*', procdir, rtpatid));           
            paramfn = sprintf('%s/%s/%s.params', procdir, temp.name, temp.name);
            pfile = importdata(paramfn); 
            TR_vol = pfile.data(1); 
        end
    elseif contains(d(f).name, 'RT')
        paramfn = sprintf('%s/%s/%s.params', procdir, patname, patname);
        pfile = importdata(paramfn); 
        TR_vol = pfile.data(1);
    else
        error('check filename')
    end

    TR_vol_all(f) = TR_vol;
    if size(bold_frames,2) ~= nf
        patname
%         error('check # bold frames')
        continue
    end
    
    bold_frames = double(bold_frames); boldimg_sub_lpss = [];
    for i = 1:2
        boldimg_sub_lpss = [boldimg_sub_lpss; butter_lowpass_filtering(double(bold_frames(:,nf/2*(i-1)+1:nf/2*i)'),1/TR_vol,0.1,4)];        
    end
    
    outname = sprintf('%s/%s_lpss.mat', filtdir, d(f).name(1:end-4));
    save(outname, 'boldimg_sub_lpss', 'fin_frames');
    
    clear fin_frames boldimg_sub_lpss bold_frames TR_vol 
    fprintf('processed %f \n', toc)
    
end






