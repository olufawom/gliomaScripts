%% Get Anatomical Data        
anatdir = ([subid '_111_ants_WTM.nii']);

anatdata = niftiread('I3CR0023_111_ants_WTM.nii');
anatdata = imresize3(anatdata,[48, 64, 48]);

tumor = niftiread('seg_WT_111_ants_WTM.nii');
tumor = imresize3(tumor,[48, 64, 48]);
tumor(tumor>1) = 10000;

montage(tumor)
tumor_overlay = (tumor + anatdata);
montage(tumor_overlay, "DisplayRange",[0 1000])

mirror = fliplr(tumor);
mirror_overlay = (mirror + anatdata); 
montage(mirror_overlay,"DisplayRange",[0 1000])

isosurface(mirror)
hold on 
isosurface(tumor)

Indices = 1:2:20; 

out = imtile(tumor);
imshow(out)

flipped = imtile(mirror);
imshow(flipped)

figure, imshow(Vflip(:, :, 14))

out = imtile(D, map, 'Frames', 1:8, 'GridSize', [2 4]);
figure;
imshow(out);
