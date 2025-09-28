
# Import libraries
import numpy as np
import nibabel as nib
import matplotlib.pyplot as plt
from nilearn import plotting

# Load the resting state fmri data
rsfmri = nib.load('rsfmri.nii.gz')
data = rsfmri.get_fdata()

# Compute the mean signal across time
mean_signal = np.mean(data, axis=3)

# Plot the mean signal on a brain template
plotting.plot_stat_map(nib.Nifti1Image(mean_signal, rsfmri.affine), 
                       cut_coords=(0, 0, 0), 
                       title='Mean resting state signal')
plt.show()