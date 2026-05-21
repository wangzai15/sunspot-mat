from skimage.morphology import disk, white_tophat, remove_small_holes
from skimage.filters import median
import matplotlib.animation as animation
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy import ndimage
import numpy as np
import time
start_time = time.time()


# 1. Algorithm Selection
"""
# During the algorithm design phase, four representative sunspot samples were used as
# benchmarks to systematically evaluate and compare multiple image segmentation approaches,
# including:
#   - Thresholding segmentation
#   - Edge detection operators: Sobel, Laplacian, and Canny
#   - Region growing
#   - Mathematical morphology
# Based on detection accuracy and robustness, the sunspot detection algorithm combining
# mathematical morphology with adaptive thresholding (sunspot_mat) was selected.
#
# References:
# [1] Carvalho S, Gomes S, Barata T, et al. Comparison of automatic methods to detect
#     sunspots in the Coimbra Observatory spectroheliograms[J]. Astronomy and Computing,
#     2020, 32: 100385. DOI: 10.1016/j.ascom.2020.100385
# [2] Zhao C, Lin G H, Deng Y Y, et al. Automatic Recognition of Sunspots in HSOS
#     Full-Disk Solar Images[J]. Publications of the Astronomical Society of Australia,
#     2016, 33: e018. DOI: 10.1017/pasa.2016.17
# [3] Watson F, Fletcher L. Automated sunspot detection and the evolution of sunspot
#     magnetic fields during solar cycle 23[C]//Proceedings of the International
#     Astronomical Union. 2011, 7(S273): 51-55. DOI: 10.1017/S1743921311014992
# [4] Watson F, Fletcher L, Dalla S, et al. Modelling the Longitudinal Asymmetry in
#     Sunspot Emergence: The Role of the Wilson Depression[J]. Solar Physics,
#     2009, 260(1): 5-19. DOI: 10.1007/s11207-009-9420-z
# [5] Curto J J, Blanca M, Martínez E. Automatic Sunspots Detection on Full-Disk Solar
#     Images using Mathematical Morphology[J]. Solar Physics, 2008, 250(2): 411-429.
#     DOI: 10.1007/s11207-008-9224-6
"""


# 2. Adjustable Parameters
file_name = "norm_sub_hmi.ic_45s.20140811_083000_TAI.2.continuum.fits"
#Top-hat transform radius (arcsec to pixels; must exceed sunspot radius, excessive values slow down execution)
tophat_radius = round(50 /0.6)
#Pore rejection threshold (based on Cho et al. 2015; 11.778 MSH converted to pixels)
min_sunspot_area = round((11.778 *3.0437)/(725*0.6/1000)**2)
#Maximum area of sunspot holes to fill (pixels)
max_hole_area = 20  
#Isolated penumbra detection threshold
isolated_penumbra_threshold = 0.73


# 3. Sunspot Detection
def sunspot_mat(intensity_map, tophat_radius, min_sunspot_area, max_hole_area,
    isolated_penumbra_threshold):
    """
    Detect sunspot umbrae and penumbrae from normalized HMI continuum data.
    
    Algorithm Overview:
        1. Median filtering  - suppress extreme pixel values
        2. Image inversion   - highlight dark sunspot regions as bright peaks
        3. White top-hat transform - subtract the non-uniform background to isolate local sunspot features
        4. Global thresholding     - generate binary sunspot mask
        5. Minimum area filtering  - remove solar pores
        6. Hole filling            - produce solid sunspot regions
        7. Adaptive thresholding   - extract umbrae per connected component

    Parameters
    ----------
    intensity_map : 
        Quiet-Sun normalized HMI continuum intensity data.
    tophat_radius : 
        Radius (pixels) of the structuring element for the top-hat transform.
        Must exceed the radius of the largest expected sunspot.
        WARNING: Larger values significantly increase computation time.
    min_sunspot_area : 
        Minimum sunspot area in pixels. Regions below this threshold
        are treated as solar pores and discarded.
    max_hole_area : 
        Maximum area (pixels) of holes to be filled within a sunspot region.
    isolated_penumbra_threshold :
        Adaptive threshold lower bound. If the per-region adaptive threshold
        is <= this value, umbrae are detected; otherwise the region is
        classified as an isolated penumbra (penumbra only, no umbra).

    Returns
    -------
    sunspot_mask :
        Binary mask of detected sunspot regions (penumbra + umbra combined).
    umbra_mask :
        Binary mask of detected umbral regions only.
    """
    #  Step 1 - Median Filtering
    intensity_map[np.isnan(intensity_map)] = 0  
    # used for detecting the outer boundary of sunspots
    boundary_smoothed = median(intensity_map, disk(3), behavior='ndimage')
    # used later for umbra intensity analysis
    umbra_smoothed = median(intensity_map, disk(2), behavior='ndimage')
    #  Step 2 - Image Inversion            
    inverted_image = np.min(boundary_smoothed) + np.max(boundary_smoothed) - boundary_smoothed
    #  Step 3 - White Top-Hat Transform                              
    tophat_image = white_tophat(inverted_image, disk(tophat_radius))
    #  Step 4 - Global Thresholding (median + 2 × std) → Binary Sunspot Mask                
    global_threshold = np.median(tophat_image) + 2 * np.std(tophat_image)
    initial_sunspot_binary = (tophat_image > global_threshold).astype(np.uint8)                            
    labeled_regions, num_regions = ndimage.label(initial_sunspot_binary)
    # Initialize empty output masks
    sunspot_mask = np.zeros_like(intensity_map)
    umbra_mask   = np.zeros_like(intensity_map)
    for region_idx in range(1, num_regions + 1):
        # Extract binary mask for the current connected component
        region_binary = (labeled_regions == region_idx)
        # Step 5: Skip regions smaller than the minimum sunspot area
        region_area = np.count_nonzero(region_binary)
        if region_area <= min_sunspot_area:
            continue
        # Step 6: Fill small internal holes 
        region_binary = remove_small_holes(region_binary, max_hole_area)
        # Accumulate valid sunspot region into the output mask
        sunspot_mask[region_binary] = 1
        # Step 7: Adaptive threshold for umbra detection within this region
        masked_intensity    = region_binary * umbra_smoothed
        region_intensities  = masked_intensity[masked_intensity != 0]
        # adaptive_threshold = mean(I) - std(I)
        adaptive_threshold = np.mean(region_intensities) - np.std(region_intensities)
        if adaptive_threshold <= isolated_penumbra_threshold:
            umbra_binary = (
                (masked_intensity > 0) & (masked_intensity < adaptive_threshold)).astype(bool)
            umbra_mask[umbra_binary] = 1
    return sunspot_mask, umbra_mask

#  Load Solar Intensity Data from FITS File  
intensity_map = fits.open(file_name)[0].data
#  Sunspot Detection Pipeline
sunspot_mask, umbra_mask = sunspot_mat(intensity_map, tophat_radius, 
                min_sunspot_area, max_hole_area, isolated_penumbra_threshold)
#  Build Ternary Classification Mask 
ternary_mask = sunspot_mask + umbra_mask
#  Manual correction
ternary_mask[:, :400] = 0 
#  Visualization
fig, ax = plt.subplots(dpi=250)
ax.imshow(intensity_map, cmap='gray', origin='lower')
contour = [None]
def update(frame):
    if contour[0] is not None:
        contour[0].remove()
        contour[0] = None
    else:
        contour[0] = ax.contour(
            ternary_mask,
            levels=[0.5, 1.5],
            colors=['b', 'r'],
            linewidths=0.5,
            origin='lower')
    return ax,
ani = animation.FuncAnimation(fig, update, frames=2, interval=500, blit=False)


end_time = time.time()
print(f"Total runtime: {round(end_time - start_time)} seconds")