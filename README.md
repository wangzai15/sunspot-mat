# Sunspot Detection from Normalized HMI Continuum Data
---

## Table of Contents

- [Overview](#overview)
- [Algorithm Selection](#algorithm-selection)
- [Algorithm Pipeline](#algorithm-pipeline)
- [Requirements](#requirements)
- [Parameters](#parameters)
- [Returns](#returns)
- [Usage](#usage)
- [References](#references)

---

## 1. Overview

This project provides an automated pipeline for detecting sunspot regions (penumbrae and umbrae) from Solar Dynamics Observatory (SDO) HMI continuum FITS images. The core function `sunspot_mat` combines **mathematical morphology** with **adaptive thresholding** to robustly identify sunspot structures under varying solar conditions.

---

## 2. Algorithm Selection

During the algorithm design phase, **four representative sunspot samples** were used as benchmarks to systematically evaluate and compare multiple image segmentation approaches, including:

| Method | Description |
|---|---|
| Thresholding segmentation | Global intensity cutoff |
| Edge detection — Sobel | Gradient-based boundary detection |
| Edge detection — Laplacian | Second-order derivative operator |
| Edge detection — Canny | Multi-stage edge detection |
| Region growing | Seed-based region expansion |
| Mathematical morphology | Structuring-element-based shape analysis |

Based on **detection accuracy** and **robustness**, the algorithm combining **mathematical morphology with adaptive thresholding** (`sunspot_mat`) was selected as the final approach.

---

## 3. Algorithm Pipeline

The `sunspot_mat` function follows a **7-step pipeline**:

1. **Median Filtering** - Suppress extreme pixel values
2. **Image Inversion** - Highlight dark sunspot regions as bright peaks
3. **White Top-Hat Transform** - Subtract non-uniform background to isolate local sunspot features
4. **Global Thresholding** - Generate binary sunspot mask (median + 2 × std)
5. **Minimum Area Filtering** - Remove solar pores below size threshold
6. **Hole Filling** - Produce solid sunspot regions
7. **Adaptive Thresholding** - Extract umbrae per connected component

---

## 4. Requirements

Install all dependencies via pip:

```bash
pip install numpy scipy astropy scikit-image matplotlib
```
---
## 5. Parameters

```text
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
```
---
## 6. Returns

```text
sunspot_mask :
    Binary mask of detected sunspot regions (penumbra + umbra combined).

umbra_mask :
    Binary mask of detected umbral regions only.
```
---

## 7. Usage
```bash
intensity_map = fits.open("your_file.fits")[0].data

sunspot_mask, umbra_mask = sunspot_mat(
    intensity_map,
    tophat_radius              = round(50 / 0.6),
    min_sunspot_area           = round((11.778 * 3.0437) / (725 * 0.6 / 1000) ** 2),
    max_hole_area              = 20,
    isolated_penumbra_threshold = 0.73
)
```
---
## 8. References
[1] Carvalho S, Gomes S, Barata T, et al. Comparison of automatic methods to detect sunspots
    in the Coimbra Observatory spectroheliograms[J]. Astronomy and Computing, 2020, 32: 100385.
    DOI: 10.1016/j.ascom.2020.100385

[2] Zhao C, Lin G H, Deng Y Y, et al. Automatic Recognition of Sunspots in HSOS Full-Disk
    Solar Images[J]. Publications of the Astronomical Society of Australia, 2016, 33: e018.
    DOI: 10.1017/pasa.2016.17

[3] Watson F, Fletcher L. Automated sunspot detection and the evolution of sunspot magnetic
    fields during solar cycle 23[C]//Proceedings of the International Astronomical Union.
    2011, 7(S273): 51-55.
    DOI: 10.1017/S1743921311014992

[4] Watson F, Fletcher L, Dalla S, et al. Modelling the Longitudinal Asymmetry in Sunspot
    Emergence: The Role of the Wilson Depression[J]. Solar Physics, 2009, 260(1): 5-19.
    DOI: 10.1007/s11207-009-9420-z

[5] Curto J J, Blanca M, Martínez E. Automatic Sunspots Detection on Full-Disk Solar Images
    using Mathematical Morphology[J]. Solar Physics, 2008, 250(2): 411-429.
    DOI: 10.1007/s11207-008-9224-6
