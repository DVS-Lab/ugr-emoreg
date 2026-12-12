# Verifying the group imaging results

The [reference file](../results/imaging_reference.json) describes group images from the [NeuroVault collection](https://neurovault.org/collections/23412/) and the public thresholded OFC Z map linked below. The full and thresholded images have identical Z values within each listed cluster. Coordinates use the NIfTI affine in millimetres.

| Region | Full Z | Cluster image | Voxels | Peak Z | MNI (x, y, z) |
|---|---|---|---:|---:|---|
| Right dlPFC | [1028049](https://neurovault.org/images/1028049/) | [1028050](https://neurovault.org/images/1028050/) | 38 | 4.47616 | 44.0, 30.6, 20.07 |
| Right OFC | [1028051](https://neurovault.org/images/1028051/) | [1028052](https://neurovault.org/images/1028052/) | 16 | 3.76791 | 19.7, 36.0, −15.57 |
| Left dmPFC | [1028053](https://neurovault.org/images/1028053/) | [1028054](https://neurovault.org/images/1028054/) | 26 | 4.83668 | −1.9, 33.3, 46.8 |

The OFC cluster image is binary. Its support matches the [thresholded OFC Z image](https://github.com/DVS-Lab/rf1-norms/blob/1859745f1dd65a6450a62b3c4c7ff2a49425753c/masks/Neurovault/PPI/thresholded/seed-amygdala_AlphaDiff_C12_zstat3.nii.gz). OFC statistics use that map. The peak is the maximum **within the cluster**. No cluster probability is estimated from a peak.

## Reproduce the image checks

Use Python 3.9 or later with the standard library. Run from the root of this repository. Save each NeuroVault download as `ID.nii.gz` or as the sole `.nii.gz` file in an `ID/` subdirectory. Set `MAPS` to that directory and `OFC_Z` to the downloaded thresholded OFC Z image.

```sh
python3 -B code/imaging/images.py "$MAPS" "$OFC_Z"
```

The JSON records source SHA-256 values, digests of the physical voxel values, grid geometry, zero-based voxel offsets in NIfTI storage order, peak voxel indices, and MNI coordinates. A different gzip wrapper can change a file hash without changing the voxel digest. The grid is 57 × 70 × 54. The reader supports the single-volume NIfTI-1 files used here.

## Check an existing fit

The fitted FSL directories and participant inputs are separate from the public image summary. If you have access to the original fitted outputs, set `FIT_ROOT` to the directory containing them and run the following command.

```sh
python3 -B code/imaging/verify.py --archives "$FIT_ROOT"
```

This reads existing files. It never runs FSL, evaluates a template as code or fits a model. No network access or additional checkout is required. The [design checks](../code/imaging/design.py) use aggregate fingerprints derived from three [public design templates](https://github.com/DVS-Lab/rf1-norms/tree/1859745f1dd65a6450a62b3c4c7ff2a49425753c/templates/hpc_templates). The module documents how to recompute the fingerprints from those files.

- The checks compare 138 inputs in order, contrast C12, design columns including covariates, all four group contrasts, group assignments and model settings. Group contrast 3 is the positive interaction for dlPFC and dmPFC and the positive slope for OFC.
- The scanner requires matching full and thresholded Z images in the same fit, with the expected physical values, dimensions and affine. Isolated map matches can establish image agreement alone.
- A cluster probability appears only for a matching fit with a consistent standard FSL report. The report’s extent, peak and coordinates must agree with the map. Missing, unsupported or conflicting reports leave the probability blank. The fourfold adjustment uses the **printed** probability for the EROS models and cannot recover unreported precision. OFC has no additional subscale correction.

Standard output is limited to group-level flags, status and qualifying probabilities. Keep optional `--details` output private. It goes to standard error and can include local paths. Never add raw outputs, local logs, design files or rosters to Git.

Explicit roots are searched recursively. `--under` can also discover likely study folders within six levels of selected storage roots. Discovery cannot guarantee coverage. Specify missing folders directly. Nested symlinks are skipped. ZIP and TAR inspection reads members in memory without extraction. The default limits are 16 GiB per archive and 8 MiB per candidate file. A warning flag indicates read or limit issues within the search. An absent match describes only the supplied search scope.
