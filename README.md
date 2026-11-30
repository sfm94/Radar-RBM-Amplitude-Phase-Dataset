# Radar Amplitude–Phase Dataset Generation for RBM Detection

MATLAB code for preparing a two-channel radar dataset to distinguish **random body movement (RBM)** from **non-RBM** intervals during contactless respiratory monitoring. The workflow aligns 60 GHz FMCW radar measurements with an OptiTrack motion-capture reference, derives motion labels from OptiTrack signals, and extracts radar amplitude–phase tiles for machine-learning experiments.

This repository documents the preprocessing and labeling used in the associated RadarConf 2027 study. It does **not** contain the underlying participant recordings.

## Processing pipeline

1. Load the radar range–slow-time data and select the target range bin using the slow-time magnitude spectrum.
2. Compensate the offset in the complex I/Q trajectory using circle fitting and extract the radar amplitude and unwrapped phase.
3. Synchronize the radar phase with the OptiTrack chest-motion measurement.
4. Identify candidate movement intervals from OptiTrack signals and combine sensor-specific masks.
5. Split RBM and non-RBM intervals into non-overlapping tiles, resample each tile to 256 samples, and assemble two-channel inputs.
6. Export separate training and independent-test datasets, retaining tile metadata for later evaluation.

## Radar–OptiTrack synchronization

The radar and OptiTrack systems acquire measurements at different sampling frequencies: **50 Hz** for the radar slow-time signal and **120 Hz** for OptiTrack in the supplied script. The recordings therefore need temporal alignment before movement labels can be transferred to the radar timeline.

First, the unwrapped radar phase and OptiTrack chest-displacement signal are normalized. Their first-order temporal differences are then computed to emphasize changes associated with movement. The two derivative sequences are resampled to a common sampling frequency, and their cross-correlation is evaluated. The lag associated with the maximum correlation is converted into seconds and subsequently into an OptiTrack sample offset. The OptiTrack signals are shifted according to this estimated delay before motion segmentation and radar tile extraction.

Conceptually, for the resampled derivative signals $d_r[n]$ and $d_c[n]$, the estimated alignment lag is

$$
\hat{\ell}=\operatorname*{arg\,max}_{\ell}\;\operatorname{xcorr}(d_c,d_r)[\ell],
\qquad
\hat{\tau}=\frac{\hat{\ell}}{f_{\mathrm{common}}}.
$$

**Implementation note:** The supplied script applies the estimated offset by indexing the OptiTrack arrays from `round(delay_sec * Fs_opti)`. This assumes a valid positive offset; recordings producing zero or negative indices require explicit boundary/delay handling before running the script.

## OptiTrack-derived RBM labeling

Motion-related changes are examined in four OptiTrack measurements: **head, chest, right wrist, and left shoulder**. The intended detection procedure uses a robust, locally adaptive threshold on each sensor's motion signal rather than a single fixed amplitude threshold.

For an input signal $V[n]$ sampled at $f_{\mathrm{opt}}$, a five-second moving standard deviation is calculated:

$$
\sigma_{\mathrm{mov}}[n]=\operatorname{movstd}\!\left(V[n],\,w\right),
\qquad w\approx 5f_{\mathrm{opt}}.
$$

The local-variability threshold is then defined by

$$
m=\operatorname{median}(\sigma_{\mathrm{mov}}),\qquad
\mathrm{MAD}=\operatorname{median}\!\left(\left|\sigma_{\mathrm{mov}}-m\right|\right),
\qquad T=m+6\,\mathrm{MAD}.
$$

Samples for which $\sigma_{\mathrm{mov}}[n]>T$ are flagged as candidate movement. A **five-second morphological closing** operation merges nearby detections. The intended refinement also identifies connected components, excludes very short components, and optionally contracts each accepted region around its local maximum-variability point.

The recording-level RBM reference is formed by taking the logical **OR** of the **chest, right-wrist, and left-shoulder** masks. Although the head signal is inspected, it is **not included** in the final OR operation in the supplied script. Only RBM regions lasting at least **3 seconds** are kept for tile generation; non-RBM regions must last at least **5 seconds**.

### Important distinction between the algorithm description and current code

The current `detect_peaks_and_regions` function computes a list of components exceeding a one-second minimum and calculates regions contracted to $\pm0.3$ seconds around the local standard-deviation peak. **However, it does not reconstruct or overwrite the returned binary `mask` with those refined regions.** Thus, in the supplied code, the returned mask reflects the moving-standard-deviation threshold and morphological closing, **not the proposed component removal or shrinking**. Either update that function to return the reconstructed mask, or describe the currently implemented behavior in the paper. Do not claim that shrinking is already applied to the generated labels.

## Tile construction and exported variables

After temporal alignment and labeling, the code separates the recording into RBM and non-RBM regions. It chooses the tile duration using the shortest retained RBM region (minus a 0.5-second safety margin, with a minimum duration of 2 seconds) and divides both classes into **non-overlapping** tiles. Each tile is then independently resampled to a **fixed length of 256 samples**.

Each input example has shape **256 × 2**:

| Channel | Signal |
| --- | --- |
| 1 | Radar amplitude following I/Q circle compensation |
| 2 | Unwrapped radar phase with the per-tile mean subtracted |

**The 256-sample length is the model input length after resampling.** It does not imply that every original tile lasts `256/50 = 5.12` seconds. Use the original tile timestamps in `meta_*` to determine physical duration.

The current script assigns recordings 1–4 to training and recordings 5–6 to independent testing, and saves:

```text
RBM_Amplitude_Phase_dataset_train.mat
  X_train     [N_train x 256 x 2]
  Y_train     [N_train x 1]          0 = non-RBM, 1 = RBM
  meta_train  [struct array]         timing, phase, amplitude, label,
                                     source-file ID, chest reference, etc.

RBM_Amplitude_Phase_dataset_test.mat
  X_test      [N_test x 256 x 2]
  Y_test      [N_test x 1]
  meta_test   [struct array]
```

## Requirements and running the code

- MATLAB with toolboxes supporting `resample`, `xcorr`, `findpeaks`, `movstd`, `bwconncomp`, `imclose`, and `regionprops` (notably Signal Processing and Image Processing Toolboxes).
- The original radar, OptiTrack, and PSG/timeline files in the folder structure expected by the script.
- Any project-specific helper functions required by the script, including `phaseDemodulation`; make these available on the MATLAB path or document their external source.

1. Download `RBM_Amplitude_Phase_Dataset_Generation.m` and inspect its top-level configuration.
2. Set `searchPath` to your own local data directory; remove the original author's hard-coded local path before publishing.
3. Confirm the folder structure, recording identifiers, synchronization offset, and required helper functions.
4. Run the script in MATLAB. The two dataset `.mat` files are written to the current working directory.

## Reproducibility and data-access notes

- The original raw recordings and participant information are **not** included in this repository. Access depends on the study's data-sharing and ethics permissions.
- The OptiTrack-derived labels are formed using a motion-detection heuristic and are not manually verified frame-by-frame annotations.
- A tile receives **one class label**, not a dense per-sample segmentation mask. A mask reconstructed later by voting over tile predictions must not be described as a direct, high-resolution OptiTrack annotation.
- The two test recordings should remain excluded from parameter fitting and model selection when reporting an independent evaluation.
- Before releasing a reproducible version, verify synchronization in all recordings and fix the mask-refinement discrepancy described above.

## Citing the code

If you use this workflow, cite the associated conference paper and the tagged GitHub/archived release of this repository. Add the final repository URL, release version, and (if available) a Zenodo DOI when publishing.

## License

Add a license only after confirming the code's ownership and any University of Luxembourg or project-specific release requirements.
