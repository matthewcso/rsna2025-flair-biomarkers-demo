# FLAIR Biomarker Extraction Pipeline for Alzheimer's Disease and Vascular Dementia Demo

**Radiological Society of North America (RSNA 2025)**  
**2025-12-01 | Conference presentation**  
**Contributors:** Matthew C So; Sandra E. Black; Pejman Jabehdar Maralani; April Khademi

> **AI-Generated Refactoring & Demo Disclaimer:** The README, refactored minimal extraction code, processed public MRI examples, and interactive browser-based 3-plane NiiVue web demo in this repository were AI-generated and may contain errors. All visual examples use public MRI scans from OpenNeuro (`ds003592`).

---

## Visual Examples (`processed_examples/`)

Three public 3D FLAIR scans from OpenNeuro `ds003592` (`sub-01`, `sub-02`, `sub-03`) are included with precomputed Macrostructural Damage (MAD), Microstructural Integrity (MII), SynthSeg 2.0 labels, ANTs SyN Harvard-Oxford atlas labels, and **3×3 scrolling multi-planar GIFs** (`[Axial, Coronal MPR, Sagittal MPR] × [FLAIR, MAD, MII]`):

| `sub-01` (21y F) | `sub-02` (73y F) | `sub-03` (77y F) |
| :---: | :---: | :---: |
| ![sub-01 3x3 Scrolling FLAIR MAD MII](processed_examples/sub-01/sub-01_3x3_flair_mad_mii_scroll.gif) | ![sub-02 3x3 Scrolling FLAIR MAD MII](processed_examples/sub-02/sub-02_3x3_flair_mad_mii_scroll.gif) | ![sub-03 3x3 Scrolling FLAIR MAD MII](processed_examples/sub-03/sub-03_3x3_flair_mad_mii_scroll.gif) |

### 5-Modality × 3-Plane Methodology Comparison (`sub-01`)

![sub-01 5x3 Methodology Sheet](processed_examples/sub-01/sub-01_methodology_5x3.png)

---

## Interactive 3-Plane Web Viewer (GitHub Pages)

**Live Demo:** https://matthewcso.github.io/rsna2025-flair-biomarkers-demo/

The interactive WebGL2 viewer in `docs/index.html` is built with open-source [NiiVue](https://github.com/niivue/niivue) (`docs/vendor/niivue/niivue.umd.js`, BSD-2-Clause) and supports:

- **MPR + 3D Default View (Axial on narrow screens) + Coronal / Sagittal / Multiplanar Switching**
- **Click+Drag Slice Scrolling:** Left-drag up/down (or touch-drag, or mouse wheel) scrolls through slices; a simple click inspects a voxel, and right-drag adjusts contrast
- **Persistent FLAIR Base + Selectable Overlays:** `MAD` (default, 40% overlay opacity), `MII`, `SynthSeg Labels`, and `Atlas Labels`
- **Client-Side 3D MAD/MII Generation:** Drag-and-drop or upload any local `.nii` / `.nii.gz` FLAIR scan directly in the browser with **Axial slices only (default, 3× faster)** or **Full 3-plane averaged** computation and instant **`Recompute for 3-planes`** / **`Recompute axial only`** switching

### Preview Locally

```bash
python -m http.server 8765 --directory docs
# Open http://localhost:8765/
```

---

## Background & Rationale

Dementias are neurodegenerative conditions characterized by impairments in cognitive function that affect activities of daily living. Alzheimer's disease (AD) is the most common form of dementia, associated with amyloid-beta deposition and memory impairment along a clinical spectrum that includes mild cognitive impairment (MCI). Vascular dementia is the second most common form of dementia, characterized by stepwise functional decline secondary to cerebrovascular insults, and frequently co-occurs with AD pathology as mixed AD and vascular dementia (vAD).

Although neuroimaging is routinely acquired in clinical dementia workups, conventional visual assessment primarily excludes reversible causes or relies on late-stage atrophy markers such as hippocampal volume loss and ventricular enlargement. Because Fluid-Attenuated Inversion Recovery (FLAIR) MRI is widely acquired in routine neurological protocols, automated biomarker extraction from FLAIR offers a practical pathway to probe both **macrostructural** and **microstructural** tissue integrity without requiring specialized research sequences.

Previous whole-brain FLAIR texture frameworks focused on normal-appearing brain matter (NABM). This pipeline combines **voxel-wise anatomical parcellation** (SynthSeg 2.0 or nonlinear atlas registration) with **3D slicewise texture mapping** and **regional intensity statistics** to capture spatially localized tissue changes across white matter and subcortical grey matter structures such as the hippocampus.

---

## Methodology Overview

1. **Intensity Normalization & Anatomical Parcellation:**
   - Input 3D FLAIR volumes are oriented to canonical RAS space and parcellated into anatomical regions of interest (ROIs) using SynthSeg 2.0 (contrast-agnostic 3D U-Net) or ANTs SyN nonlinear registration of the Harvard-Oxford Subcortical Atlas.
   - Intracranial brain masks zero out non-brain background voxels, and intensities are z-score standardized prior to texture computation.
2. **Macrostructural Damage (MAD):**
   - Computed over each 3×3 neighborhood using the Mantel spatial gradient statistic:
     $$\mathrm{MAD} = \sum_{i=1}^{N}\sum_{j=1}^{N} W_{ij} U_{ij}$$
     where $W_{ij}$ is the absolute intensity difference between neighboring pixels and $U_{ij}$ is their Euclidean spatial distance. Low MAD values indicate homogeneous tissue, whereas elevated MAD highlights structural boundaries and focal microangiopathic white matter changes.
3. **Microstructural Integrity (MII):**
   - Computed over each 3×3 neighborhood using Local Binary Patterns (LBP):
     $$\mathrm{MII} = \sum_{i=1}^{P} s(I_p - I_c) 2^i, \quad s(x) = \begin{cases} 1 & x > 0 \\ 0 & \text{otherwise} \end{cases}$$
     Previously shown to inversely correlate with diffusion MRI mean diffusivity (MD), lower white matter MII reflects reduced structural barriers to water diffusion.
4. **3-Plane vs. Axial-Only Reconstruction:**
   - Texture maps can be computed slicewise along axial, coronal MPR, and sagittal MPR planes and averaged voxel-wise, or computed along **axial slices only** (3× faster, matching native axial FLAIR acquisition) for rapid browser or workstation screening.
5. **Per-ROI Biomarker Extraction:**
   - For each anatomical ROI, the pipeline extracts mean MAD, mean MII, FLAIR summary statistics (mean, standard deviation, skewness, kurtosis), and regional volume relative to intracranial volume.

---

## Minimal Python Extraction Pipeline

Install minimal dependencies and run MAD/MII extraction on any 3D FLAIR NIfTI volume:

```bash
pip install -r requirements.txt
python extract_flair_mad_mii.py --input path/to/flair.nii.gz --out-dir out/ --axial-only
```

Omit `--axial-only` to average across axial, coronal, and sagittal planes, and pass `--labels path/to/parcellation.nii.gz` to export per-ROI texture, summary statistical, and volumetric features (`*_roi_features.csv`).
