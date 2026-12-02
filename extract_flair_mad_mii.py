#!/usr/bin/env python3
"""Minimal standalone FLAIR MAD & MII 3D texture extraction pipeline (RSNA 2025 Demo).

Computes skull-stripped z-scored FLAIR, 3D Macrostructural Damage (MAD), and
Microstructural Integrity (MII) texture maps (axial-only or full 3-plane averaged),
and optionally extracts per-ROI texture, summary statistical, and volumetric features
when a parcellation label NIfTI is supplied.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Callable, Sequence

import nibabel as nib
import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view
from scipy import ndimage
from scipy.stats import kurtosis as scipy_kurtosis, skew as scipy_skew

_OFFSET_X = np.array([-1, -1, -1, 0, 0, 0, 1, 1, 1], dtype=np.float32)
_OFFSET_Y = np.array([-1, 0, 1, -1, 0, 1, -1, 0, 1], dtype=np.float32)
_MANTEL_W = np.sqrt(
    (_OFFSET_X[:, None] - _OFFSET_X[None, :]) ** 2
    + (_OFFSET_Y[:, None] - _OFFSET_Y[None, :]) ** 2
).astype(np.float32)


def _shift_2d(array: np.ndarray, offset: Sequence[int], constant_values: float = 0.0) -> np.ndarray:
    dy, dx = int(offset[0]), int(offset[1])
    out = np.full_like(array, fill_value=constant_values)
    dst_y, src_y = (slice(dy, None), slice(0, -dy)) if dy > 0 else ((slice(0, dy), slice(-dy, None)) if dy < 0 else (slice(None), slice(None)))
    dst_x, src_x = (slice(dx, None), slice(0, -dx)) if dx > 0 else ((slice(0, dx), slice(-dx, None)) if dx < 0 else (slice(None), slice(None)))
    out[dst_y, dst_x] = array[src_y, src_x]
    return out


def compute_mad_2d(img: np.ndarray) -> np.ndarray:
    """Compute 2D Macrostructural Damage (MAD) texture map via 3x3 Mantel statistic."""
    arr = np.asarray(img, dtype=np.float32)
    if arr.shape[0] < 3 or arr.shape[1] < 3 or np.all(arr == 0):
        return np.zeros_like(arr, dtype=np.float32)
    neighbors = np.stack(
        [_shift_2d(arr, (dx, dy), constant_values=np.nan) for dx in (-1, 0, 1) for dy in (-1, 0, 1)],
        axis=0,
    )
    m2 = np.zeros(arr.shape, dtype=np.float32)
    for p in range(9):
        for q in range(p + 1, 9):
            m2 += (2.0 * float(_MANTEL_W[p, q])) * np.abs(neighbors[p] - neighbors[q])
    m2[~np.isfinite(m2)] = 0.0
    return m2


def compute_mii_2d(img: np.ndarray) -> np.ndarray:
    """Compute 2D Microstructural Integrity (MII) local binary pattern texture map."""
    arr = np.asarray(img, dtype=np.float32)
    if arr.shape[0] < 3 or arr.shape[1] < 3:
        return np.zeros_like(arr, dtype=np.float32)
    mx = float(np.max(arr))
    if mx != 0.0:
        arr = arr / mx
    patches = sliding_window_view(arr, (3, 3))
    center = patches[:, :, 1:2, 1:2]
    check = (patches > center).astype(np.float32)
    weights = np.array([[1, 2, 4], [128, 0, 8], [64, 32, 16]], dtype=np.float32)
    decimal_val = np.einsum("ijab,ab->ij", check, weights)
    return np.pad(decimal_val, pad_width=1, mode="constant", constant_values=0.0)


def apply_slicewise_3d(volume: np.ndarray, fn: Callable[[np.ndarray], np.ndarray], *, axial_only: bool = False) -> np.ndarray:
    """Apply a 2D texture function axially or averaged across sagittal, coronal, and axial planes."""
    vol = np.asarray(volume, dtype=np.float32)
    acc = np.zeros_like(vol, dtype=np.float32)
    for k in range(vol.shape[2]):
        acc[:, :, k] += fn(vol[:, :, k])
    if axial_only:
        return acc
    for i in range(vol.shape[0]):
        acc[i, :, :] += fn(vol[i, :, :])
    for j in range(vol.shape[1]):
        acc[:, j, :] += fn(vol[:, j, :])
    return acc / np.float32(3.0)


def compute_brain_mask(flair_vol: np.ndarray) -> np.ndarray:
    """Build a foreground brain mask when no anatomical segmentation mask is supplied."""
    pos = flair_vol[flair_vol > 0]
    if pos.size == 0:
        return np.zeros(flair_vol.shape, dtype=bool)
    thresh = max(float(np.percentile(pos, 25)) * 0.45, float(np.max(pos)) * 0.06)
    mask = ndimage.binary_opening(flair_vol > thresh, iterations=1)
    labeled, n_comp = ndimage.label(mask)
    if n_comp > 0:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        mask = labeled == int(np.argmax(sizes))
    return ndimage.binary_fill_holes(mask).astype(bool)


def extract_roi_features(flair_norm: np.ndarray, mad: np.ndarray, mii: np.ndarray, labels: np.ndarray, mask: np.ndarray) -> pd.DataFrame:
    """Extract per-ROI texture, summary statistical, and relative volumetric biomarkers."""
    icv = max(int(np.sum(mask)), 1)
    rows = []
    for lid in np.unique(labels):
        lid_i = int(lid)
        if lid_i == 0:
            continue
        roi = labels == lid_i
        nvox = int(np.sum(roi))
        f_roi = flair_norm[roi]
        std_val = float(np.std(f_roi))
        rows.append(
            {
                "label_id": lid_i,
                "nvox": nvox,
                "volume_icv_ratio": nvox / icv,
                "mad_mean": float(np.mean(mad[roi])),
                "mii_mean": float(np.mean(mii[roi])),
                "flair_mean": float(np.mean(f_roi)),
                "flair_std": std_val,
                "flair_skew": float(scipy_skew(f_roi)) if std_val > 0 else 0.0,
                "flair_kurt": float(scipy_kurtosis(f_roi)) if std_val > 0 else 0.0,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract 3D FLAIR MAD & MII texture maps.")
    parser.add_argument("--input", required=True, help="Path to input 3D FLAIR (.nii or .nii.gz).")
    parser.add_argument("--out-dir", required=True, help="Output directory for MAD/MII NIfTIs.")
    parser.add_argument("--labels", default=None, help="Optional anatomical segmentation NIfTI (.nii.gz).")
    parser.add_argument("--axial-only", action="store_true", help="Compute MAD/MII on axial slices only (3x faster).")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    img = nib.as_closest_canonical(nib.load(args.input))
    raw = np.asarray(img.get_fdata(), dtype=np.float32)
    if raw.ndim == 4:
        raw = raw[..., 0]

    labels = None
    if args.labels:
        lbl_img = nib.as_closest_canonical(nib.load(args.labels))
        labels = np.rint(lbl_img.get_fdata()).astype(np.int32)
        mask = ndimage.binary_fill_holes(labels > 0)
    else:
        mask = compute_brain_mask(raw)

    masked = np.where(mask, raw, 0.0).astype(np.float32)
    std = float(np.std(masked))
    flair_norm = ((masked - float(np.mean(masked))) / std).astype(np.float32) if std > 0 else np.zeros_like(masked)

    mad = apply_slicewise_3d(flair_norm, compute_mad_2d, axial_only=args.axial_only) * mask
    mii = apply_slicewise_3d(flair_norm, compute_mii_2d, axial_only=args.axial_only) * mask

    stem = Path(args.input).name.replace(".nii.gz", "").replace(".nii", "")
    nib.save(nib.Nifti1Image(mad, img.affine), str(out_dir / f"{stem}_MAD.nii.gz"))
    nib.save(nib.Nifti1Image(mii, img.affine), str(out_dir / f"{stem}_MII.nii.gz"))
    if labels is not None:
        df = extract_roi_features(flair_norm, mad, mii, labels, mask)
        df.to_csv(out_dir / f"{stem}_roi_features.csv", index=False)
    print(f"Saved MAD and MII outputs to {out_dir}")


if __name__ == "__main__":
    main()
