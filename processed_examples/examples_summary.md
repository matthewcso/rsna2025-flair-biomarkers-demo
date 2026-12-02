# Processed Public FLAIR Examples — MAD/MII, SynthSeg 2.0 & ANTs SyN Atlas Registration

Each scan directory (`processed_examples/<scan_id>/`) contains canonical RAS NIfTI volumes (`_FLAIR`, `_MAD`, `_MII`, `_synthseg_labels`, `_atlas_labels`), a 3x3 multi-planar scrolling GIF (`[Axial, Coronal, Sagittal] x [FLAIR, MAD, MII]`), and a 5x3 static methodology figure.

| Scan ID   | Source                         | Shape (Zooms mm)            | SynthSeg Hipp Vox (L/R)   | Atlas Hipp Vox (L/R)   |   Hipp Dice |   Hipp MAD Mean |   Hipp MII Mean | WB MAD / MII   |   Runtime (s) |
|:----------|:-------------------------------|:----------------------------|:--------------------------|:-----------------------|------------:|----------------:|----------------:|:---------------|--------------:|
| sub-01    | OpenNeuro ds003592 (Y, 21y, F) | 256x256x46 (0.84x0.84x3.00) | 2084/2000                 | 1709/1694              |       0.688 |          37.823 |           95.74 | 53.49 / 124.2  |           0.4 |
| sub-02    | OpenNeuro ds003592 (O, 73y, F) | 256x256x42 (0.84x0.84x3.00) | 1515/1532                 | 1397/1458              |       0.636 |          47.721 |           97.69 | 64.06 / 126.4  |           0.4 |
| sub-03    | OpenNeuro ds003592 (O, 77y, F) | 256x256x42 (0.84x0.84x3.00) | 1844/1854                 | 1529/1697              |       0.689 |          37.012 |          107.59 | 55.81 / 125.7  |           0.4 |
