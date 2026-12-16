# Shrake-Rupley Solvent Accessibility

> Solvent accessibility is not measured, it is integrated numerically. Two defensible settings change which residues count as buried by a factor of two.

## Demo Output

![Demo](figures/demo.png)

Produced from a simulated globular chain by `demo.py`: relative accessibility along the sequence, how the integration error falls with the number of test points, and how well a cheap neighbour count stands in for the real calculation.

## Why This Exists

"Buried" and "exposed" are used as if they were observations. They are the output of an algorithm with two free parameters — the probe radius and the number of test points — and a threshold convention on top. Shrake-Rupley is ten lines of NumPy, so there is no excuse for treating it as a black box. This repo implements it and measures what each choice costs.

## How It Works

| Function | What it does |
|----------|--------------|
| `sphere_points` | Golden-angle spiral: n evenly spaced points on a sphere, deterministic rather than Monte Carlo |
| `shrake_rupley` | For each atom, keeps the test points on its expanded sphere that no neighbour buries |
| `relative_sasa` | The same area as a fraction of that sphere alone in solution |
| `neighbour_count` | The cheap proxy — residues within 10 Å |
| `RESIDUE_RADIUS` | Residue volumes (Zamyatnin) turned into equivalent sphere radii, so a C-alpha model has one defensible number per residue |

## Results

100 residues, probe 1.4 Å, compared against a 6,000-point reference (total 7,462 Å², 37% buried):

| Test points | total SASA | error in the total | per-residue RMS error | worst residue | runtime |
|-------------|-----------|--------------------|-----------------------|---------------|---------|
| 20  | 7,601 | 1.86% | 9.51 Å² | 31.4 Å² | 1.5 ms |
| 60  | 7,499 | 0.49% | 5.75 Å² | 16.1 Å² | 2.1 ms |
| 120 | 7,473 | 0.15% | 3.23 Å² | 8.1 Å²  | 3.0 ms |
| 240 | 7,453 | 0.11% | 2.02 Å² | 7.7 Å²  | 4.9 ms |
| 960 | 7,454 | 0.11% | 0.73 Å² | 2.0 Å²  | 15.4 ms |

The total is accurate to half a percent with 60 points, because per-residue errors cancel. The residues themselves are not: at 60 points one residue is wrong by 16 Å², which is the difference between buried and exposed. If you report a total, 60 points is plenty. If you threshold per residue — which is what everyone actually does — it is not.

The probe radius matters more than any of that:

| Probe radius | total SASA | fraction buried |
|--------------|-----------|-----------------|
| 1.0 Å | 7,350 | 31% |
| 1.4 Å | 7,454 | 37% |
| 2.0 Å | 7,549 | 52% |
| 3.0 Å | 7,469 | 77% |

The total barely moves. The buried fraction goes from 31% to 77%. A larger probe cannot reach into crevices, so surface that was accessible to water stops being accessible — the same structure, two and a half times as much burial, and the headline number that would have caught it stays flat.

The neighbour-count proxy correlates at Spearman -0.62. Good enough to rank residues roughly, nowhere near good enough to replace the integral.

## When NOT to Use This

- **Real structures.** This is a C-alpha model with one sphere per residue. Use FreeSASA, DSSP or Biopython's `ShrakeRupley` on all atoms; side chains are most of the surface.
- **Relative accessibility against published thresholds.** Normalising needs per-residue maxima measured the same way (Tien et al. 2013), not the sphere-alone approximation used here.
- **Buried-surface-area calculations on complexes.** Those subtract two large numbers, so the per-residue error above propagates straight into the answer. Raise the point count.
- **Anything with ligands, waters or ions present.** They occlude surface, and omitting them inflates accessibility.

## The Uncomfortable Truth

Every paper reporting "buried residues" has silently chosen a probe radius, a point count, a radius set and a threshold. Only the threshold is ever mentioned. The probe radius alone moves the buried fraction here from 31% to 77%, and the total surface area — the number most likely to be reported as a sanity check — barely moves while it happens.

## Further Reading

- Lee B. & Richards F. M. "The interpretation of protein structures: estimation of static accessibility." Journal of Molecular Biology (1971).
- Zamyatnin A. A. "Protein volume in solution." Progress in Biophysics and Molecular Biology (1972).
- Shrake A. & Rupley J. A. "Environment and exposure to solvent of protein atoms. Lysozyme and insulin." Journal of Molecular Biology (1973).
- Tien M. Z., Meyer A. G., Sydykova D. K., Spielman S. J. & Wilke C. O. "Maximum allowed solvent accessibilities of residues in proteins." PLoS ONE (2013).
- Mitternacht S. "FreeSASA: an open source C library for solvent accessible surface area calculations." F1000Research (2016).
