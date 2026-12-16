"""Compute solvent accessibility on a simulated globular chain and check what
the numerical integration actually costs. Writes figures/demo.png and
results/summary.csv."""
import os
import time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from sasa import (simulate_backbone, shrake_rupley, relative_sasa,
                  neighbour_count, sphere_points, RESIDUE_RADIUS)

SEED = 4
N_RES = 100
POINT_COUNTS = [20, 60, 120, 240, 480, 960]
REFERENCE_POINTS = 6000
PROBES = [1.0, 1.4, 2.0, 3.0]


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    coords = simulate_backbone(rng, N_RES)
    aa = sorted(RESIDUE_RADIUS)
    sequence = "".join(rng.choice(aa, size=N_RES))
    radii = np.array([RESIDUE_RADIUS[c] for c in sequence])

    reference = shrake_rupley(coords, radii, n_points=REFERENCE_POINTS)
    rel = relative_sasa(reference, radii)
    neighbours = neighbour_count(coords)

    rows = []
    for n in POINT_COUNTS:
        t0 = time.perf_counter()
        s = shrake_rupley(coords, radii, n_points=n)
        ms = (time.perf_counter() - t0) * 1e3
        err = s - reference
        rows.append(dict(table="convergence", n_points=n, runtime_ms=ms,
                         total_sasa=float(s.sum()),
                         total_error_pct=float(abs(s.sum() - reference.sum())
                                               / reference.sum() * 100),
                         per_residue_rms_error=float(np.sqrt((err ** 2).mean())),
                         per_residue_max_error=float(np.abs(err).max())))
    conv = pd.DataFrame(rows)

    rows = []
    for probe in PROBES:
        s = shrake_rupley(coords, radii, probe=probe, n_points=960)
        r = relative_sasa(s, radii, probe=probe)
        rows.append(dict(table="probe", probe_radius=probe,
                         total_sasa=float(s.sum()),
                         buried_fraction=float((r < 0.25).mean())))
    probe_df = pd.DataFrame(rows)

    rho = float(spearmanr(reference, neighbours).statistic)
    pd.concat([conv, probe_df,
               pd.DataFrame([dict(table="proxy", spearman_sasa_vs_neighbours=rho,
                                  buried_fraction=float((rel < 0.25).mean()),
                                  total_sasa=float(reference.sum()))])],
              ignore_index=True).to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    ax.fill_between(np.arange(N_RES), rel, color="#4C72B0", alpha=0.45)
    ax.plot(rel, color="#1f3d6b", lw=1)
    ax.axhline(0.25, color="#C44E52", ls="--", lw=1)
    ax.text(1, 0.27, "buried, by convention", color="#C44E52", fontsize=8)
    ax.set_xlabel("Residue")
    ax.set_ylabel("Relative SASA")
    ax.set_title(f"{(rel < 0.25).mean()*100:.0f}% of residues are buried")
    ax.grid(alpha=0.3)

    ax = axes[1]
    ax.loglog(conv.n_points, conv.per_residue_rms_error, "o-",
              label="per-residue RMS error")
    ax.loglog(conv.n_points, conv.total_error_pct, "s-",
              label="error in the total (%)")
    ax.set_xlabel("Test points per sphere")
    ax.set_ylabel(r"Error ($\AA^2$, or %)")
    ax.set_title("The total converges long before the residues do")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    ax2 = ax.twinx()
    ax2.plot(conv.n_points, conv.runtime_ms, ":", color="grey")
    ax2.set_ylabel("runtime (ms)", color="grey")
    ax2.tick_params(axis="y", labelcolor="grey")

    ax = axes[2]
    ax.scatter(neighbours, reference, s=18, alpha=0.7, color="#55A868")
    ax.set_xlabel("Residues within 10 A")
    ax.set_ylabel(r"SASA ($\AA^2$)")
    ax.set_title(f"The cheap proxy: Spearman {rho:.2f}")
    ax.grid(alpha=0.3)

    fig.suptitle("Solvent accessibility is a numerical integral, with all that implies",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(conv.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(probe_df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nreference ({REFERENCE_POINTS} points): total SASA "
          f"{reference.sum():.1f} A^2, {(rel < 0.25).mean()*100:.0f}% buried")
    print(f"Spearman SASA vs neighbour count: {rho:.3f}")


if __name__ == "__main__":
    main()
