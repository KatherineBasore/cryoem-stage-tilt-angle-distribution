#!/usr/bin/env python3
"""
Plot 2D Euler angle distributions (_rlnAngleRot vs. _rlnAngleTilt) grouped by
upstream CryoSPARC extraction job ID from a RELION .star file.

Designed for cryo-EM datasets converted from CryoSPARC to RELION via pyem's
`csparc2star.py`, where `_rlnImageName` retains the extraction job directory
(e.g., `000001@J577/extract/...`) corresponding to distinct stage-tilt collections.

Requirements:
    - Python 3.7+
    - matplotlib (optional; required only for saving the PNG figure)

Example Usage:
    python plot_rot_vs_tilt_by_job.py \
        --star run_data.star \
        --jobs J577:0_deg_tilt J579:10_deg_tilt J581:20_deg_tilt J588:30_deg_tilt J583:40_deg_tilt \
        --output rot_vs_tilt_heatmap.png
"""

import argparse
import re
from collections import defaultdict


def parse_job_mapping(job_args):
    """Parse CLI strings like 'J577:0_deg_tilt' into an ordered dictionary."""
    mapping = {}
    if not job_args:
        return mapping
    for item in job_args:
        if ":" not in item:
            raise ValueError(f"Invalid --jobs entry '{item}'. Expected format 'JOB_ID:Label' (e.g., J577:0_deg_tilt).")
        job_id, label = item.split(":", 1)
        mapping[job_id.strip()] = label.strip()
    return mapping


def plot_rot_vs_tilt_heatmap(
    star_path,
    job_labels=None,
    n_rot_bins=72,
    n_tilt_bins=36,
    plot_path="rot_vs_tilt_heatmap_by_tilt.png",
    log_scale=True,
    dpi=300,
):
    """Parse Euler angles per extraction job and generate 2D Rot vs. Tilt heatmaps."""
    if job_labels is None:
        job_labels = {}

    image_name_col = None
    rot_col = None
    tilt_col = None
    in_particles_loop = False

    # job_angles[job_id] = {"rot": [...], "tilt": [...]}
    job_angles = defaultdict(lambda: {"rot": [], "tilt": []})

    with open(star_path, "r") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue

            # Support both RELION 3.1+ (data_particles) and RELION 3.0 (data_)
            if stripped in ("data_particles", "data_"):
                in_particles_loop = True
                image_name_col = None
                rot_col = None
                tilt_col = None
                continue
            elif stripped.startswith("data_") and stripped not in ("data_particles", "data_"):
                in_particles_loop = False
                continue

            if not in_particles_loop:
                continue

            if stripped.startswith("_rln"):
                parts = stripped.split()
                col_idx = int(parts[1].lstrip("#")) - 1
                if parts[0] == "_rlnImageName":
                    image_name_col = col_idx
                elif parts[0] == "_rlnAngleRot":
                    rot_col = col_idx
                elif parts[0] == "_rlnAngleTilt":
                    tilt_col = col_idx
                continue

            if None not in (image_name_col, rot_col, tilt_col) and not stripped.startswith("loop_"):
                cols = stripped.split()
                if len(cols) > max(image_name_col, rot_col, tilt_col):
                    img_path = cols[image_name_col]
                    rot_val = ((float(cols[rot_col]) + 180.0) % 360.0) - 180.0
                    tilt_val = max(0.0, min(180.0, float(cols[tilt_col])))

                    match = re.search(r"(?:@|/)(J\d+)/", img_path)
                    job_id = match.group(1) if match else "Unknown"
                    job_angles[job_id]["rot"].append(rot_val)
                    job_angles[job_id]["tilt"].append(tilt_val)

    if not job_angles:
        print("No particles with _rlnAngleRot and _rlnAngleTilt found. Check your STAR file headers.")
        return

    all_jobs = list(job_labels.keys()) + [j for j in sorted(job_angles) if j not in job_labels]
    active_jobs = [j for j in all_jobs if len(job_angles[j]["rot"]) > 0]
    total_bins = n_rot_bins * n_tilt_bins

    print(f"Angular coverage summary ({n_rot_bins}x{n_tilt_bins} = {total_bins} total bins):")
    for job_id in active_jobs:
        rots = job_angles[job_id]["rot"]
        tilts = job_angles[job_id]["tilt"]
        occupied = set()
        for r, t in zip(rots, tilts):
            r_idx = min(int((r + 180.0) / (360.0 / n_rot_bins)), n_rot_bins - 1)
            t_idx = min(int(t / (180.0 / n_tilt_bins)), n_tilt_bins - 1)
            occupied.add((r_idx, t_idx))
        pct_cov = (len(occupied) / total_bins) * 100
        label = job_labels.get(job_id, job_id)
        print(f"  {job_id} ({label:15s}): {len(rots):7d} particles | {len(occupied):4d}/{total_bins} bins occupied ({pct_cov:4.1f}%)")

    try:
        import matplotlib.pyplot as plt
        from matplotlib.colors import LogNorm
    except ImportError:
        print("\nNote: matplotlib is not installed in this Python environment; skipping plot generation.")
        return

    all_rots = [r for j in active_jobs for r in job_angles[j]["rot"]]
    all_tilts = [t for j in active_jobs for t in job_angles[j]["tilt"]]
    panels = [(j, job_labels.get(j, j), job_angles[j]["rot"], job_angles[j]["tilt"]) for j in active_jobs]
    panels.append(("ALL", "Combined — All Stage Tilts", all_rots, all_tilts))

    rot_edges = [-180.0 + i * (360.0 / n_rot_bins) for i in range(n_rot_bins + 1)]
    tilt_edges = [i * (180.0 / n_tilt_bins) for i in range(n_tilt_bins + 1)]

    fig, axes = plt.subplots(len(panels), 1, figsize=(9, 3.0 * len(panels)), sharex=True, sharey=True)
    if len(panels) == 1:
        axes = [axes]

    for ax, (_, label, rots, tilts) in zip(axes, panels):
        norm = LogNorm(vmin=1) if log_scale else None
        h = ax.hist2d(
            rots,
            tilts,
            bins=[rot_edges, tilt_edges],
            cmap="viridis",
            norm=norm,
            cmin=1,
        )
        ax.axhline(90, color="red", linestyle="--", linewidth=0.9, alpha=0.8)
        ax.set_ylabel("rlnAngleTilt (°)")
        ax.set_title(f"{label} (n = {len(rots)})")
        ax.set_xlim(-180, 180)
        ax.set_ylim(0, 180)
        ax.set_xticks(range(-180, 181, 30))
        ax.set_yticks(range(0, 181, 30))

        cbar = fig.colorbar(h[3], ax=ax, pad=0.015)
        cbar.set_label("Particles (log)" if log_scale else "Particles")

    axes[-1].set_xlabel("rlnAngleRot (°)")
    plt.tight_layout()
    plt.savefig(plot_path, dpi=dpi)
    print(f"\nSaved 2D Rot vs. Tilt heatmaps to {plot_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Plot 2D _rlnAngleRot vs. _rlnAngleTilt heatmaps per CryoSPARC extraction job from a RELION STAR file."
    )
    parser.add_argument("-s", "--star", required=True, help="Path to input RELION .star file (e.g., run_data.star)")
    parser.add_argument(
        "-j",
        "--jobs",
        nargs="+",
        default=[],
        help="Optional mapping of CryoSPARC job IDs to plot titles, e.g., J577:0_deg_tilt J579:10_deg_tilt",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="rot_vs_tilt_heatmap_by_tilt.png",
        help="Output figure path (.png, .pdf, or .svg). Default: rot_vs_tilt_heatmap_by_tilt.png",
    )
    parser.add_argument("--rot-bins", type=int, default=72, help="Number of bins for Rot [-180, 180] (default: 72 = 5 deg)")
    parser.add_argument("--tilt-bins", type=int, default=36, help="Number of bins for Tilt [0, 180] (default: 36 = 5 deg)")
    parser.add_argument("--linear", action="store_true", help="Use linear particle counts instead of log color scale")
    parser.add_argument("--dpi", type=int, default=300, help="Output image resolution in DPI (default: 300)")

    args = parser.parse_args()
    job_mapping = parse_job_mapping(args.jobs)

    plot_rot_vs_tilt_heatmap(
        star_path=args.star,
        job_labels=job_mapping,
        n_rot_bins=args.rot_bins,
        n_tilt_bins=args.tilt_bins,
        plot_path=args.output,
        log_scale=not args.linear,
        dpi=args.dpi,
    )


if __name__ == "__main__":
    main()
