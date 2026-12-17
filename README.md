# Cryo-EM Stage-Tilt Euler Angle Distribution Plotter

A lightweight Python utility to inspect and visualize 2D Euler angle distributions (`_rlnAngleRot` vs. `_rlnAngleTilt`) grouped by upstream CryoSPARC extraction job ID from a RELION `.star` file.

This tool is designed for tilted cryo-EM datasets processed in CryoSPARC and converted to RELION via `pyem` (`csparc2star.py`), where `_rlnImageName` retains the parent extraction directory (e.g., `000001@J57/extract/...`) corresponding to distinct stage-tilt collections.

---

## Features

- **Zero-dependency STAR parsing:** Reads RELION 3.0 (`data_`) and RELION 3.1+ (`data_particles`) `.star` files using only the Python standard library.
- **Per-tilt angular coverage metrics:** Reports total particle counts and the fraction of occupied `5° × 5°` Euler angle bins for each extraction job in the terminal.
- **Publication-ready 2D heatmaps:** Generates multi-panel `Rot` vs. `Tilt` 2D histograms (with an automatic combined summary panel) at 300 DPI in `.png`, `.pdf`, or `.svg` format.

---

## Requirements

- Python 3.7+
- `matplotlib` *(optional; required only for saving figure files—terminal summaries run without external packages)*

---

## Usage

### Basic Command (Auto-detects CryoSPARC Job IDs)

```bash
python plot_rot_vs_tilt_by_job.py --star run_data.star
```

### Custom Stage-Tilt Labels & Output Path

Map each CryoSPARC extraction job ID (`J###`) to a descriptive panel title using `JOB_ID:Label`:

```bash
python plot_rot_vs_tilt_by_job.py \
    --star Refine3D/job20/run_data.star \
    --jobs J50:0_deg_tilt J51:10_deg_tilt J52:20_deg_tilt J53:30_deg_tilt J54:40_deg_tilt \
    --output rot_vs_tilt_heatmap.png
```

### Command-Line Options

| Flag | Description | Default |
| :--- | :--- | :--- |
| `-s`, `--star` | Path to input RELION `.star` file *(required)* | — |
| `-j`, `--jobs` | Space-separated `JOB_ID:Label` pairs for panel titles and ordering | Auto-detected |
| `-o`, `--output` | Output figure path (`.png`, `.pdf`, or `.svg`) | `rot_vs_tilt_heatmap_by_tilt.png` |
| `--rot-bins` | Number of bins across `_rlnAngleRot` `[-180°, 180°]` | `72` (`5°` bins) |
| `--tilt-bins` | Number of bins across `_rlnAngleTilt` `[0°, 180°]` | `36` (`5°` bins) |
| `--linear` | Plot linear particle counts instead of a logarithmic color scale | `False` (log scale) |
| `--dpi` | Output image resolution in DPI | `300` |

---

## Example Output

### Terminal Summary

Running the script prints a per-tilt breakdown of particle counts and occupied `5° × 5°` Euler angle bins directly to the terminal:

```text
Angular coverage summary (72x36 = 2592 total bins):
  J50 (0_deg_tilt     ):   45210 particles |  412/2592 bins occupied (15.9%)
  J51 (10_deg_tilt    ):   38940 particles |  685/2592 bins occupied (26.4%)
  J52 (20_deg_tilt    ):   41050 particles |  940/2592 bins occupied (36.3%)
  J53 (30_deg_tilt    ):   35620 particles | 1180/2592 bins occupied (45.5%)
  J54 (40_deg_tilt    ):   29880 particles | 1310/2592 bins occupied (50.5%)

Saved 2D Rot vs. Tilt heatmaps to rot_vs_tilt_heatmap.png
```

### Heatmap Figure

Once you upload a sample output image (e.g., `example_heatmap.png`) to your repository, replace this code block with `![Example Rot vs. Tilt Heatmap](example_heatmap.png)` to display it:

```markdown
![Example Rot vs. Tilt Heatmap](example_heatmap.png)
```

---

## Acknowledgments & Citation

If you use this script in your work, please cite this repository alongside **pyem** (Asarnow et al., Zenodo: `10.5281/zenodo.3576630`) and **RELION** (Scheres, *J. Struct. Biol.* 2012).

## License

This project is released under the MIT License.
