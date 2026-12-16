"""Plot a slice from the reference segmentation of one Breast Optical Atlas case.

Install the dependencies with: python -m pip install nibabel numpy matplotlib
Example: python plot_atlas_case.py Publish_data/Good/DUKE_001 --output case.png
"""

import argparse
from pathlib import Path

import matplotlib
import nibabel as nib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path, help="Case folder containing Segmentation/")
    parser.add_argument("--output", type=Path, required=True, help="Output PNG path")
    args = parser.parse_args()

    path = args.case_dir / "Segmentation" / "labels_4class.nii.gz"
    image = nib.load(path)
    labels = np.asarray(image.dataobj)
    if labels.ndim != 3 or not np.isin(labels, [0, 1, 2, 3]).all():
        parser.error(f"Expected a 3D reference label map with codes 0–3: {path}")
    tumor_area = (labels == 1).sum(axis=(0, 1))
    if tumor_area.max() == 0:
        parser.error(f"No tumor voxels found in {path}")
    # First native slice with the largest tumor cross-section.
    k = int(tumor_area.argmax())
    sx, sy = image.header.get_zooms()[:2]

    fig, ax = plt.subplots(figsize=(6, 5), layout="constrained")
    colors = ListedColormap(["#f5f4f0", "#d48600", "#255b85", "#8d5382"])
    plane = ax.imshow(labels[:, :, k].T, origin="lower", interpolation="nearest",
                      aspect=sy / sx, cmap=colors, vmin=-0.5, vmax=3.5)
    ax.set_title(f"{args.case_dir.name}  |  Reference labels, native slice {k} (zero-based)")
    ax.set(xlabel="Voxel index i", ylabel="Voxel index j")
    key = fig.colorbar(plane, ax=ax, ticks=[0, 1, 2, 3], shrink=0.72)
    key.set_ticklabels(["Unassigned", "Tumor", "Vessel", "Nipple"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, format="png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
