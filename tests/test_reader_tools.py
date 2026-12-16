"""Exercise the reader CLIs with synthetic data only.

Run from the repository root with the imaging dependencies installed:
    python -m unittest discover -s tests -v
"""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
from matplotlib.image import imread
import nibabel as nib
import numpy as np
from scipy.io import savemat


CODE_DIR = Path(__file__).resolve().parents[1] / "code"
METHODS = ("tik", "tiknn", "sp", "tv", "sens")


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write_labels(folder, compressed=False):
    folder.mkdir(parents=True)
    labels = np.zeros((5, 4, 3), dtype=np.uint8)
    labels[0, 0, 0] = 1
    labels[1:3, 1, 1:] = 1
    labels[0, 3, 1] = 2
    if compressed:
        labels[0, 0, 0] = 0
    for name, data in (("labels_4class", labels), ("breast_mask", np.ones_like(labels))):
        image = nib.Nifti1Image(data, np.diag([-1.0, 2.0, 3.0, 1.0]))
        image.header.set_xyzt_units("mm")
        nib.save(image, folder / (name + ".nii.gz"))


def write_optical_records(case):
    """Model the subset of MAT and HDF5 fields that the inspector reads."""
    dot = case / "DOT_Recon"
    (dot / "recon").mkdir(parents=True)
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]])
    elements = np.array([[1, 2, 3, 4], [2, 3, 4, 5]])
    mesh = dict(nodes=nodes, elements=elements)
    optics = {key: np.zeros(5) for key in
              ("node_mua", "node_musp", "node_tumor_frac", "node_vessel_frac")}
    savemat(dot / "mesh.mat", dict(M=mesh, coarse=mesh, optics=optics))
    savemat(dot / "select.mat", dict(S=dict(status="OK", final_variant="La"),
                                    keep_rows=[1, 0, 1]))
    savemat(dot / "forward_La.mat", dict(link=[[1, 1], [1, 2], [1, 3]],
                                        amp_hom=[1, 1, 2], amp_het=[2, 0, 1]))
    savemat(dot / "noise_La_0.01.mat", dict(amp_het_noisy=[2.02, 0, 0.99]))
    target = dot / "recon" / "recon_all.mat"
    with h5py.File(target, "w") as f:
        f["coarse_nodes"], f["coarse_elements"] = nodes.T, elements.T
        f["kept_rows"] = [1, 3]
        f["y"], f["y0"] = np.log([2.02, 0.495]), np.log([2.0, 0.5])
        refs = f.create_dataset("Asave", shape=(len(METHODS), 1), dtype=h5py.ref_dtype)
        for i, key in enumerate(METHODS):
            branch = f.create_group(key)
            refs[i, 0] = branch.ref
            branch["key"] = [ord(c) for c in key]
            if key == "tv":
                branch["kL"] = branch["lam_L"] = np.nan
                branch["tv_no_corner"] = 1
                continue
            branch["lams"] = [0.1, 1.0]
            branch["kL"], branch["lam_L"] = 2, 1.0
            x = np.arange(5) * 0.01
            branch["x_L"] = x
            branch["X"] = np.stack((x * 0, x)).astype(np.float32)
    return target


class ReaderTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        # A dummy ID in the directory format required by the table builder.
        self.case = self.work / "atlas" / "Good" / "DUKE_000"

    def cli(self, script, *args, error=None):
        result = subprocess.run(
            [sys.executable, str(CODE_DIR / script), *map(str, args)],
            cwd=self.work, text=True, capture_output=True,
            env=dict(os.environ, MPLCONFIGDIR=str(self.work / "mpl"), PYTHONUTF8="1"),
        )
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
        return result.stdout

    def test_report_filters_missing_values_and_duplicate_ids(self):
        csv_file = self.work / "input.csv"
        csv_file.write_text(
            "case_id,key,data,which,n_meas\n"
            "A,tik,noisy,L,2\nB,tik,noisy,L,6\nC,tik,noisy,L,NA\n"
            "A,tik,noisy,O,90\nA,tv,noisy,L,80\nA,tik,noisefree,L,70\n",
            encoding="utf-8",
        )
        self.cli("atlas_metrics.py", "report", csv_file, "--out", "report")
        row, = read_rows(self.work / "report" / "statistics.csv")
        self.assertEqual((row["n"], row["missing"]), ("2", "1"))
        self.assertEqual([float(row[k]) for k in ("min", "q1", "median", "q3", "max")],
                         [2, 3, 4, 5, 6])
        with csv_file.open("a", encoding="utf-8") as f:
            f.write("A,tik,noisy,L,2\n")
        self.cli("atlas_metrics.py", "report", csv_file, error="Duplicate case IDs")

    def test_build_volumes_retention_and_method_coverage(self):
        write_labels(self.case / "Segmentation")
        write_labels(self.case / "FEM_Compress", compressed=True)
        folder = self.case / "DOT_Recon" / "recon"
        folder.mkdir(parents=True)
        metrics = ("n_meas,n_coarse,n_fine,gap_mm,lambda,c2_rel_residual,c6_corr_tumor,"
                   "c6_corr_truth,c4_corr_vessel,c7_poscentroid_dist_mm,c7_peak_dist_mm,"
                   "c8_neg_frac").split(",")
        with (folder / "summary_rows.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["case_id", "which", "data", "key", *metrics])
            for method in METHODS:
                for choice in ("L", "O"):
                    writer.writerow([self.case.name, choice, "noisy", method, *([0] * len(metrics))])
        self.cli("atlas_metrics.py", "build", "atlas", "--out", "tables")
        row, = read_rows(self.work / "tables" / "cases.csv")
        self.assertAlmostEqual(float(row["ref_tumor_ml"]), 5 * 6 / 1000)
        self.assertAlmostEqual(float(row["ret_tumor"]), 4 / 5)
        self.assertEqual(row["ref_nipple_ml"], "")
        rows = read_rows(self.work / "tables" / "dot_metrics.csv")
        self.assertCountEqual((r["key"] for r in rows), METHODS)
        self.assertTrue(all(r["which"] == "L" for r in rows))

    def test_plot_chooses_first_slice_with_maximum_tumor_area(self):
        write_labels(self.case / "Segmentation")
        self.cli("plot_atlas_case.py", self.case, "--output", "images/plot.png")
        rgb = imread(self.work / "images" / "plot.png")[:, :, :3]
        # Slices 1 and 2 tie for maximum tumor area. Only slice 1 contains a vessel.
        # Exclude the color bar from this check by looking at the main plot.
        plot = rgb[:, :int(rgb.shape[1] * 0.7)]
        vessel_color = np.array([0x25, 0x5B, 0x85]) / 255
        self.assertTrue(np.any(np.all(np.isclose(plot, vessel_color), axis=-1)))

    def test_inspect_valid_records_and_wrong_lambda(self):
        recon = write_optical_records(self.case)
        stdout = self.cli("inspect_dot_case.py", self.case)
        self.assertIn("2 of 3 channels retained", stdout)
        self.assertIn("tv: no L-curve corner", stdout)
        self.assertIn("tik: lambda_L=1, MATLAB index 2/2", stdout)
        with h5py.File(recon, "r+") as f:
            f["tik/lam_L"][()] = 0.1
        self.cli("inspect_dot_case.py", self.case, error="Selected lambda differs")


if __name__ == "__main__":
    unittest.main()
