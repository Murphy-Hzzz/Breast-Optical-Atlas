"""Read one released optical case and check the recorded 1% noise reconstruction.

Usage: python inspect_dot_case.py /path/to/Good/DUKE_001
Dependencies: numpy scipy h5py. Reads the stored outputs without running a solver.
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat


def check(ok, message):
    if not ok:
        raise ValueError(message)


def inspect(case):
    d = case / "DOT_Recon"
    sel = loadmat(d / "select.mat", simplify_cells=True)
    status = sel["S"]
    check(status["status"] == "OK", "Channel selection is incomplete")
    variant = status["final_variant"]
    check(variant == "La", "This example expects the released La layout")
    model = loadmat(d / "mesh.mat", simplify_cells=True)
    fine, coarse, optics = model["M"], model["coarse"], model["optics"]
    for name, grid in [("Forward", fine), ("Inverse", coarse)]:
        xyz, tet = grid["nodes"], grid["elements"]
        check(xyz.ndim == 2 and xyz.shape[1] == 3, "Invalid coordinates")
        check(tet.ndim == 2 and tet.shape[1] == 4, "Invalid tetrahedra")
        check(1 <= tet.min() and tet.max() <= len(xyz), "Invalid 1-based connectivity")
        print(f"{name}: {len(xyz):,} nodes, {len(tet):,} tetrahedra")
        # Use tet.astype(np.int64) - 1 to index xyz in Python.
    for key in ["node_mua", "node_musp", "node_tumor_frac", "node_vessel_frac"]:
        check(optics[key].size == len(fine["nodes"]), "Wrong field size: " + key)

    fwd = loadmat(d / f"forward_{variant}.mat", simplify_cells=True)
    noisy = loadmat(d / f"noise_{variant}_0.01.mat", simplify_cells=True)
    raw = np.ravel(sel["keep_rows"])
    check(np.isin(raw, [0, 1]).all(), "Expected a logical mask")
    keep = raw.astype(bool)
    check(keep.size == len(fwd["link"]) and keep.any(), "Invalid channel mask")
    signals = [np.ravel(v)[keep] for v in
               (fwd["amp_hom"], fwd["amp_het"], noisy["amp_het_noisy"])]
    check(all(np.isfinite(v).all() and (v > 0).all() for v in signals),
          "Invalid amplitude on a retained channel")
    hom, het, obs = signals
    y, y0 = np.log(obs / hom), np.log(het / hom)
    print(f"{case.name}: {y.size:,} of {keep.size:,} channels retained")
    # MATLAB 7.3 arrays expose reversed dimensions through h5py.
    with h5py.File(d / "recon" / "recon_all.mat", "r") as h:
        np.testing.assert_array_equal(np.flatnonzero(keep) + 1, h["kept_rows"][()].ravel())
        np.testing.assert_array_equal(coarse["nodes"], h["coarse_nodes"][()].T)
        np.testing.assert_array_equal(coarse["elements"], h["coarse_elements"][()].T)
        for name, values in [("y", y), ("y0", y0)]:
            stored = h[name][()].ravel()
            np.testing.assert_allclose(values, stored, rtol=1e-12, atol=1e-12)
            print(f"{name} max absolute difference: {np.max(abs(values - stored)):.3g}")
        methods = {}
        for ref in h["Asave"][()].ravel():
            branch = h[ref]
            key = "".join(chr(int(c)) for c in branch["key"][()].ravel())
            check(key not in methods, "Duplicate reconstruction key")
            methods[key] = branch
        check(set(methods) == {"tik", "tiknn", "sens", "tv", "sp"}, "Unexpected method set")
        for name, group in methods.items():
            lam = float(group["lam_L"][()].item())
            k = float(group["kL"][()].item())
            if np.isnan(lam):
                check(name == "tv" and np.isnan(k) and group["tv_no_corner"][()].item(),
                      "Unexpected missing lambda")
                print("tv: no L-curve corner")
                continue
            grid = group["lams"][()].ravel()
            check(k.is_integer() and 1 <= k <= grid.size, "Invalid scan index")
            col = int(k) - 1
            check(lam == grid[col], "Selected lambda differs from the saved grid")
            x = group["x_L"][()].ravel()  # double, Delta mu_a in mm^-1
            check(len(x) == len(coarse["nodes"]) and np.isfinite(x).all(), "Invalid x_L")
            np.testing.assert_array_equal(x.astype(np.float32), group["X"][col, :])
            print(f"{name}: lambda_L={lam:.6g}, MATLAB index {int(k)}/{grid.size}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path)
    inspect(parser.parse_args().case_dir)
