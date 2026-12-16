"""Breast Optical Atlas: create compact tables or summarize a selected cohort.

Typical reader use (Python 3.9+ standard library):
  python atlas_metrics.py report cases.csv
  python atlas_metrics.py report dot_metrics.csv --method tik --grades Good Fair
  python atlas_metrics.py report Summary_all.csv --metrics V_mask_mL n_meas
Optional table creation (requires NumPy and NiBabel):
  python atlas_metrics.py build /path/to/Publish_data --out new_tables
This tool summarizes existing data. It neither reconstructs images nor runs a solver.
"""
import argparse
import csv
import math
import re
from pathlib import Path

METHODS = ("tik", "tiknn", "sens", "tv", "sp")
GRADES = ("Good", "Fair", "Poor")
DOT = ("n_meas", "n_coarse", "n_fine", "gap_mm", "lambda", "c2_rel_residual",
       "c6_corr_tumor", "c6_corr_truth", "c4_corr_vessel",
       "c7_poscentroid_dist_mm", "c7_peak_dist_mm", "c8_neg_frac")
VOLUMES = ("breast_ml", "tumor_ml", "vessel_ml", "nipple_ml")
CASES = ("spacing_i_mm", "spacing_j_mm", "spacing_k_mm",
         *("ref_" + n for n in VOLUMES), *("compressed_" + n for n in VOLUMES),
         "ret_tumor", "ret_vessel")
BASE = ("V_mask_mL", "V_warp_mL", "gap_reached_mm", "ret_tumor", "ret_vessel",
        "n_meas", "n_unknowns", "m_over_n", "tik_c6_corr_tumor",
        "tik_c6_corr_truth", "tik_c7_poscentroid_dist_mm", "tik_c7_peak_dist_mm")


def check(value, message):
    if not value:
        raise ValueError(message)


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    check(rows and "case_id" in rows[0], f"Expected a nonempty case table: {path}")
    return rows


def write_table(path, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def label_stats(folder):
    import numpy as np
    import nibabel as nib
    lab = nib.load(folder / "labels_4class.nii.gz")
    mask = nib.load(folder / "breast_mask.nii.gz")
    check(len(lab.shape) == 3 and lab.shape == mask.shape and
          np.allclose(lab.affine, mask.affine, atol=1e-4, rtol=0),
          f"Grid mismatch: {folder}")
    check(all(x.header.get_xyzt_units()[0] == "mm" for x in (lab, mask)),
          f"Expected millimetres: {folder}")
    l, m = np.asanyarray(lab.dataobj), np.asanyarray(mask.dataobj)
    check(np.isin(l, [0, 1, 2, 3]).all() and np.isin(m, [0, 1]).all(), f"Invalid labels: {folder}")
    voxel = abs(float(np.linalg.det(lab.affine[:3, :3]))) / 1000.0
    mask_voxel = abs(float(np.linalg.det(mask.affine[:3, :3]))) / 1000.0
    check(voxel > 0 and mask_voxel > 0, f"Invalid geometry: {folder}")
    counts = [int(np.count_nonzero(l == k)) for k in (1, 2, 3)]
    volumes = [int(np.count_nonzero(m)) * mask_voxel] + [n * voxel for n in counts]
    # A missing optional nipple annotation is left blank, not interpreted as zero anatomy.
    if counts[2] == 0:
        volumes[3] = ""
    return volumes, counts, list(map(float, lab.header.get_zooms()))


def extract_dot(rows, case_id, grade):
    """Return one row per case, scenario and stored L-curve method, excluding oracle rows."""
    result, seen = [], set()
    for r in rows:
        check(r["case_id"] == case_id, "Incorrect case in summary_rows.csv")
        if r["which"] != "L":
            continue
        pair = (r["data"], r["key"])
        check(pair not in seen and pair[0] in ("noisy", "noisefree") and pair[1] in METHODS,
              f"Duplicate or unknown branch: {case_id}, {pair}")
        seen.add(pair)
        vals = {name: r[name] for name in DOT}
        if pair[1] == "tiknn":
            vals["c8_neg_frac"] = ""  # not applicable to the constrained solution
        result.append(dict(case_id=case_id, benchmark_grade=grade, data=pair[0],
                           key=pair[1], which="L", **vals))
    check({("noisy", k) for k in METHODS} <= seen and len(seen) in (5, 10),
          "Incomplete branch set: " + case_id)
    return result


def build(root, out):
    root = root.resolve(strict=True)
    check(not out.exists() and root not in out.resolve().parents,
          "Use a new directory outside the dataset")
    cases, dot, seen = [], [], set()
    for grade in GRADES:
        for d in sorted((root / grade).glob("DUKE_*")):
            if not d.is_dir():
                continue
            check(d.name not in seen and re.fullmatch(r"DUKE_\d{3}", d.name), "Bad case ID: " + d.name)
            seen.add(d.name)
            ref, a, spacing = label_stats(d / "Segmentation")
            comp, ratios = [""] * 4, ["", ""]
            if grade != "Poor":
                comp, b, _ = label_stats(d / "FEM_Compress")
                ratios = [b[i] / a[i] if a[i] else "" for i in (0, 1)]
                path = d / "DOT_Recon" / "recon" / "summary_rows.csv"
                dot.extend(extract_dot(read_table(path), d.name, grade))
            cases.append(dict(case_id=d.name, benchmark_grade=grade, has_dot=int(grade != "Poor"),
                              **dict(zip(CASES, spacing + ref + comp + ratios))))
    check(cases, "No case directories found")
    out.mkdir(parents=True, exist_ok=False)
    write_table(out / "cases.csv", cases)
    if dot:
        write_table(out / "dot_metrics.csv", dot)
    print(f"Cases: {len(cases)}. Stored L-curve rows: {len(dot)}. Check coverage against the release.")


def quantile(values, p):
    # Linear interpolation between adjacent sorted observations (type 7).
    x = (len(values) - 1) * p
    i = int(x)
    return values[i] + (x - i) * (values[math.ceil(x)] - values[i])


def numeric(value):
    if value is None or value.strip().lower() in ("", "nan", "na", "n/a", "null"):
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def report(args):
    rows = read_table(args.table)
    header = set(rows[0])
    branches = {"key", "data", "which"} <= header
    if branches:
        method, data = args.method or "tik", args.data or "noisy"
        rows = [r for r in rows if r["which"] == "L" and r["key"] == method and r["data"] == data]
        print(f"Method {method}, scenario {data}, L-curve only")
        fields = DOT
    else:
        check(not args.method and not args.data, "Select method or scenario using dot_metrics.csv")
        fields = CASES if "ref_vessel_ml" in header else BASE
        if fields is BASE and "released_content" in header:
            # Historical summary files can include results of unreleased FEM attempts.
            for row in rows:
                if row["released_content"] == "segmentation_only":
                    for key in (*BASE, "V_mesh_ref_mL", "V_mesh_def_mL", "chain_total_warp_over_mask",
                                "strain_reached", "t_reached", "facet_mm", "n_fem_attempts"):
                        if key != "V_mask_mL" and key in row:
                            row[key] = ""
    if args.grades:
        check("benchmark_grade" in header, "Need release grades, not run tiers")
        rows = [r for r in rows if r["benchmark_grade"] in args.grades]
    if args.ids:
        rows = [r for r in rows if r["case_id"] in args.ids]
        missing = set(args.ids) - {r["case_id"] for r in rows}
        if missing:
            print("Not represented after filters:", ", ".join(sorted(missing)))
    check(rows, "No matching cases")
    check(len(rows) == len({r["case_id"] for r in rows}), "Duplicate case IDs after filtering")
    fields = args.metrics or [s for s in fields if s in header]
    check(fields and set(fields) <= header, "Unknown metric or unsupported CSV")
    cols = ("min", "q1", "median", "q3", "max")
    stats = []
    for field in fields:
        values = sorted(x for x in (numeric(r[field]) for r in rows) if x is not None)
        line = dict(metric=field, n=len(values), missing=len(rows) - len(values))
        line.update({k: quantile(values, p) if values else ""
                     for k, p in zip(cols, (0, .25, .5, .75, 1))})
        stats.append(line)
    print(f"Selected cases: {len(rows)}")
    print("metric                           n  missing    min   Q1   median   Q3   max")
    for s in stats:
        cells = "  ".join(f"{s[k]:.6g}" if s[k] != "" else "NA" for k in cols)
        print(f"{s['metric']:<31} {s['n']:>3} {s['missing']:>7}    {cells}")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        write_table(args.out / "statistics.csv", stats)
        write_table(args.out / "selected_cases.csv",
                    [{k: r[k] for k in dict.fromkeys(["case_id", "benchmark_grade", "key", "data",
                                                       "which", *fields]) if k in r} for r in rows])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(required=True, dest="action")
    b = commands.add_parser("build", help="Build compact CSVs from the original release tree")
    b.add_argument("root", type=Path)
    b.add_argument("--out", type=Path, required=True)
    r = commands.add_parser("report", help="Read only a compact CSV file")
    r.add_argument("table", type=Path)
    r.add_argument("--grades", choices=GRADES, nargs="+")
    r.add_argument("--ids", nargs="+")
    r.add_argument("--method", choices=METHODS)
    r.add_argument("--data", choices=("noisy", "noisefree"))
    r.add_argument("--metrics", nargs="+")
    r.add_argument("--out", type=Path, help="Optional new output directory")
    a = p.parse_args()
    if a.action == "build":
        build(a.root, a.out)
    else:
        report(a)


if __name__ == "__main__":
    main()
