# Breast Optical Atlas

**Dataset** · [Breast Optical Atlas v2.1 on Zenodo](https://doi.org/10.5281/zenodo.25295603) · DOI `10.5281/zenodo.25295603`

Use the Python tools to view MRI-derived labels, inspect stored diffuse optical tomography (DOT) records and summarize the cohort. The [MATLAB workflow](code/dot/README.md) starts from the released optical meshes and optode layouts. It simulates measurements, computes the absorption Jacobian and reconstructs absorption contrast with five methods.

These tools accompany *A computational breast atlas integrating anatomy and deformation for optical mammography*. The atlas is distributed separately. The bundled CSV and tests use synthetic data. All DOT measurements in the atlas are simulations.

| Task | Command | Input |
|---|---|---|
| Summarize a cohort | `code/atlas_metrics.py report` | One CSV |
| Rebuild the two reader tables | `code/atlas_metrics.py build` | Atlas directory |
| Plot a native section through the tumor | `code/plot_atlas_case.py` | One case with reference labels |
| Check an optical record | `code/inspect_dot_case.py` | One case with DOT files |
| Run a DOT simulation and reconstruction | [`code/dot/example_DUKE_001.m`](code/dot/example_DUKE_001.m) | One Good or Fair case, MATLAB and NIRFAST 9.1 |

## Run the MATLAB workflow

Follow the [installation and example instructions](code/dot/README.md) for `DUKE_001`. To compare inverse methods using the same measurements, start with the stored amplitudes and channel selection. To repeat the entire optical calculation, start with the mesh and layout files. Both routes use a separate work directory.

The MATLAB code requires the Statistics and Machine Learning Toolbox and a separate installation of NIRFAST 9.1 with the MEX files for your platform. The Python tools can run independently.

## Try a report without the atlas

Run all commands below from the repository root. The three Python scripts are in the `code/` directory. Examples printed by the scripts themselves assume you are in that directory. Reporting on a CSV requires only the Python standard library (Python 3.9 or later).

```bash
python code/atlas_metrics.py report examples/synthetic_cases.csv --grades Good Fair --metrics ref_tumor_ml ref_vessel_ml
```

The filter selects three artificial cases. Their median tumor volume is 4 mL. A fourth record is excluded by the grade filter. These values illustrate the interface and have no scientific interpretation.

## Install the imaging dependencies

The reference environment uses Python 3.11.8. Create a virtual environment with Python 3.11 and activate it before installing the tested package versions. On Windows PowerShell, use `.\.venv\Scripts\Activate.ps1` in place of the second line.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

Four tests generate temporary synthetic CSV, NIfTI, MAT and HDF5 files. They cover filtering, table construction, section selection and optical record checks, including examples of inconsistent data. No atlas download is needed for the tests.

## Use the atlas

The atlas is distributed as a single archive. After downloading `Breast_Optical_Atlas.tar.gz`, extract it in an empty directory outside this repository. The archive contains a top-level `Publish_data/` folder. To check the archive before extraction, compare its SHA-256 digest with the value below.

```text
3d6a4acf1dbbe0dd0ec8d5ca05e5b6d10565581467366182ce84fdd66d9c9e37
```

In the examples, `../Publish_data` is the directory containing the grade folders and the two CSV files. Replace it with your local path. Keep the data and all outputs outside this repository. Quote paths containing spaces. Use a fresh output directory for each report or build. **A plot overwrites an existing file with the same name.**

```text
Publish_data/
  cases.csv
  dot_metrics.csv
  Good/
    DUKE_001/
      Segmentation/
      FEM_Compress/
      DOT_Recon/
  Fair/
  Poor/
```

This is a partial directory listing. The complete atlas contains 165 cases (142 Good, 9 Fair and 14 Poor). A breast surgeon reviewed the anatomical segmentations and advised on the Good, Fair and Poor classifications based on clinical experience. The review excluded compression simulations and optical reconstructions. The 151 Good and Fair cases also have compression and optical records. Poor cases contain only images and segmentations. In the two reader tables, `benchmark_grade` follows the case directory.

### Choose cases and summarize measurements

```bash
python code/atlas_metrics.py report ../Publish_data/cases.csv --metrics ref_tumor_ml ref_vessel_ml spacing_k_mm
python code/atlas_metrics.py report ../Publish_data/cases.csv --grades Good Fair --out ../selected_anatomy
python code/atlas_metrics.py report ../Publish_data/dot_metrics.csv --method tik --data noisy --metrics lambda c7_poscentroid_dist_mm c6_corr_tumor c6_corr_truth c4_corr_vessel
python code/atlas_metrics.py report ../Publish_data/dot_metrics.csv --method tv --data noisefree --out ../tv_controls
```

- `--grades` and `--ids` filter records. The program pools all selected cases. Run once per grade for separate summaries.
- `--metrics` selects numeric columns. For each column the report gives valid and missing counts, minimum, quartiles, median and maximum. Quartiles use linear interpolation at index (n − 1)p. Missing or nonfinite values are omitted separately for each metric.
- `--out` creates a new directory containing `selected_cases.csv` and `statistics.csv`. Without this flag the report goes to the terminal.
- `cases.csv` has one row per case. Reference and compressed volumes are calculated from voxel counts and the absolute determinant of the NIfTI spatial affine, with mm³ converted to mL. Missing optional nipple labels and unavailable compressed records are blank. The retention ratios compare labeled voxel counts, not spatial overlap.
- `dot_metrics.csv` has one row per case, scenario and method at the saved L-curve selection. The complete table has 815 rows (755 noisy and 60 noise-free). The 12 noise-free controls are a subset of the 151 optical cases. The default filters select `tik` and `noisy` (1% noise). Oracle rows are excluded.
- `--method` accepts `tik` (standard Tikhonov), `tiknn` (nonnegative Tikhonov), `sens` (sensitivity-weighted Tikhonov), `tv` (total variation) and `sp` (MRI-guided soft prior). Keep scenario and method fixed for cross-case comparisons.
- `n_meas` counts retained measurements. `c6_corr_tumor`, `c6_corr_truth` and `c4_corr_vessel` measure correlations with tumor fraction, assigned contrast and vessel fraction. `c7_poscentroid_dist_mm` is the distance from the positive-contrast centroid to the tumor centroid. The peak distance is a separate metric.

For the full noisy standard Tikhonov subset, the third command selects 151 cases. Rounded medians are 212.1 for the regularization parameter, 22.0 mm for the centroid distance and 0.129, 0.339 and 0.329 for the three correlations, in command order. Check the selected count and the per-metric valid counts before comparing results.

### View reference labels

```bash
python code/plot_atlas_case.py ../Publish_data/Good/DUKE_001 --output ../figures/case001.png
```

The plot reads `Segmentation/labels_4class.nii.gz` and selects the first native section with the largest number of tumor voxels. The title gives its zero-based index. Codes 1, 2 and 3 mark tumor, vessel and nipple. Use the matching breast mask to distinguish unlabeled breast tissue from voxels outside the breast. The plot shows native array axes without anatomical reorientation.

### Inspect stored DOT results

```bash
python code/inspect_dot_case.py ../Publish_data/Good/DUKE_001
```

The inspector expects the atlas La layout and the 1% noise record. It reads `select.mat`, `mesh.mat`, `forward_La.mat`, `noise_La_0.01.mat` and `recon/recon_all.mat` under `DOT_Recon/`. It checks mesh dimensions and index ranges, retained channels, log-amplitude ratios and the selected regularization parameter and solution for the five methods. An undefined TV corner is reported when flagged in the record. A failed check raises an error. These checks assess stored values and array consistency. They do not establish mesh convergence or reconstruction accuracy.

### Rebuild the tables from case folders

```bash
python code/atlas_metrics.py build ../Publish_data --out ../rebuilt_tables
python code/atlas_metrics.py report ../rebuilt_tables/cases.csv
python code/atlas_metrics.py report ../rebuilt_tables/dot_metrics.csv --method tik
```

The builder reads NIfTI labels and masks, plus `DOT_Recon/recon/summary_rows.csv` for each optical case. The output must be a new directory outside the data tree. If you supply a subset of case folders, the counts cover only that subset. If the input contains only Poor cases, only the case table is created. Use the original grade folder names.

## Scope, citation and licensing

The repository contains the Python reader tools and the MATLAB optical workflow. The atlas data are hosted separately on Zenodo. MRI segmentation, FEM breast compression, mesh generation, optical property assignment and optode placement precede the optical workflow and are outside the scope of this repository. The Python tools read `c2_rel_residual` from the archive. The MATLAB workflow can recompute it.

Cite the software release or commit you used and the matching data release separately. See [CITATION.cff](CITATION.cff) for the software metadata.

The [MIT License](LICENSE) covers the original code and tests in this repository. See the [third-party notices](code/dot/THIRD_PARTY_NOTICES.md) for the applicable NIRFAST terms.

The atlas includes cropped [Duke MRI scans](https://doi.org/10.7937/TCIA.e3sv-re93) and [MAMA-MIA annotations](https://doi.org/10.7303/syn60868042). Retain their source citations and observe the [non-commercial reuse terms](https://creativecommons.org/licenses/by-nc/4.0/) described in the data archive. The MIT License does not apply to the atlas data.
