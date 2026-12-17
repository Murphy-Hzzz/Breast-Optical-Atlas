# DOT forward model, Jacobian and reconstruction (MATLAB)

The MATLAB functions below implement the optical calculations for the [Breast Optical Atlas v2.1](https://doi.org/10.5281/zenodo.25295603).
Start with any of the 151 Good or Fair cases. Each provides the fine optical mesh, nodal optical properties, coarse reconstruction mesh and optode layouts.
The 14 Poor cases have no optical records.

| Task | Entry point | Implementation |
|---|---|---|
| Simulate continuous-wave measurements and add noise | [`run_dot_forward.m`](run_dot_forward.m) | [`forward/`](forward/) |
| Select measurement channels | [`run_dot_select.m`](run_dot_select.m) | [`stage2_select_s2g.m`](forward/stage2_select_s2g.m) |
| Compute the absorption Jacobian | [`run_dot_jacobian.m`](run_dot_jacobian.m) | [`jacobian_stnd_cw_persource.m`](jacobian/jacobian_stnd_cw_persource.m) |
| Reconstruct absorption contrast with five methods | [`run_dot_recon.m`](run_dot_recon.m) | [`recon/`](recon/) |

[`example_DUKE_001.m`](example_DUKE_001.m) runs the full example. The workflow begins after MRI segmentation, breast compression, mesh generation, optical property assignment and optode placement. It does not generate the paper figures.

## Requirements

- MATLAB with the JVM enabled for path resolution in `dot_prepare_case`. The original calculations used R2023a Update 7 and two computational threads.
- Statistics and Machine Learning Toolbox (`knnsearch`, used to assign fine nodes to coarse nodes).
- [NIRFAST 9.1](https://github.com/nirfast-admin/NIRFAST) with the MATLAB toolbox and compiled MEX files for your platform. Pass the folder containing `toolbox/` to `dot_setup`. Mesh generation software is unnecessary because the atlas supplies both meshes.

## Inputs from the data release

Inputs used for recomputation (per case, `Publish_data/<grade>/<CASE>/`):

| File | Content |
|---|---|
| `DOT_Recon/mesh.mat` | `M` (fine tetrahedral mesh: nodes in mm, elements, boundary flags), `optics` (nodal `node_mua`, `node_musp`, tumour and vessel fractions, refractive index, background values), `coarse` (coarse reconstruction mesh), `cfg` (plate positions, gap, link-window tolerance, `mu_eff`), `tumor_centroid_mm` |
| `DOT_Recon/layouts.mat` | optode layouts `L.La` (used) and `L.L0`: written source positions on `plate_lo`, detector positions on `plate_hi` |
| `DOT_Recon/stepA.json` | layout record (D-class flag) |
| `case_summary.json` | `compression_tier` (written into the outputs as a record only) |

Released results used for comparison or as optional inputs (they are not needed to recompute):

| File | Content |
|---|---|
| `DOT_Recon/forward_La.mat`, `DOT_Recon/nirfast_La/` | noise-free forward data and the NIRFAST model files (recomputed by module 1) |
| `DOT_Recon/noise_La_0.01.mat` | 1 % noise realisation, seed = case number (recomputed by module 1) |
| `DOT_Recon/select.mat`, `select.json` | kept measurement rows (recomputed by module 1) |
| `DOT_Recon/recon/recon_all.mat`, `summary_rows.csv`, `recon_summary.json` | reconstructions and criteria (recomputed by module 3) |

## Quick start (DUKE_001)

Start a fresh MATLAB session at the root of this repository. Replace the two paths below with absolute paths on your machine.
Use `dot_prepare_case` to create a fresh work folder outside the dataset and repository. It copies inputs and records the case ID and mode in `dot_inputs.mat`. Keep the original data unchanged.

The optional standalone Jacobian occupies about 1.5 GB for this case. Allow additional memory for the linear solves. Skip the two standalone Jacobian lines if you only need reconstructions. The inverse routine computes the Jacobian internally.

```matlab
addpath('code/dot');
dot_setup('/path/to/NIRFAST-9.1');
case_dir = '/path/to/Publish_data/Good/DUKE_001';
work = tempname;
dot_prepare_case(case_dir, work);                               % copies mesh.mat, layouts.mat, stepA.json, case_summary.json
run_dot_forward(work);                                          % module 1: nirfast_La/, forward_La.mat, noise_La_0.01.mat
run_dot_select(work);                                           % module 1: select.mat
[J, info] = run_dot_jacobian(work);                             % module 2: J (67,767 x 2,780 for DUKE_001)
clear J                                                         % release memory before reconstruction
run_dot_recon(work, fullfile(work, 'recon'), 'noisefree_also', true);   % module 3
C = dot_compare_release(work, case_dir);                        % compare with the released DOT_Recon files
```

`example_DUKE_001.m` contains the same steps. `noisefree_also` repeats the sweeps on the noise-free data, as released for the
12 cases with noise-free controls (DUKE_001, 234, 265, 321, 335, 353, 431, 545, 660, 758, 865, 915); omit it for other cases.

To test only the reconstruction from the released measurements and channel selection, without the forward model:

```matlab
work2 = tempname;
dot_prepare_case(case_dir, work2, 'published');                 % also copies forward_La.mat, noise_La_0.01.mat, select.mat, nirfast_La/
run_dot_recon(work2, fullfile(work2, 'recon'), 'noisefree_also', true);
C2 = dot_compare_release(work2, case_dir);
```

In `published` mode, `dot_compare_release` skips the copied measurements, noise and selection. It compares only the new reconstruction outputs with the archive. To test the forward model, use a fresh folder in the default `recompute` mode.

The original DUKE_001 run took about 170 s for the forward model, 170 s for the Jacobian and 460 s for five noisy reconstruction sweeps on two computational threads. The noise-free sweeps and the optional standalone Jacobian add to the total time.

## Outputs

| Module | Files (in the work folder or the chosen output folder) |
|---|---|
| 1 | `nirfast_La/<CASE>_La[_hom].*`, `forward_La.mat` (`amp_het`, `amp_hom`, `sgn_het`, `sgn_hom`, `link`, `src_used`, `det_used`, `neg_src`, `neg_det`, `in_R100`, `floor_value`), `noise_La_0.01.mat` (`amp_het_noisy`, `e`, `seed`), `select.mat` (`S`, `keep_rows`), `select.json` |
| 2 | `J` in memory (rows = kept rows in NIRFAST link order, columns = coarse nodes), optionally saved with `run_dot_jacobian(work, file)` |
| 3 | `recon_all.mat`, `summary_rows.csv`, `recon_summary.json` (same layout as the released `DOT_Recon/recon/` files), `branch_record.json` (first pass and extension decision of every lambda search) |

Section 5 of the archive's `data_dictionary.md` describes `recon_all.mat`. The measurement vector is `y = log(A_het_noisy ./ A_hom)` for retained channels. The reconstructed absorption contrast and reference contrast `dmua_true_c` are in inverse millimeters at the coarse nodes.

## Methods

1. **Forward model.** NIRFAST solves the continuous-wave diffusion model at zero modulation frequency. The homogeneous solution uses the background optical properties. The heterogeneous solution uses the nodal properties and the same optode coordinates after source movement and detector projection.
2. **Noise.** The default simulation multiplies each heterogeneous amplitude by `1 + 0.01 * e`. The standard normal draws follow NIRFAST link order, with the case number as the seed for `mt19937ar`. The homogeneous reference remains noise-free.
3. **Channel selection.** The source-detector separation must fall between `gap - selfcheck_tol` and `gap + log(100) / mu_eff`, inclusive. The filter excludes unmoved sources and optodes whose negative field fraction exceeds `T_NEG` (0.25281478322759271). The phase-corrected boundary values must be positive in both models. The noisy amplitude must be finite and positive. The homogeneous and noisy amplitudes must each reach the detection floor of `1e-12` times the largest valid homogeneous amplitude.
4. **Jacobian.** The adjoint calculation gives derivatives of log amplitude with respect to the absorption coefficient on the homogeneous fine mesh. Summing columns assigned to each nearest coarse node yields the coarse Jacobian. When porting the method, compare squared distances before taking square roots and break exact ties by the lowest coarse-node index.
5. **Reconstruction.** The five methods are standard Tikhonov, nonnegative Tikhonov, sensitivity-weighted Tikhonov, total variation (TV) and an MRI-guided soft prior. The soft prior uses tumor and vessel labels. The other four methods use optical observations without an anatomical prior.

The L-curve selects `lambda_L`. Only the L-curve search governs extensions of its parameter grid. TV can extend the grid when no positive curvature is found. If there is still no interior TV corner, `lambda_L` remains undefined. The separate `lambda_O` maximizes correlation with the assigned reference contrast for comparison. TV may evaluate extra parameters for this comparison after the L-curve search is complete.

## Checking results

For DUKE_001 the archive retains 67,767 of 84,732 channels and has 2,780 coarse nodes. The noisy standard Tikhonov result uses index 35 of 50 (MATLAB indexing), with `lambda_L` approximately 212.095.

`dot_compare_release` checks retained row order and method identifiers before comparing corresponding reconstruction vectors. Inspect its output for differences in link order, channel selection, sampled noise, parameter choices and relative errors. The function reports differences without imposing a universal tolerance. When a reference vector is zero, a nonzero discrepancy gives `Inf`. An undefined solution gives `NaN`.

The public entry points adapt the original calculations to the files in the atlas. MATLAB, MEX and numerical library versions and thread counts can affect results. The solver uses the released meshes and optical inputs. Only the comparison step reads the archived solutions.

## Licensing

The [repository license](../../LICENSE) applies to the original code. See [third-party notices](THIRD_PARTY_NOTICES.md) for the NIRFAST terms. The atlas has separate data reuse terms.
