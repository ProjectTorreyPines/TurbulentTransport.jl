[![CI](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/github/ProjectTorreyPines/TurbulentTransport.jl/graph/badge.svg?token=6CdJLykYa9)](https://codecov.io/github/ProjectTorreyPines/TurbulentTransport.jl)

# TurbulentTransport.jl

TurbulentTransport.jl runs tokamak turbulent-transport models from a common
interface: the first-principles codes **TGLF**, **TGLF.jl** (the Julia
implementation of TGLF), and **QLGYRO**, and a family of fast **neural-network
surrogates** (TGLF-NN, GKNN, QLNN, FINN, ModeID-NN) trained to reproduce them in
milliseconds. It builds the model inputs directly from IMAS data structures, so
it plugs straight into FUSE and related ProjectTorreyPines tools.

If you are new here, the fastest way to get oriented is the
[example notebooks](#examples-and-tutorials) below — start with
[`examples/run_TGLFNN.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/examples/run_TGLFNN.ipynb).
For the full model list and API reference, see the
[online documentation](https://projecttorreypines.github.io/TurbulentTransport.jl/dev).

## Quick start

Add the package (it lives in the ProjectTorreyPines registry):

```julia
using Pkg
Pkg.add("TurbulentTransport")   # or: Pkg.develop("TurbulentTransport") for a dev checkout
```

Run a neural-network TGLF surrogate from an IMAS ODS:

```julia
using TurbulentTransport, IMAS

dd = IMAS.json2imas("path/to/ods.json")
rho = [0.3, 0.5, 0.7]

# Build TGLF inputs at the requested radii (sat3, electromagnetic)
input_tglfs = TurbulentTransport.InputTGLF(dd, rho, :sat3, true, false).tglfs

# Evaluate a TGLF-NN model (returns one GACODE.FluxSolution per radius)
fluxes = run_tglfnn(input_tglfs; model_filename="sat3_em_d3d_azf-1", warn_nn_train_bounds=true)
@show fluxes[1].ENERGY_FLUX_e fluxes[1].ENERGY_FLUX_i
```

Not sure which model to use? Start with [`model_selector`](#picking-a-model-with-model_selector)
to discover the best-fitting model for your case before committing to a
`model_filename`.

> **Model weights:** weights are stored under `models/` as Git LFS files. A plain
> `Pkg` install does not run `git lfs pull`, so the package transparently
> downloads (and SHA-verifies) each weight file the first time it is needed — no
> manual step required as long as you have network access.

## Examples and tutorials

In-repo notebooks (the place to start):

- [`examples/run_TGLFNN.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/examples/run_TGLFNN.ipynb)
  — **start here**: write/load an `input.tglf`, run TGLF / TGLF.jl / TGLF-NN, use
  `model_selector`, and a ForwardDiff sensitivity demo.
- [`examples/uncertainty_input_output.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/examples/uncertainty_input_output.ipynb)
  — propagate input/output uncertainty using NN ensembles and `Measurements.jl`.
- [`examples/spot_check.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/examples/spot_check.ipynb)
  — sanity-check a model's flux outputs against expected values.

Utility notebook:

- [`utilities/convert_nn.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/utilities/convert_nn.ipynb)
  — convert trained NN weights into the `.bson` format this package loads.

FUSE worked examples (the [FuseExamples](https://github.com/ProjectTorreyPines/FuseExamples)
repository), which exercise these models end-to-end:

- [`fluxmatcher.ipynb`](https://github.com/ProjectTorreyPines/FuseExamples/blob/master/fluxmatcher.ipynb)
  — the canonical flux-matcher tutorial driving TGLF-NN / QLNN.
- [`study_TGLFdb.ipynb`](https://github.com/ProjectTorreyPines/FuseExamples/blob/master/study_TGLFdb.ipynb)
  and [`study_database_generator.ipynb`](https://github.com/ProjectTorreyPines/FuseExamples/blob/master/study_database_generator.ipynb)
  — TGLF database generation and analysis.
- [`tutorial.ipynb`](https://github.com/ProjectTorreyPines/FuseExamples/blob/master/tutorial.ipynb)
  — general FUSE entry point for context.

## Model families explained

All NN surrogates take the same TGLF inputs as the first-principles codes, so you
can swap between them without rebuilding your problem.

- **TGLF-NN** (`run_tglfnn`, `run_tglfnn_onnx`) — a drop-in surrogate for TGLF
  quasi-linear fluxes (electron/ion energy, particle, momentum) evaluated from an
  `InputTGLF`. Roughly milliseconds per call versus seconds for TGLF. Ensemble models
  return uncertainty with `uncertain=true` (via `Measurements.jl`), and inference is
  ForwardDiff-compatible so it works inside the FUSE flux matcher. `run_tglfnn_onnx`
  is the ONNXRuntime variant.

- **GKNN** (`run_tglfnn(...; fidelity=:GKNN)`) — a multi-fidelity *correction* layered
  on a TGLF-NN base model that nudges the fluxes toward gyrokinetic (CGYRO) truth.
  Includes core / near-edge / edge-blended DIII-D variants. Reach for it when you want
  higher fidelity than TGLF alone.

- **QLNN** (`run_qlnn`, `loadqlnnbundle`) — predicts per-`ky` **quasi-linear weights and
  eigenvalues** (energy / particle / momentum / eigenvalue regressors, plus an optional
  stability classifier) and feeds them through TGLF.jl's saturation rule, so `SAT_RULE`,
  `ALPHA_ZF`, and `UNITS` from the input still apply. This is more physics-faithful than
  flux-level TGLF-NN and can additionally reconstruct 2D fluctuation spectra
  (`qlnn_fluctuation_spectra`, with a GPU path via the `CUDA` extension). QLNN bundles
  live in `models/QLNN*` directories. Bundles trained on a D+T-lumped species set
  (`QLNN_ukstep26`: e, DT, imp) lump an unbundled NS=4/5 input automatically
  (`qlnn_lump_dt`, the inverse of the corpus D-T split); each such bundle ships an
  `input.tglf.template` with the TGLF switches its database ran with.

- **FINN** (`run_finn`) — a flux-matcher *inversion* network. Instead of iterating a
  transport solve, it predicts the converged flux-matched gradients (a/L_Te, a/L_Ti,
  a/L_ne, and ExB shear) directly from geometry and sources in a single forward pass.

- **ModeID** (`run_modeid_nn`, `run_modeid_qlnn`) — classifies the **dominant turbulence
  mode** (ITG / TEM / KBM / ETG / MTM) at each radius. `run_modeid_nn` is a direct softmax
  classifier from TGLF inputs; `run_modeid_qlnn` derives the mode from QLNN QL-weight
  ratios and eigenvalue frequency, mirroring TGLF.jl's `identify_modes`.

The first-principles drivers `run_tglf` (Fortran TGLF), `run_tjlf` (TGLF.jl), and
`run_qlgyro` (QLGYRO) share the same input types and `FluxSolution` outputs, which makes
them convenient ground truth for the surrogates.

### VEXB_SHEAR sign conventions

Two conventions for the sign of `VEXB_SHEAR` exist in the training corpora. TurbulentTransport
works internally in the **TGYRO / locpargen** convention, `VEXB_SHEAR = -SIGN_BT * gamma_e * a/c_s`
(equivalently `VPAR_SHEAR_1 * r/(|q| R)`, i.e. the same sign as `VPAR_SHEAR_1`): this is what
`InputTGLF(dd, ...)` writes since v1.4 and what `input.tglf` files written by `profiles_gen`/`ig2it`
(corrected `ig2it`, mid-2026 onwards) contain. Older corpora — FUSE-generated inputs before v1.4 and atom-omfit
`ig2it` outputs — carry the **legacy** sign `-gamma_e * a/c_s` with signed `q`, which equals
`SIGN_BT` times the TGYRO value and therefore differs only on devices with `SIGN_BT = -1`
(ITER in FUSE, DIII-D, MAST-U, NSTX).

Every model carries a `vexb_convention` tag (`:tgyro` or `:legacy`). It is read from the model
file when present (trainers write it) and otherwise looked up by file name in
`_VEXB_TGYRO_MODELS` (`src/models.jl`), defaulting to `:legacy`; QLNN bundles use a
`vexb_convention` sidecar file (default `:tgyro`, CGYRO-trained). At inference `run_tglfnn`,
`run_tglfnn_onnx`, `run_qlnn` and `run_modeid_nn` multiply the `VEXB_SHEAR` feature of `:legacy`
models by the sample's `SIGN_BT`, so each net is evaluated exactly on the sign it was trained on,
even when a GKNN correction or a radial-blend variant of the other convention shares the call.
The low-level `flux_array` takes its input matrix as already being in the model's convention.
Dictionary inputs are flipped only when a `"SIGN_BT"` entry is supplied.

### `yscale` models

Some models carry a per-output `yscale` vector; the matching inverse transform is applied
inside `flux_array`, so no caller-side action is needed. Models without the key are unchanged.

### Derived and per-input outputs

A model file may declare outputs that the network does not predict directly:

- `derived_outputs`: an output formed from other outputs, as a list of entries with `name`, `sources`,
  `coefficients` and, optionally, `factors` (model inputs multiplied into each term). For example the
  main-ion particle flux can be formed from the electron and impurity particle fluxes, so that the
  particle fluxes are ambipolar by construction.
- `output_divisors`: an output that the network predicts per unit of a model input (entries with `name`
  and `divisor`). The input is multiplied back, so the model returns the flux itself.

Both keys are optional; files without them behave as before. `ynames` then lists every output, while
the output normalization refers to the outputs the network predicts. Such models are evaluated with
`fidelity=:TGLFNN`.

### Model naming and discovery

Trained TGLF-NN / GKNN models follow the convention

```
<sat_rule>_<es|em>_<device>_azf<±1>[_variant]
```

for example `sat3_em_d3d_azf-1` (SAT3, electromagnetic, DIII-D, `ALPHA_ZF=-1`). Devices
include `d3d`, `mastu`, `nstx`, `ukstep`, `iter`, `fpp`/`stfpp`, multi-machine combinations
(`d3d+mastu+nstx`), edge variants (`d3dedge`, `d3dnearedge`), and `withnegD` (negative
triangularity). Suffixes such as `gknn*`, `tglfnn24` denote correction/companion models.

Core models listed in `TurbulentTransport._RADIAL_BLEND_VARIANTS` are blended radially at
evaluation time: each radial point is served by the core net for `RMIN_LOC < 0.881`, by the
near-edge net for `0.881 <= RMIN_LOC < 0.975` and by the edge net beyond. Families with
variants: `sat{0quench,1,2,3}_em_d3d_azf±1_withnegD` (`d3dnearedge` / `d3dedge`) and the
spherical-tokamak `sat3_em_mastu+nstx_azf-1_withnegD` (`mastunearedge+nstxnearedge` /
`mastuedge+nstxedge`, joint MAST-U + NSTX, positive and negative triangularity); since v1.5.0 its
core net is also `:tgyro`, so the family is `:tgyro` throughout.
The `mastuedge+nstxedge` / `mastunearedge+nstxnearedge` nets shipped since v1.4.1 are retrained on
the corrected ST edge corpora (boron / nitrogen impurity reruns of the ST edge and near-edge databases);
the 2026-08-30 files (v1.3.1 to v1.4.0) were trained before that correction.
The NSTX-only family `sat3_em_nstx_azf-1_withnegD` (`nstxnearedge` / `nstxedge`, positive and
negative triangularity) is blended the same way; its core net is trained on the corrected
(TGYRO-sign) VEXB_SHEAR corpus, so the family is `:tgyro` throughout.
The MAST-U-only family `sat3_em_mastu_azf-1_withnegD` (`mastunearedge` / `mastuedge`, positive and
negative triangularity) is built the same way and is also `:tgyro` throughout.
The DIII-D family `sat3_em_d3d_azf-1_withnegD_large` (`d3dnearedge` / `d3dedge` with the same `_large`
suffix, positive and negative triangularity) uses larger networks and is `:tgyro` throughout; it does
not replace `sat3_em_d3d_azf-1_withnegD` and has no GKNN correction.

List what is installed with `available_models()` (TGLF-NN / GKNN model files) and
`available_qlnn_bundles()` (QLNN bundle directories).

### Picking a model with `model_selector`

With many models available, `model_selector` is the recommended way to choose one. Given
an ODS path (or an `IMAS.dd`) and a `rho_grid`, it runs the available TGLF-NN models, then
ranks them per radius by confidence (ensemble uncertainty) and — when `ground_truth=true`
(default) — by accuracy against TGLF.jl / Fortran TGLF, returning the top `max_models`:

```julia
results = model_selector("path/to/ods.json"; rho_grid=range(0.1, 0.9, 9))

# best models at the first radius
results.rankings[1].top_models
```

Useful keywords: `sat_rule`, `electromagnetic`, `filter_sat_rule`, `max_models`,
`ground_truth`. See
[`examples/run_TGLFNN.ipynb`](https://github.com/ProjectTorreyPines/TurbulentTransport.jl/blob/master/examples/run_TGLFNN.ipynb)
for a full walkthrough.

## Utilities and CLI

Helpers in `src/utils.jl`:

- `load` / `save` — read and write `input.tglf`, `input.cgyro`, and `input.qlgyro` files.
- `scan` — build a vector of `InputTGLF` over a parameter scan.
- `compare_two_input_tglfs` — diff two inputs field-by-field.
- `parse_out_tglf_gbflux` — parse a TGLF `out.tglf.gbflux` file.

GACODE-style command-line drivers in `bin/` run a simulation directory through the
Julia implementations:

```bash
tjlf   -e .     # run TGLF.jl on input.tglf/input.tjlf in the current directory
qlgyro -e .     # run QLGYRO
```

## Use in FUSE, TGLF.jl, and TGLFEP.jl

- **FUSE** drives these models through its transport actors: `ActorTGLF` calls
  `run_tglfnn` / `run_tglfnn_onnx` / `run_qlnn`, the flux matcher uses the
  ForwardDiff-compatible `run_tglfnn` / `run_qlnn` paths, and `ActorFINN`, `ActorModeID`,
  `ActorQLGYRO`, and `ActorTGLFEP` map to `run_finn`, `run_modeid_nn` / `run_modeid_qlnn`,
  `run_qlgyro`, and the TGLF-EP scan driver.

- **TGLF.jl** provides the saturation-rule physics and the `InputTGLF` / `InputTJLF`
  types that this package builds and reuses, including for the QLNN saturation-rule
  integration.

- **TGLFEP.jl** (the Julia implementation of TGLF-EP, the energetic-particle stability
  code) builds its TGLF-EP inputs from `TurbulentTransport.InputTGLFEP` and can be
  launched on SLURM via `run_tjlfep`.

## Citation
If this software contributes to an academic publication, please cite it as follows:

TGLF-NN:
> Tom Neiser, Orso Meneghini, Sterling Smith, Joseph McClenaghan, David Orozco, Joseph Hall, Gary Staebler, Emily Belli, Jeff Candy, _Database generation for validation of TGLF and retraining of neural network accelerated TGLF-NN_, APS Division of Plasma Physics Meeting Abstracts (2022)

GKNN:
> Tom Neiser, Orso Meneghini, Sterling Smith, Joseph McClenaghan, Tim Slendebroek, David Orozco, Brian Sammuli, Gary Staebler, Joseph Hall, Emily Belli, Jeff Candy, _Multi-fidelity neural network representation of gyrokinetic turbulence_, APS Division of Plasma Physics Meeting Abstracts (2023)
