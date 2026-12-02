# `pypeit/wavemodel.py` dependency audit

Goal: identify which functions in `pypeit/wavemodel.py` can move into
`pypeit/core`, where a module may depend only on:

- the Python standard library,
- popular external packages (numpy, scipy, astropy, matplotlib),
- other `pypeit.core` modules.

Two exceptions are allowed:

- `pypeit.log` stays as an import in core modules.
- `pypeit.utils` is acceptable for now. It will later be split into
  `pypeit.core.utils` and `pypeit.utils`.

The companion file `wavemodel_dependencies.csv` was written for the original,
single-module layout. Its line numbers are out of date, and its five "core-ready"
rows are now done (see below).

## Status

The first pass is done. Commit `dddd817e9` ("move components") moved the five
Group A functions into the new module `pypeit/core/wave_model.py`. Follow-up
fixes made the move work:

- `core/wave_model.py` now imports `pypeit.log`.
- `wavemodel.py` imports `blackbody`, `addlines2spec`, `conv2res` and
  `create_linelist` from `pypeit.core.wave_model`, because its remaining
  functions call them.
- `core/flux_calib.py` imports `conv2res` from `pypeit.core.wave_model`
  instead of `pypeit.wavemodel`.

These fixes were tested by importing the affected modules, running every moved
function and every `wavemodel.py` function that calls them, and running the
unit test suite (`pypeit/tests`, 1106 passed, 0 failed).

| Module | Functions |
|---|---|
| `pypeit/core/wave_model.py` (core) | `blackbody`, `addlines2spec`, `conv2res`, `iraf_datareader`, `create_linelist` |
| `pypeit/wavemodel.py` (non-core) | `oh_lines`, `transparency`, `h2o_lines`, `thar_lines`, `nearIR_modelsky`, `optical_modelThAr`, `create_OHlinelist`, `create_ThArlinelist` |

## Module-level imports

### `pypeit/core/wave_model.py`

| Import | Category | Used by |
|---|---|---|
| `re` | stdlib | `iraf_datareader` |
| `astropy` (bare) | external | **unused** |
| `scipy` (bare; uses `scipy.interpolate`) | external | `create_linelist` |
| `numpy` | external | all |
| `matplotlib.pyplot` | external | debug plots in `blackbody`, `addlines2spec`, `conv2res` |
| `astropy.io.fits` | external | **unused** |
| `astropy.convolution` | external | `conv2res` |
| `astropy.table.Table` | external | `create_linelist` |
| `astropy.units` | external | `create_linelist` |
| `astropy.constants` | external | `blackbody` |
| `pypeit.log` | non-core, **allowed** | all |
| `pypeit.core.arc` | core | `create_linelist` (`detect_lines`) |
| `pypeit.core.plot` | core | debug plots (`pyplot_rcparams*`) |
| `pypeit.core.wave` | core | `create_linelist` (`airtovac`) |

### `pypeit/wavemodel.py`

| Import | Category | Used by |
|---|---|---|
| `os`, `re` | stdlib | **unused** |
| `astropy` (bare) | external | **unused** |
| `scipy` (bare; uses `scipy.interpolate`) | external | `transparency`, `nearIR_modelsky`, `optical_modelThAr` |
| `numpy` | external | all |
| `matplotlib.pyplot` | external | debug plots in `transparency`, `nearIR_modelsky`, `optical_modelThAr` |
| `astropy.io.fits` | external | `nearIR_modelsky`, `optical_modelThAr` (optional output file) |
| `astropy.convolution`, `astropy.table.Table`, `astropy.units` | external | **unused** (left over from the move) |
| `pypeit.core.arc`, `pypeit.core.wave.airtovac` | core | **unused** (left over from the move) |
| `pypeit.core.plot` | core | debug plots |
| `pypeit.core.wave_model` | core | `nearIR_modelsky`, `optical_modelThAr`, `create_OHlinelist`, `create_ThArlinelist` |
| `IPython.embed` | external | **unused** |
| `pypeit.log` | non-core, **allowed** | all |
| `pypeit.dataPaths` | **non-core** | `oh_lines`, `transparency`, `h2o_lines` |
| `pypeit.io` | **non-core** | `thar_lines` (`load_thar_spec`) |

The bare `import scipy` / `import astropy` followed by `scipy.interpolate.*` /
`astropy.constants.*` is safe. Both packages load these subpackages on first
access. This was tested with scipy 1.17.1 and astropy 7.2.2, and PypeIt
requires scipy >= 1.9, which has this behavior. Explicit imports (e.g.
`from scipy import interpolate`) are still clearer, but this is a style
choice, not a bug.

## Per-function dependencies

Legend: **A** = moved to core (done);
**B** = needs a split or refactor (it reads PypeIt data files or calls a function
that does).

Every module imports `pypeit.log` and every function uses it. Because that is
allowed, the table leaves it out.

| # | Function | Module | Line | External | `pypeit.core` | Disallowed pypeit | Calls | Status |
|---|---|---|---|---|---|---|---|---|
| 1 | `blackbody` | `core/wave_model.py` | 27 | numpy, astropy.constants, mpl | plot | – | – | **A** (done) |
| 2 | `addlines2spec` | `core/wave_model.py` | 80 | numpy, mpl | plot | – | – | **A** (done) |
| 3 | `conv2res` | `core/wave_model.py` | 139 | numpy, astropy.convolution, mpl | plot | – | – | **A** (done) |
| 4 | `iraf_datareader` | `core/wave_model.py` | 206 | re, numpy | – | – | – | **A** (done) |
| 5 | `create_linelist` | `core/wave_model.py` | 255 | numpy, scipy.interpolate, astropy.units, astropy.table | arc, wave | – | – | **A** (done) |
| 6 | `oh_lines` | `wavemodel.py` | 35 | numpy | – | **dataPaths** | – | **B** |
| 7 | `transparency` | `wavemodel.py` | 50 | numpy, scipy.interpolate, mpl | plot | **dataPaths** | – | **B** |
| 8 | `h2o_lines` | `wavemodel.py` | 112 | numpy | – | **dataPaths** | – | **B** |
| 9 | `thar_lines` | `wavemodel.py` | 130 | numpy | – | **io.load_thar_spec** | – | **B** |
| 10 | `nearIR_modelsky` | `wavemodel.py` | 154 | numpy, scipy.interpolate, astropy.io.fits, mpl | plot, wave_model | – | blackbody\*, oh_lines, addlines2spec\*, h2o_lines, conv2res\* | **B** (indirect dataPaths) |
| 11 | `optical_modelThAr` | `wavemodel.py` | 316 | numpy, scipy.interpolate, astropy.io.fits, mpl | plot, wave_model | – | thar_lines, conv2res\* | **B** (indirect io) |
| 12 | `create_OHlinelist` | `wavemodel.py` | 436 | numpy | wave_model | – | nearIR_modelsky, create_linelist\* | **B** (indirect dataPaths) |
| 13 | `create_ThArlinelist` | `wavemodel.py` | 511 | numpy | wave_model | – | optical_modelThAr, create_linelist\* | **B** (indirect io) |

\* now imported from `pypeit.core.wave_model`.

### Call graph

```
create_OHlinelist ──► nearIR_modelsky ──► blackbody          (core)
        │                   ├──────────► oh_lines             [dataPaths]
        │                   ├──────────► addlines2spec        (core)
        │                   ├──────────► h2o_lines            [dataPaths]
        │                   └──────────► conv2res             (core)
        └──────────► create_linelist (core) ──► core.arc.detect_lines, core.wave.airtovac

create_ThArlinelist ──► optical_modelThAr ──► thar_lines      [pypeit.io]
        │                       └───────────► conv2res        (core)
        └──────────► create_linelist (core)

transparency [dataPaths]        iraf_datareader (core)        (both standalone)
```

### References outside the modules

| Location | Reference | Kind |
|---|---|---|
| `pypeit/core/flux_calib.py:31` | `pypeit.core.wave_model.conv2res` | import (updated) |
| `pypeit/core/flexure.py:22, 965` | `wavemodel.nearIR_modelsky` | import / call |
| `pypeit/core/flexure.py:140, 477, 558, 690, 924` | `pypeit.wavemodel.nearIR_modelsky` | docstring |
| `pypeit/par/pypeitpar.py:904` | `pypeit.wavemodel.nearIR_modelsky` | parameter description |
| `doc/pypeit_par.rst` | `pypeit.wavemodel.nearIR_modelsky` | generated from `pypeitpar.py` |
| `pypeit/tests/test_wavemodel.py` | `wavemodel.transparency` | test |
| `doc/api/pypeit.wavemodel.rst`, `doc/api/pypeit.rst` | `pypeit.wavemodel` | Sphinx API page |

`core/flexure.py` still imports the non-core `pypeit.wavemodel`. That stays
true until `nearIR_modelsky` has a core version.

## Checklist for moving a function into core

The first move broke three modules because these steps were not in the plan.
Use them for every Group B move:

1. Copy every module-level import the moved code uses, including
   `from pypeit import log`.
2. In the old module, import anything its remaining functions still call from
   the new location.
3. Update every external import (`grep -rn "<function>" pypeit`), including
   imports inside `pypeit/core`.
4. Remove imports in the old module that are no longer used, and don't copy
   unused ones into the new module (`python -m pyflakes <file>`).
5. Update `:func:` references in docstrings and parameter descriptions
   (e.g. `pypeitpar.py`), then regenerate `doc/pypeit_par.rst`.
6. Add a Sphinx API page for any new module (e.g.
   `doc/api/pypeit.core.wave_model.rst`) and list it in the matching `toctree`
   (`doc/api/pypeit.core.rst`).
7. Run the affected tests (`pytest pypeit/tests/test_wavemodel.py`, plus
   tests for callers such as flexure and flux calibration).

## Remaining work (Group B)

- **Pure data loaders:** `oh_lines`, `h2o_lines`, `thar_lines`. These stay
  outside core, or become core functions that take a file path or HDU while a
  thin non-core wrapper resolves the path with `dataPaths` / `io`.
- **`transparency`:** split it into a loader (non-core) and an
  interpolate-and-clip step (core) that takes `(wave_mod, tran_mod)`.
- **Model builders:** `nearIR_modelsky`, `optical_modelThAr`. A core version
  takes the line/template arrays as arguments. A non-core wrapper keeps the
  current signature for existing callers such as `core.flexure`.
- **Drivers:** `create_OHlinelist`, `create_ThArlinelist`. These stay outside
  core, or move once the model builders above have core versions.

## Open questions / cleanup

1. **`pypeit.PypeItError`.** `core.arc` and `core.wave` (both needed by
   `create_linelist`) import it. It is not yet covered by the allowed
   exceptions; `core.arc`'s other imports (`pypeit.log`, `pypeit.utils`) are.
2. **Debug plotting.** matplotlib is external, so it is allowed. If core
   should stay free of plotting, the `debug` branches in 6 functions (3 in
   each module) could move to a QA/plot module.
3. **Sphinx API page missing.** `doc/api/pypeit.core.wave_model.rst` does not
   exist yet (checklist step 6).
4. **Unused imports** (checklist step 4):
   - `core/wave_model.py`: `astropy`, `astropy.io.fits`.
   - `wavemodel.py`: `os`, `re`, `astropy`, `convolve`, `Gaussian1DKernel`,
     `Table`, `units`, `pypeit.core.arc`, `airtovac`, `IPython.embed`.
5. **Latent bug in `iraf_datareader`** (now in `core/wave_model.py`):
   `N_lines` is never set if no `features` line is found, and the path is
   built by string concatenation (`database_dir+id_file`).
