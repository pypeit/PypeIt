# `pypeit/wavemodel.py` dependency audit

Goal: identify which functions in `pypeit/wavemodel.py` can move into
`pypeit/core`, where a module may depend only on:

- the Python standard library,
- popular external packages (numpy, scipy, astropy, matplotlib),
- other `pypeit.core` modules.

Three exceptions are allowed:

- `pypeit.log` stays as an import in core modules.
- `pypeit.PypeItError` is allowed. `AGENTS.md` requires raising it for
  errors.
- `pypeit.utils` is acceptable for now. It will later be split into
  `pypeit.core.utils` and `pypeit.utils`.

The companion file `wavemodel_dependencies.csv` has the same per-function
information, one row per function, ready to import into a spreadsheet.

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

A cleanup pass then:

- removed unused imports from both modules (`pyflakes` reports none),
- added the Sphinx API page `doc/api/pypeit.core.wave_model.rst` and listed it
  in `doc/api/pypeit.core.rst`.

The unit test suite still passes after the cleanup (1106 passed, 0 failed).

| Module | Functions |
|---|---|
| `pypeit/core/wave_model.py` (core) | `blackbody`, `addlines2spec`, `conv2res`, `iraf_datareader`, `create_linelist` |
| `pypeit/wavemodel.py` (non-core) | `oh_lines`, `transparency`, `h2o_lines`, `thar_lines`, `nearIR_modelsky`, `optical_modelThAr`, `create_OHlinelist`, `create_ThArlinelist` |

## Module-level imports

### `pypeit/core/wave_model.py`

| Import | Category | Used by |
|---|---|---|
| `pathlib.Path`, `re` | stdlib | `iraf_datareader` |
| `scipy` (bare; uses `scipy.interpolate`) | external | `create_linelist` |
| `numpy` | external | all |
| `matplotlib.pyplot` | external | debug plots in `blackbody`, `addlines2spec`, `conv2res` |
| `astropy.convolution` | external | `conv2res` |
| `astropy.table.Table` | external | `create_linelist` |
| `astropy.units` | external | `create_linelist` |
| `astropy.constants` | external | `blackbody` |
| `pypeit.log` | non-core, **allowed** | all |
| `pypeit.PypeItError` | non-core, **allowed** | `iraf_datareader` |
| `pypeit.core.arc` | core | `create_linelist` (`detect_lines`) |
| `pypeit.core.plot` | core | debug plots (`pyplot_rcparams*`) |
| `pypeit.core.wave` | core | `create_linelist` (`airtovac`) |

### `pypeit/wavemodel.py`

| Import | Category | Used by |
|---|---|---|
| `scipy` (bare; uses `scipy.interpolate`) | external | `transparency`, `nearIR_modelsky`, `optical_modelThAr` |
| `numpy` | external | all |
| `matplotlib.pyplot` | external | debug plots in `transparency`, `nearIR_modelsky`, `optical_modelThAr` |
| `astropy.io.fits` | external | `nearIR_modelsky`, `optical_modelThAr` (optional output file) |
| `pypeit.core.plot` | core | debug plots |
| `pypeit.core.wave_model` | core | `nearIR_modelsky`, `optical_modelThAr`, `create_OHlinelist`, `create_ThArlinelist` |
| `pypeit.log` | non-core, **allowed** | all |
| `pypeit.dataPaths` | **non-core** | `oh_lines`, `transparency`, `h2o_lines` |
| `pypeit.io` | **non-core** | `thar_lines` (`load_thar_spec`) |

The bare `import scipy` followed by `scipy.interpolate.*` is safe. scipy loads
the subpackage on first access. This was tested with scipy 1.17.1, and PypeIt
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
| 4 | `iraf_datareader` | `core/wave_model.py` | 206 | pathlib, re, numpy | – | – | – | **A** (done) |
| 5 | `create_linelist` | `core/wave_model.py` | 265 | numpy, scipy.interpolate, astropy.units, astropy.table | arc, wave | – | – | **A** (done) |
| 6 | `oh_lines` | `wavemodel.py` | 23 | numpy | – | **dataPaths** | – | **B** |
| 7 | `transparency` | `wavemodel.py` | 38 | numpy, scipy.interpolate, mpl | plot | **dataPaths** | – | **B** |
| 8 | `h2o_lines` | `wavemodel.py` | 100 | numpy | – | **dataPaths** | – | **B** |
| 9 | `thar_lines` | `wavemodel.py` | 118 | numpy | – | **io.load_thar_spec** | – | **B** |
| 10 | `nearIR_modelsky` | `wavemodel.py` | 142 | numpy, scipy.interpolate, astropy.io.fits, mpl | plot, wave_model | – | blackbody\*, oh_lines, addlines2spec\*, h2o_lines, conv2res\* | **B** (indirect dataPaths) |
| 11 | `optical_modelThAr` | `wavemodel.py` | 304 | numpy, scipy.interpolate, astropy.io.fits, mpl | plot, wave_model | – | thar_lines, conv2res\* | **B** (indirect io) |
| 12 | `create_OHlinelist` | `wavemodel.py` | 424 | numpy | wave_model | – | nearIR_modelsky, create_linelist\* | **B** (indirect dataPaths) |
| 13 | `create_ThArlinelist` | `wavemodel.py` | 499 | numpy | wave_model | – | optical_modelThAr, create_linelist\* | **B** (indirect io) |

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
| `doc/api/pypeit.core.wave_model.rst`, `doc/api/pypeit.core.rst` | `pypeit.core.wave_model` | Sphinx API page (added) |

`core/flexure.py` still imports the non-core `pypeit.wavemodel`. That stays
true until `nearIR_modelsky` has a core version.

## Checklist for moving a function into core

The first move broke three modules because these steps were not in the plan.
Use them for every Group B move:

1. Copy every module-level import the moved code uses, including
   `from pypeit import log`. Errors raised in new or changed code use
   `PypeItError` (`from pypeit import PypeItError`), as `AGENTS.md` requires.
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
   tests for callers such as flexure and flux calibration). New test asserts
   carry a message describing the expected behavior.
8. Add an entry to the in-development release notes
   (`doc/releases/3.1.0dev.rst`). Moving a function is a Python API change,
   which `doc/installing.rst` does not count as breaking unless the function
   is documented as a public interface, so it goes under "Under-the-hood
   Improvements".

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

1. **Debug plotting.** matplotlib is external, so it is allowed. If core
   should stay free of plotting, the `debug` branches in 6 functions (3 in
   each module) could move to a QA/plot module.
2. **`iraf_datareader` limitations.** The function has no callers in the repo.
   It still assumes the file holds a single `identify` record whose feature
   rows start on line 11. A file with several records returns rows from the
   first record but the count from the last, without an error. Fixing this
   needs a parser for the `begin identify` blocks.

   Two earlier bugs are fixed, with tests in `pypeit/tests/test_wave_model.py`:
   - It now raises `PypeItError` when the file has no `features` line, instead
     of `UnboundLocalError`. The regex also accepts spaces as well as a tab.
   - It now builds the path with `pathlib`, so `database_dir` works with or
     without a trailing slash.
