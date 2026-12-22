# HostSub_GP + PypeIt: proposed answers to the clarifications

- **Version:** 0.1 (draft)
- **Date:** 2026-12-21
- **Answers:** the Clarifications section of
  [hostsub_workflow.md](https://github.com/lordrick94/PypeIt_Hostsub_GP/blob/hostsub_gp/dev_hostsub/design/hostsub_workflow.md)
  v0.1 (2026-10-18), cited below as "the workflow doc".
- **Status:** Q1 and Q11 are decided. The rest are proposals for review: each
  gives a recommendation, the reason, and what it would change.
- **Context:** the first user is the LRIS ADAP pipeline
  (`lris_adap` repository, `hostsub_plan.md`), which runs every step unattended
  on a Kubernetes cluster from a container image. Several answers are shaped
  by that.

## 1. Re-audit of the PypeIt interface (supersedes §2 of the workflow doc)

Checked on branch `add_hostsub` (`8de35e286`, `develop` as of 2026-12-21),
against HostSub_GP `d456a49` (its latest commit), in the `hostsub` conda env
(Python 3.12, matching the cluster image). Signatures were read with
`inspect`. The load path was also run on a real LRIS red mark4 reduction
(SN2022vfm, 2022-09-22) written by this branch.

| Row | API | Status on `add_hostsub` | Change since the workflow doc |
|---|---|---|---|
| 1 | `InputFile` subclass | **OK** (attributes and `from_file` unchanged) | none |
| 2 | `PypeItFile.from_file` | **OK**; `hostsub_setup` ran on a current `.pypeit` file | none |
| 3 | `SpecObjs.from_fitsfile`, `name_indices`, `NAME` parsing | **OK** | none |
| 4 | `Spec2DObj.from_file(file, detname)` | **OK for files written by this branch.** Files from older PypeIt are refused: `Spec2DObj` is now 1.1.2 and `SlitTraceSet.pad` changed type, so even `chk_version=False` fails. | **new** |
| 5 | `AllSpec2DObj.write_to_fits` | OK (signature) | see §4 |
| 6 | `CR = 2**1`, `OFFSLITS = 2**4` literals | OK (values unchanged) | none |
| 7 | `CoAdd2D.default_basename` | OK | none |
| 8 | `SpecObj.BOX_RADIUS` | **BROKEN** (now `BOX_R_PIX`) | none |
| 11 | `extract.extract_boxcar(..., sobj)`, `extract.extract_optimal(..., spec=sobj)` | **BROKEN**: both now take arrays (`box_radius, trace_spat, ...`), not a `SpecObj` | `extract_optimal` is also affected |
| 12 | `extract.fit_profile` | **BROKEN**: moved to `pypeit.core.spatialprofile.fit_profile` | none |
| 13 | `skysub.optimal_bkpts`, `skysub.skyoptimal` | OK (signatures) | none |

Rows 8, 11 and 12 are only on the `--coadd2d` spec1d writer path.

LRIS-specific checks of `SpecData.from_pypeit` (all **OK** for the three
ADAP spectrographs):

- The detector it assumes (`DET02` for `keck_lris_blue` and `keck_lris_red`,
  `DET01` for `keck_lris_red_mark4`) matches the ADAP `.par` files, which set
  `detnum = [2]` for the first two.
- The spec2d primary header carries `FILENAME`, `BINNING`, `ROTPOSN`,
  `SLITNAME`, `RA` and `DEC` for all three, in every PypeIt version on disk.
- `BINNING` in the spec2d header is PypeIt's (spectral, spatial) string, so
  HostSub's `split(',')[1]` is the spatial binning. The 0.135″ plate scale is
  right for all three.
- On SN2022vfm it gave 0.27″/pix, a 1.0″ slit, seeing 0.71″ from the
  standard, in 61 s and 2.2 GB peak memory.

Problems found that are **not** in the workflow doc:

1. **HostSub_GP cannot finish a run with the matplotlib it requires.** It
   calls `matplotlib.cm.get_cmap` in 7 places (`host_model.py`,
   `spec_model.py`); that function was removed in matplotlib 3.9, and
   HostSub_GP's own `pyproject.toml` requires matplotlib ≥ 3.10.5. The first
   QA plot raises `AttributeError`. The fix is mechanical
   (`matplotlib.colormaps[name]`).
2. **`SpecData.from_pypeit` already contacts the network.** It builds the host
   prior while loading, so it downloads PS1 (and tries SDSS) cutouts into
   `./ps1_cutout`, `./sdss_cutout` in the *current directory*, and tries
   astrometry.net. Without an API key, astrometry.net logs an `[ERROR]` per
   filter and falls back to the survey WCS, and the run continues.
3. **It uses NaN as a mask** (`flux[bpmmask != 0] = np.nan`, NaN outside the
   slit), which PypeIt code must not do. This matters only for code that
   moves into PypeIt (Q3).
4. **The preprocessing cache is large**: 170 MB for one binned mark4
   exposure.
5. `jax._src.typing` (a private JAX module) is still imported in 8 modules.
6. **HostSub_GP forces LaTeX text rendering.** `_utils/_plt.py` sets
   `text.usetex = True` on import, so every QA plot needs a TeX install with
   the `cm-super` fonts. The cluster image has no TeX at all. With usetex off,
   one label (`\r{A}` in `spec_model.py`) still fails, because matplotlib's
   mathtext doesn't support it; `\AA` works.
7. **The rewritten skymodel contains NaN.** 1739 pixels of the `_hostsub`
   skymodel are NaN; 96% of them are flagged `OFFSLITS`, but 74 are not
   masked at all. PypeIt's coadd2d and extraction will propagate those NaNs.

### End-to-end run

`hostsub_setup` + `hostsub` (per-exposure mode, no `--coadd2d`) on one
SN2022vfm red mark4 exposure plus the G191B2B standard. It used scratch
copies of the files and workarounds for items 1 and 6: `cm.get_cmap` shimmed,
`usetex` off, `\r{A}` changed to `\AA` in a scratch copy of HostSub_GP.
`ra`/`dec` were the header pointing and `z` was unset, so this tests the
plumbing, not the science.

- **Completed** in 2 min 21 s wall time (CPU JAX), **9.0 GB peak memory**.
  The ADAP `pypeit` step peaked at 9.0 GB too, so the hostsub Job needs a
  similar memory request.
- Wrote all QA (`host_prior`, `raw`, `pred`, `host_profile_*`, `sci`,
  `writeback_native`) and `Science_hostsub/spec2d_*_hostsub.fits`.
- **Write-back (row 5) works:** the `_hostsub` file reads back with
  `Spec2DObj.from_file(..., chk_version=True)`. `sciimg` and the primary
  header are unchanged, `skymodel` is replaced, and `OFFSLITS` grows from
  5.83 M to 8.33 M pixels (outside the modeled region). The NaNs (item 7) are
  the one defect.
- Disk use per exposure: 307 MB `_hostsub` spec2d (a full copy), 170 MB
  `_preproc`, 42 MB `_rect`, and 5 × 23 MB PS1 cutouts, which go into the
  directory the script is run from.

## 2. Answers

### Q1. Local environment — decided

Conda env `hostsub`, Python 3.12 (the cluster image is Ubuntu 24.04, Python
3.12; HostSub_GP needs ≥ 3.12). PypeIt editable from this checkout with
`[dev]`, HostSub_GP editable from a clone pinned at `d456a49`, plus the
`lris_adap` runtime packages. The cluster image builds the same stack with
`--build-arg PYPEIT_BRANCH=add_hostsub --build-arg HOSTSUB_GP_COMMIT=...`
(tag `adap_2023_hostsub`).

### Q2. Upstream HostSub_GP

**Proposal: patch upstream, and keep pinning a commit.** Send Chang Liu
small PRs, most urgent first:

1. Make it run as installed (each one blocks every run today):
   `cm.get_cmap` → `matplotlib.colormaps`; don't force `text.usetex`
   (or make it an option, default off); `\r{A}` → `\AA`.
2. No NaN in the written skymodel (§1, item 7): fill or mask those pixels
   before writing.
3. Rows 8, 11, 12: `BOX_R_PIX`, the array signatures of `extract_boxcar` /
   `extract_optimal`, `spatialprofile.fit_profile` (only if the coadd mode
   is kept; see Q7).
4. A cutout directory argument instead of `./<survey>_cutout`, and a switch
   to skip astrometry.net (Q10).
5. Public `jax.typing` instead of `jax._src.typing`.

Until a fix is merged upstream, pin a commit on a fork rather than patching
at install time. **Needs from you:** whether Chang Liu is in the loop, and
whether a fork (e.g. under `pypeit/`) is acceptable as the pin.

### Q3. Where the PypeIt-facing layer lives

**Proposal: yes, in two phases.**

- **Phase 1 (to get ADAP running):** `pypeit_hostsub` calls
  `SpecData.from_pypeit` and `update_pypeit_skymodel` as they are. The load
  path works for all three LRIS spectrographs on this branch (§1), and LRIS
  is all ADAP needs.
- **Phase 2:** move loading, trace choice, geometry and write-back into
  PypeIt, and call HostSub_GP through `SpecData.__init__`, which already takes
  plain arrays and scalars (`pixel_scale`, `center_ra/dec`, `slit_wid`,
  `position_angle`, `spat_resln`, `spec_resln`, `dist`, `waveimg`, `flux`,
  ...). That removes the hard-coded instrument list and header parsing,
  the spec2d datamodel coupling, and the NaN masking, and takes geometry from
  `Spectrograph`/`SlitTraceSet`.

Phase 1 costs little that phase 2 throws away: the `[hostsub]` parameters,
target/frame selection and the script are the same in both.

### Q4. Per-target parameters

**Proposal: P2** (`[hostsub][[targets]][[[NAME]]]`), keyed by the `target`
column of the `.pypeit` data block (matched with `target_matches`).

For ADAP each `.pypeit` file holds one target and one night, so the pipeline
writes one subsection; P2 still reads well for a person with several targets
in one file. P1 repeats values per frame, and P3 is error-prone. The cost is
a small ParSet container for named children, which is new code with tests.

Note for ADAP: the sheet's `Name` (e.g. `SN2022vfm`) is not the `.pypeit`
`target` (`2022vfm`, from `TARGNAME`), so the ADAP generator has to write the
subsection under the `.pypeit` name.

### Q5. Parameter naming and the master switch

**Proposal: no master switch.** Under approach C, running `pypeit_hostsub`
*is* the switch, and `run_pypeit` never reads `[hostsub]`; K2 (unchanged
output when off) holds by construction. Which targets to process is given by
the `[[targets]]` subsections (default: all of them).

Keep "classic" mode, as `[hostsub] mode = gp | classic` (default `gp`): it
is the cheap diagnostic users already reach for, and it costs one branch.

### Q6. Outputs

**Proposal: a `Science_hostsub/` sibling of `Science/`**, as the code does;
fix the cookbook instead.

- Putting `_hostsub` files in `Science/` would change what downstream tools
  see. In ADAP, `run_flux.py` runs `pypeit_flux_setup` on `Science/`, which
  would pick up any `spec1d_*_hostsub.fits`.
- QA goes under `QA/` as `QA/hostsub/` and the cutouts under
  `Science_hostsub/cutouts/` (not the current directory).
- `_preproc`/`_rect` caches stay on disk under `Science_hostsub/cache/` so
  that reruns are cheap, but they are documented as intermediates, not
  products. At ~210 MB per exposure (`_preproc` + `_rect`), the ADAP
  pipeline should not upload them.
- The `_hostsub` spec2d is a full copy of the original (307 MB for one mark4
  exposure). Phase 2 could write only the replaced `skymodel` and mask, but
  `pypeit_coadd_2dspec` needs a complete spec2d, so phase 1 keeps the copy.

### Q7. The coadd step

**Proposal: (ii)**, write a ready-to-run `.coadd2d` file listing the
`_hostsub` spec2d files, with `offsets = 0,...` as the cookbook recommends.
Do not run coadd2d inside `pypeit_hostsub` (iii): `pypeit_coadd_2dspec`
already does that, and ADAP has `run_coadd2d.py` with its own grouping and
offset handling.

**HostSub's own `--coadd2d` mode is out of scope for phase 1.** Its spec1d
writer is the broken path (rows 8, 11, 12), and it duplicates PypeIt's
coadd2d extraction. Revisit if modeling the coadd gives better host
subtraction than modeling each exposure; that is a science question for
Chang Liu.

### Q8. Every exposure rewritten with the last exposure's model

**Proposal: treat it as a bug and use each exposure's own model.** In the
per-exposure mode `hostsub.py` already fits every exposure, then rewrites
all of them with the last fit and discards the others. Using each fit for its
own exposure costs nothing extra. It also stops one exposure's sky residuals
(sky lines vary between exposures) being written into the others. Ask Chang
Liu whether the comment ("intentionally ... expected to be coadded")
reflects a reason we are missing.

### Q9. Recommended reduction settings

**Proposal: warn, don't enforce or set them.** `pypeit_hostsub` reads the
reduction's parameters and warns if `tracethresh` > 5 or `no_local_sky` is
False. Changing them in `run_pypeit` would break K2.

For ADAP this is decision L4 of `hostsub_plan.md`. `no_local_sky = True`
changes object finding, and so the spec1d files that sensfunc, flux and the
1d coadd use.

### Q10. Network

**Proposal: an optional cutout directory, plus astrometry.net off by
default.**

- `[hostsub] cutout_dir`: reuse cutouts found there, download only what is
  missing. This gives offline runs (CI, dev suite) and avoids re-downloading
  on every rerun.
- `[hostsub][[host_prior]] astrometry_net = False` by default. It needs a
  per-user API key, and the survey WCS is what it falls back to anyway. In a
  pod it would mean a secret to manage.
- Neither needs a pre-downloaded cutout directory to exist for normal use;
  the ADAP pods have egress.

### Q11. Instruments for validation — decided

LRIS: `keck_lris_red`, `keck_lris_blue` and `keck_lris_red_mark4`, with
datasets being compiled now (SN2022vfm red mark4 is the first). Binospec,
ALFOSC and FORS2 are out of scope for validation.

### Q12. Base branch

**Proposal: `develop`**, through `add_hostsub` (which already tracks
`develop` and carries the `lris_adap` changes ADAP needs). Rows 11–12 are
avoided in phase 1 by leaving out HostSub's coadd mode (Q7). A PR to
`pypeit/PypeIt` would need the `lris_adap`-only commits separated out first.

## 3. What this unblocks

With Q2–Q10 agreed, phase 1 is: `HostSubPar` (global keys + P2 targets
container), `pypeit_hostsub` (frame/standard/object selection from
`PypeItMetaData`, calls into HostSub_GP, writes `Science_hostsub/` and the
`.coadd2d` file), docs and unit tests. The HostSub_GP PRs in Q2 (at least
items 1 and 2) must land, or be pinned on a fork, first.

## 4. Open items

- Run the same chain on `keck_lris_blue` and `keck_lris_red` data from the
  validation set, and on a multi-exposure night (Q8 matters only there).
- Run with a real transient position and host redshift, and look at the QA,
  to check the science and not just the plumbing.
- Run `pypeit_coadd_2dspec` on the `_hostsub` files once the NaN fix exists.

## Changelog

- **0.1 (2026-12-21):** First draft, with the interface re-audit and one
  end-to-end run on SN2022vfm.
