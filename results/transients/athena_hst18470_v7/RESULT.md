# SN Athena in HST 18470 visit 7: interim result (2026-12-22 23:3xZ)

**Frozen-rule outcome: `undetermined` (visit 7 drizzled product not yet in MAST).** At 23:2xZ MAST lists only the
three visit-7 exposures (`ifu907inq/ioq/iqq`, F105W, 249 s each, `_flt` / `_ima`); the association `ifu907010` and its
`_drz.fits` are not processed yet, so `scripts/athena_hst18470.py` (frozen in `../athena_hst18470_v5/PLAN.md`)
returns `visit not available` (`summary.json`). Visits 1–6 reproduce the v6 `forced.json` numbers exactly.

**Exploratory FLT quick-look (not the frozen rule; `flt_quicklook.json`, `flt_stamps.png`, script
`flt_quicklook.py.txt`).** Same 0.2″ aperture, 0.6–1.0″ annulus and 300 random-aperture errors on each F105W `_flt`
(header WCS via `all_world2pix`), visit 7 (3 exposures) vs visit 1 (its 3 exposures plus the 3 HAP `hst_18470`
copies of the same exposures; a duplicate, so σ is underestimated):
- Athena-2 position: Δ = −42 ± 43 nJy (z −0.98); RELICS glafic position: Δ = +31 ± 42 nJy (z +0.74).
- Stamps looked at: no new point source at either position in the three visit-7 exposures. Visit 7 is at a different
  roll and FLTs are not north-up, so the host appears rotated; the FLT header WCS was not checked against the
  drizzled astrometry (an error ≳ 0.2″ would move the aperture off the position): ASSUMPTION.
- Reading: consistent with `not seen` (an `appeared` at ≥ 5 σ_d would need Δ ≳ 210 nJy), exploratory only.

**Next:** when `ifu907010_drz.fits` is public, run
`python scripts/athena_hst18470.py <data> results/transients/athena_hst18470_v7 ifu901010 ... ifu907010`, look at
`stamps.png`, record the frozen outcome here and in CHANGELOG (D-034 addendum).
