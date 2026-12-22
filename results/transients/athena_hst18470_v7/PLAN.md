# SN Athena reappearance in HST 18470 visit 7: plan (written before measuring, 2026-12-22)

## Question
Has the next image of SN Athena (MACS J0417 h002, D-034 / #323) appeared in HST 18470 visit 7 (`ifu907010`,
WFC3/IR F105W, exposures `ifu907inq/ioq/iqq`, MJD 61396.46 = 2026-12-22 ~11:07 UTC; `t_obs_release` 61396.95; public
per MAST CAOM TAP `dbo.ObsPointing`, 2026-12-22 23:1xZ, 39 rows)? First public visit since visit 6
(`results/transients/athena_hst18470_v6/`).

## Predictions, ordinary explanations, method and rule
Unchanged from `results/transients/athena_hst18470_v5/PLAN.md` (frozen): same two positions, same photometry
(`scripts/athena_hst18470.py`), visit 7 compared with visit 1. **Rule (ASSUMPTION):** `appeared` if
Δ = F₇ − F₁ ≥ 5 σ_d at either position **and** a point source is visible at that position in the visit-7 stamp
(looked at); `not seen` if Δ < 3 σ_d at both; otherwise `undetermined`. A filter other than F105W gives
`undetermined` (filter mismatch).

## What would change the plan
`appeared` → the discovery team's window holds and our RELICS glafic window (2027-09-14 to 2027-11-22, #309) is too
late (an ordinary model error, not an anomaly); notify the owner. `not seen` → the window stays open to early
Mar 2027; repeat at the next public visit.
