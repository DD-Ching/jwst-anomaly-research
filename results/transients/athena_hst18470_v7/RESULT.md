# SN Athena in HST 18470 visit 7: result (2026-12-23 00:2xZ)

**Frozen-rule outcome: `not seen`** at both positions (`summary.json`, `forced.json`, `stamps.png`; rule frozen in
`../athena_hst18470_v5/PLAN.md`). Visit 7 (`ifu907010`, WFC3/IR F105W, MJD 61396.46 = 2026-12-22) vs visit 1:

| Position | Δ (nJy) | σ_d (nJy) | z | `appeared` needs Δ ≥ | decision |
|---|---|---|---|---|---|
| Athena-2 (12781) | −7.0 | 42.1 | −0.17 | 210.3 | not seen |
| RELICS glafic 7.6″ | +14.2 | 40.2 | +0.35 | 200.9 | not seen |

Visits 1–6 reproduce the v6 `forced.json` numbers exactly. Stamps looked at: no point source at either cross in visit
7; the host is rotated with the roll (drz frames are not north-up) and keeps the same offsets from the cross and the
neighbouring compact source as in visits 1–6.

**Acquisition route (only deviation).** At 00:1xZ MAST's file server served `ifu907010_drz.fits` (last-modified
2026-12-22 22:52:34 GMT, 12,695,040 bytes) while `Observations.query_criteria(obs_id="ifu907010")` still returned no
row, so the frozen script reported `visit not available` (interim result, 23:3xZ). `direct_drz.py.txt` feeds the
directly downloaded file to the frozen script's own photometry; nothing else changes.

**Superseded interim:** the exploratory FLT quick-look (`flt_quicklook.json`, `flt_stamps.png`,
`flt_quicklook.py.txt`; Athena-2 z −0.98, glafic z +0.74) agrees with the drz result.

**Reading:** both windows stay open (discovery team to early Mar 2027; RELICS glafic 2027-09-14 to 2027-11-22). No
lens-model residual. **Next:** repeat at the next public HST 18470 visit and the JWST 12781 epochs (2027-01/02).
