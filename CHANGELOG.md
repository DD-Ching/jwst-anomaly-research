# Changelog

Newest first. Results, failed approaches and the handoff state; not a diary.

## 2026-12-06: X3 G2 plan frozen before any DR4 light curve (execution waits for the owner)
- **Question:** with the DR4 reopen condition met (2026-12-03), how should G2 run so that it tests W3 on unseen data
  only and stays inside the 4 h stage budget?
- **Result:** plan only, no data read (`docs/state/units/X3.md`, "G2 plan"). It splits DR4 into new sources (N1) and
  post-2017-05-28 epochs of DR3 GAPS sources (N2), keeps the G1 screen and vetting frozen, re-calibrates on DR4 dev
  against gates C1′–C4′, and uses epoch astrometry only to describe flags with G ≤ 17. A joint likelihood over the
  whole sample was rejected: the capability is narrow and it would need the 62 TB table.
- **Handoff:** P1 (data route, metadata only) starts once the owner authorizes G2; the trial ended before G2.

## 2026-12-03: X3 reopen condition met: DR4 epoch astrometry has honest per-CCD AL errors at or below the assumption
- **Question:** does DR4 `epoch_astrometry` carry AL coordinates, scan angles and σ for G ≲ 17 sources at the
  per-transit precision the X3 G2 measurability table assumed (0.11 / 0.28 / 0.73 mas at G 15 / 17 / 19)? Decision
  rule in `docs/state/units/X3.md` (2026-12-03 section).
- **Result** (`results/x3/g2_dr4_astrometry_check.json`, `scripts/x3_dr4_astrometry_check.py`): released DR4 docs
  (§25.3.1) keep the fields. On X3 dev sources, the per-transit formal σ_AL is ≈ 0.08–0.12 mas at G 15–16, ≈ 0.2 at
  G 17 and ≈ 0.65 at G 19. A 5-parameter AL fit gives χ²_red 0.92–1.11 for every zero-excess-noise source, and one
  excess-noise source does not fit (χ²_red 92). Condition met; the G2 table is conservative. Not yet a search and
  no candidate.
- **Live check still owed for #1319:** `pytest --run-network tests/test_w3_gaia.py` 1 failed / 8 passed at 03:09Z.
  The TAP events query still returns HTTP 429 (anonymous queue cap), but DataLink answers (this check used it).
- **Failed approach:** 10 parallel DataLink requests mostly got empty replies (curl exit 52), so the script now
  fetches sequentially with back-off.
- **Live check done 14:20Z:** `pytest --run-network tests/test_w3_gaia.py` 9 passed; Gaia live tests in
  `test_crossmatch.py` 8 passed; offline 2656 passed. `/code-review` (low) on the full #1319 diff: no findings.
- **Handoff:** X3 G2 development needs a frozen plan first (X3.md "Next"). #1319 is merge-ready; cloud sessions
  have no GitHub MCP merge tool since 2026-11-30, so merges wait for the owner or a local session.

## 2026-12-02: Gaia DataLink now defaults to DR4; DR3 epoch photometry requests pin `RELEASE=Gaia DR3` (#1318)
- **Question:** with the Gaia archive back after the DR4 deployment (TAP answers again at 11:10Z, `gaiadr4` schema
  listed), do the #1318 Gaia live tests pass?
- **Result:** `test_live_gaia_field_backend` passes; `test_live_gaia_events_methods_and_one_light_curve` failed with
  `KeyError: 'g_transit_time'`. The data server now resolves a bare `source_id` to **DR4** epoch photometry
  (`g_obs_time, g_flux, ...`, solution_id 4545785689505005588); with `RELEASE=Gaia DR3` it returns the DR3 columns
  (checked on 4042390512917208960). `gaia_mulens._fetch_batch` and the `w3_gaia.py manifest` URIs now name the
  release (`DATALINK_RELEASE`); the unit test asserts it. Offline suite 2654 passed; the live re-run after the fix
  hit TAP / DataLink HTTP 503 (archive flapping on release day), so the live check is still owed.
  12:10Z re-check: the fixed `_fetch_batch` on 4042390512917208960 returns DR3 columns (`g_transit_time, ...`,
  38 epochs); the live test still fails before DataLink, at the TAP events query (HTTP 429, archive rate-limiting).
- **X3 G2 (documents and TAP metadata only, no data read):** DR4 `epoch_astrometry` and `epoch_photometry` are
  DataLink-only (not TAP tables); `epoch_photometry` lists 121,845,163,512 rows (7.2 TB). ESA's DR4 content page is
  still dated 14 September 2026 and gives no per-transit AL precision, so X3 stays paused.
- **Failed approach:** none. **Handoff:** re-run `pytest --run-network tests/test_w3_gaia.py` once the archive is
  stable; then the full live suite for #1318 (CDS still down). Any X3/W3 DR3 light curve cached on 2026-12-02 without
  the fix may hold DR4 columns: delete such cache files (header starts `solution_id,source_id,transit_id,g_n_obs`).
- **16:10Z re-check:** still `1 failed, 8 passed` (`tests/test_w3_gaia.py`, HTTP 429 at the TAP events query). The
  429 page says "User (anonymous) has reached the maximum number of jobs allowed per user in the queue (50)": an
  archive-wide per-anonymous-user job cap on release day, not a request-rate bug in our code, so no retry logic added.

## 2026-11-24: SN Athena not seen in the new HST 18470 visit 6 (D-034 addendum)
- **Question:** has the next SN Athena image appeared in HST 18470 visit 6 (`ifu906010`, F105W, 2026-11-24, public
  the same day)? Plan committed before measuring (`results/transients/athena_hst18470_v6/PLAN.md`).
- **Result:** `not seen` at both positions (Athena-2 −0.65 σ_d, RELICS glafic +0.21 σ_d; `appeared` would need
  ≥ 207 / 230 nJy); stamps looked at; visits 1–5 reproduce the v5 numbers exactly. Both windows stay open.
- **Failed approach:** none. **Services:** CDS XMatch no connection, VizieR and SIMBAD TAP 404 (19:10Z); #751 waits.
- **Handoff:** re-run at the next public HST 18470 visit (MAST CAOM TAP, proposal 18470, now 31 rows) and the JWST
  12781 epochs (2027-01/02).

## 2026-11-23: weekly network run diagnosed: CDS incident, flaky CfA VizieR, IDIA mirror added (D-006 addendum)
- **Question:** why did weekly run 45235928653 fail (#819) after the CfA fallback landed?
- **Result:** 9 failed / 2674 passed, all upstream. CDS's home page states a cybersecurity incident (notice updated
  2026-11-18) and lists mirrors. New: `test_cds_mirror::test_live_some_server_answers` failed because the CfA mirror
  returned a header-only answer to the Hipparcos probe (reproduced at 19:12Z, then recovered); cdsarc `/ftp/` now
  answers the CDS 404 page instead of timing out (El Gordo ×3, pinned chains, A370 buffalo). SIMBAD TAP 404 (2 tests)
  and XMatch timeout as before; the SIMBAD CfA `mirror` backend test passed.
- **Change:** `cds_mirror` adds `vizier.idia.ac.za` as the third server, probe timeout 15 → 30 s.
  `pytest --run-network tests/test_cds_mirror.py` 8 passed.
- **Failed approach:** no mirror serves cdsarc files (CfA / IDIA `ftp/cats` 404, NAOJ 503, China-VO no connection).
- **Handoff:** cdsarc, SIMBAD-CDS and XMatch tests wait for CDS; a header-only CfA answer could masquerade as an
  empty result (D-006 addendum 2026-11-23). #751 still waits.

## 2026-11-21: VizieR falls back to the CfA mirror while CDS answers 404 (D-006 addendum)
- **Question:** can the VizieR-dependent live tests in #819 run while `vizier.cds.unistra.fr` returns a 404 page?
  Plan and gate first (`results/vizier_mirror/PLAN.md`).
- **Result:** `vizier.cfa.harvard.edu` reproduces the CDS-recorded expectations exactly (M0717 4082 / 4082 / 2928);
  new `jwst_anomaly.cds_mirror` (CDS first, mirror second), used by all 8 astroquery `Vizier` scripts.
  `test_fetch_m0717_live` and `test_gaia_stars_live_query` pass with `--run-network`; offline suite 2652 passed.
- **Failed approach:** no reachable mirror for cdsarc FTP files (`cdsarc.cfa.harvard.edu` resets;
  `vizier.cfa.harvard.edu/ftp/...` 404), TAPVizieR or XMatch, so the El Gordo, A370 buffalo and SMACS XMatch live
  tests still wait on CDS. The mirror failed one probe request out of several, hence 2 attempts.
- **Handoff:** after the 2026-11-23 weekly run, #819 should be down to the cdsarc / XMatch failures; #751 still waits.

## 2026-11-20: S1063 1316 / 1557: first 116.28VK.001 release assessed, not material
- **Question:** does the first newly public MUSE cube (release date 2026-11-20) materially improve the 1316 / 1557
  spectroscopy (reopen condition of the 2026-10-16 owner decision)? Metadata only, no download.
- **Result** (`results/screening_2026_10_24/SCREEN.md` "Re-assessment 2026-11-20"): one cube, 2.5 ks, covers 1316
  (≈ 32 ks already); +4 % depth: not material. All 19 cubes by 2027-03-12 add ≤ 27 ks (1316) and ≤ 38 ks (1557).
- **Failed approach:** none. **Services:** CDS XMatch reset (10:09Z), #751 waits; HST 18470 unchanged (30 rows).
- **Handoff:** re-assess S1063 1316 after 2027-01-12 and 1557 after 2027-03-12; queue otherwise blocked on owner decisions.

## 2026-11-09: end-of-trial review of D-083 (owner decision pending)
- **Question:** what did the 2026-10-12 → 2026-11-09 exploration trial deliver, and should it continue, change or stop?
- **Result** (`docs/audits/2026-11-09-trial-review.md`, D-083 addendum): ≈ 227 self-estimated run-hours over 565 tally rows; shares 23 / 14 / 35 / 27 % (routine / high-risk / verification / upkeep) against 45 / 30 / 15 / 10; high-risk 0 % from W44. No real candidate; 4 vetted hits stay inconclusive; needs-human backlog 27. Recommendation: adjust.
- **Failed approach:** none. **Services:** CDS XMatch and SIMBAD TAP still reset (03:12Z); #751 waits.
- **Handoff:** the owner decides on the review's five points; until then the trial rules stay in force unchanged.

## 2026-11-09: `arcs` single-component anti rows after vetting: excess not supported (D-024 addendum 20)
- **Question:** does addendum 9's post hoc single-component anti excess (3 vs 0.631, P 0.024) survive addenda 13 and 19
  (2194 `model_sensitive`, 581 a GLAFIC member)? Plan first (`results/arcs/anti-ledger/PLAN.md`); stored census only.
- **Result** (`RESULT.md`, `summary.json`): stored split reproduced; primary 1 vs 0.572, P 0.440 → `single-component
  excess not supported after vetting (post hoc)`; 581 kept as an arc: P 0.114. Looked at `anti_bands.png`. No candidate.
- **Failed approach:** none. **Services:** CDS still resets (00:09Z); #751 waits.
- **Handoff:** the `arcs` anti line in the replication fields is closed except the single row MACS0308 2157
  (deeper spectroscopy or a JWST grism; none public). No further `arcs` anti work is queued.

## 2026-11-08: `arcs` RXC J0600 581: the GLAFIC v3 model treats it as a cluster member (D-024 addendum 19)
- **Question:** does GLAFIC's galaxy-scale κ peak at 581 (addendum 18, post hoc) mean the model treats 581 as a
  member? Plan frozen first (`results/arcs/kappa-members-581/PLAN.md`); peak and gate functions unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`): on 116 NED spectroscopic galaxies a κ peak marks members (recall 0.854
  GLAFIC / 0.805 Lenstool of 41) and no background galaxy (0 / 60): gate passes. GLAFIC has a peak on 581 → `member
  (model input)`; Lenstool has none. 581's GLAFIC `anti` row is not a lensing residual; only Lenstool treats it as an
  arc. Looked at `kappa_581.png`. No flag, no candidate.
- **Failed approach:** none. **Services:** archive.stsci.edu and NED TAP work (proxy + certifi bundle); CDS still
  resets (23:08Z); #751 waits.
- **Handoff:** 581 now hinges on membership (spectroscopy); weight it as a likely member in any pooled anti tally.
  2157 needs deeper spectroscopy or a JWST grism.
- **Feasibility (not stored, counted 23:27Z):** the same κ-peak test for MACS0308 2157 cannot pass gate G: NED `objdir`
  has 1 spectroscopic G / G_Lens galaxy within 2′ of the cluster (0 members, 1 background; needs ≥ 8 each). Not run.

## 2026-11-08: `arcs` RXC J0600 581 under the GLAFIC v3 realisations: `undetermined`, the 0.4″ grid fails V2 (D-024 addendum 18)
- **Question:** is 581's `anti` class robust to the GLAFIC model's own statistical error? Addendum 13 said GLAFIC
  had no realisations; the RELICS listing shows 99 (`glafic/v3/range/`, 0.4″ px). Plan frozen and committed first
  (`results/arcs/anti-shear-error-581-glafic/PLAN.md`); unit, resolution and centring gates tested offline.
- **Result** (`RESULT.md`, `summary.json`): V2 fails (the best fit resampled to 0.4″ moves 581 by 16.29°; the other
  11 rows move ≤ 0.01°), so the label is `undetermined`, although 581 is `anti` in 99 / 99 realisations. The κ, V1 and V3 gates pass.
  Post hoc (`posthoc_kappa.json`): GLAFIC has a galaxy-scale κ peak (5.24) 0.2″ from 581; Lenstool has none. No candidate.
- **Failed approach:** coarse (0.4″) realisation maps cannot test a row that sits on a modelled galaxy-scale halo.
- **Services:** archive.stsci.edu needs the proxy + certifi bundle (docs/operations.md §3); CDS still times out / resets (22:08Z); #751 waits.
- **Handoff:** 581 next needs a public GLAFIC member list, new spectroscopy or an independent model; 2157 needs
  deeper spectroscopy or a JWST grism.

## 2026-11-08: `arcs` MACS0308 2157 MUSE second plan: gate M2 passed; 2157 `undetermined` (D-024 addendum 17)
- **Question:** with recentred apertures, STAT-aware noise and a frozen peak-contrast gate, does the public MUSE cube
  give 2157 a redshift, and how bright an [O II] line would it show? Plan first (`results/arcs/muse-2157-v2/PLAN.md`,
  amendment 1 before any data read); functions unit-tested before the run; DATA + STAT streamed once, nothing stored.
- **Result** (`RESULT.md`, `summary.json`): gate M2 passes (control z 0.3568, contrast 1.875). 2157 contrast 1.041 →
  `undetermined`. [O II] injection: 82.5 % detected at 1.6 × 10⁻¹⁷ erg s⁻¹ cm⁻² (aperture), F90 not reached in the
  grid. Membership stays undecided; no flag, no candidate.
- **Failed approach:** z identification of a lone injected line by the multi-line scan (z-degenerate, ≤ 5 %).
  **Services:** dataportal.eso.org streamed DATA + STAT; CDS still resets / 503 and www.fe.infn.it resets (21:08Z); #751 waits.
- **Handoff:** the MUSE route for 2157 is closed at this depth; next on this line needs deeper spectroscopy or a JWST
  grism. 581 needs new spectroscopy or another independent model.

## 2026-11-08: `arcs` MACS0308 2157 MUSE redshift attempt: gate M failed as frozen; no redshift (D-024 addendum 16)
- **Question:** does the public MUSE cube (#796) give 2157 a redshift (member at 0.356 or background)? Plan first
  (`results/arcs/muse-2157/PLAN.md`, amended before any data read); `scripts/arcs_muse_2157.py` unit-tested before
  the run; the 1.55 GB DATA extension streamed once (ESO portal ignores HTTP Range), boxes kept in memory, nothing stored.
- **Result** (`RESULT.md`, `summary.json`): gate M fails (control central galaxy: z scan 0.3568 but 0 features at
  |S/N| ≥ 5; aperture at the WISE position about 1″ off the galaxy peak, by eye). 2157: `undetermined` (z_best 0.4174,
  0 features; continuum S/N 2.0 per pixel). Post hoc peak contrast: control 1.79, target 1.07 (`posthoc.json`).
  Membership stays undecided. No flag, no candidate.
- **Failed approach:** a per-line S/N 5 cut with a WISE-position aperture as the validation for absorption redshifts.
  **Services:** dataportal.eso.org streams at ~15 MB/s (not stored) but answers Range with 416.
- **Handoff:** next on this line (new plan): recentre apertures on the white-light peak, use the STAT extension,
  gate on scan peak contrast with a frozen threshold, and inject [O II] at 2157 for a line-flux limit.

## 2026-11-08: `arcs` public spectral coverage of the open anti rows: MACS0308 2157 has a public MUSE cube; RXC J0600 581 none (D-024 addendum 15)
- **Question:** can membership of the two `robust` anti rows (581, 2157) be decided from a public spectrum outside NED /
  DJA? Plan first (`results/arcs/spec-coverage/PLAN.md`); footprint, grouping, class and gate functions unit-tested
  before the run; metadata only (ESO ObsCore TAP, MAST CAOM).
- **Result** (`RESULT.md`, `summary.json`): gate Q passes (Abell 2744 MUSE 13, NIRISS WFSS 10; empty sky none). 2157
  `spectrum_available` (MUSE `ADP.2020-01-04T23:56:39.902`, 0104.A-0801(A), 2629 s, 475–935 nm); 581 `none` (ALMA
  cubes only). No flag, no candidate.
- **Failed approach:** none. **Services:** archive.eso.org TAP and mast.stsci.edu work; CDS and www.fe.infn.it still
  reset (19:08Z); #751 waits.
- **Handoff:** next on this line: extract the 2157 MUSE spectrum (stream, aperture only) and measure z.

## 2026-11-08: `forced_check` radii scaled to the image-plane rms: not adopted, rms outlier-driven (D-034 addendum 2026-11-08)
- **Question:** is an image-plane rms above 1″ a broad model scatter (then scale the 1.5″ match / 1″ search radii by
  it) or set by one image? Plan first (`results/lens_consistency/rms_radii/PLAN.md`); functions unit-tested before
  the run; offline census of the 55 stored `validate` image-plane tables (`scripts/rms_radii_census.py`).
- **Result** (`RESULT.md`, `summary.json`): 30 tables rms ≤ 1″, 10 scalable (1–2″), 15 gate-K failures; 6 / 10
  scalable tables drop to ≤ 1″ without their largest offset → frozen "outlier-driven": radii not scaled. Post hoc
  (`posthoc.json`): 12 / 25 rms > 1″ tables have a robust scale ≤ 1″. Tables, not fields, are counted. No flag, no candidate.
- **Failed approach:** rms scaling as the radius scale (this census). **Services:** none used (offline).
- **Handoff:** the `forced_check` radius item is closed unless a robust scale gets its own frozen gate. Supporting 1
  next: retry www.fe.infn.it to re-run Bergamini `validate`; #751 still waits on CDS.

## 2026-11-08: D-037 `d037_label` diagnostic column in `images --forced-image` (D-037 addendum c)
- **Question:** can the repeated-pair rule (gated on two fields, D-037 addenda) be reported by `images` itself, so
  later forced runs carry the label instead of a separate gate script? `--shared-imageplane` takes `validate`'s
  imageplane; `d037_columns` unit-tested before the run.
- **Result** (`results/lens_consistency/d037_label/RESULT.md`, `summary.json`): on the stored MACS1149 CATS forced
  table the column reproduces all three gate-R readings (2, 16 → `model_topology`; 1192 → none); no other flag row.
  `forced_class` unchanged (diagnostic only). No flag, no candidate.
- **Failed approach:** none. **Services:** archive.stsci.edu needs the proxy CA + certifi bundle in `SSL_CERT_FILE`
  (the proxy CA alone fails verification); CDS (cdsxmatch) still resets, www.fe.infn.it 503 (17:10Z); #751 waits.
- **Handoff:** the D-037 line is closed for now. μ rule stays in the gate scripts (needs a second model). Next on
  Supporting 1: radii scaled to the rms (open), or retry fe.infn.it to re-run Bergamini `validate`.

## 2026-11-08: D-037 rule functions on a second field: route fails as frozen (id alias); post hoc gate A passes 6 / 6 on Abell 2744 (D-037 addendum b)
- **Question:** do `repeated_pair_topology` / `mu_model_dependent` reproduce hand readings off their defining field
  (TASKS Supporting 1, `forced_check`)? Plan first (`results/lens_consistency/d037_rules_a2744/PLAN.md`); offline on
  the stored 2026-10-14 Abell 2744 D-041 run (Bergamini+23 and UNCOVER v2.0 forced rows), catalogued positions from
  Bergamini+23 Table 2 on the CfA VizieR mirror.
- **Result** (`RESULT.md`, `summary.json`, `summary_post_hoc.json`): frozen route check fails (Table 2 names 46.1a–c
  `JD1A`–`C`). Post hoc alias from the stored separations: gate A 6 / 6 (UNCOVER 3.1, 34.1 → `model_topology`;
  Bergamini 700.1 ×2, 18.1, 22.1 → none); unread UNCOVER C200.3 → `model_topology`. μ rule: no positive case here.
  No flag, no candidate.
- **Failed approach:** re-running Bergamini `validate`: www.fe.infn.it resets every connection (16:12Z), so its
  `shared_match` is the recorded list. **Services:** vizier.cfa.harvard.edu works; vizier.cds.unistra.fr still resets.
- **Handoff:** next on this item: a `d037_label` diagnostic column in `images --forced-image`; radii scaled to the rms
  stays open; retry fe.infn.it to re-run Bergamini `validate`.

## 2026-11-08: D-037 repeated-pair and model-dependent-μ rules as functions: gate R passes on MACS1149 (defining field; D-037 addendum)
- **Question:** do D-037's repeated-pair and model-dependent-μ rules, written as functions, reproduce its hand labels
  (TASKS Supporting 1, `forced_check` item)? Plan first (`results/lens_consistency/d037_rules/PLAN.md`);
  `lens_consistency.repeated_pair_topology` / `mu_model_dependent` unit-tested before the run;
  `scripts/d037_rules_gate.py` on the stored CATS forced table, a re-run `validate` and the stored Sharon μ.
- **Result** (`RESULT.md`, `summary.json`): route reproduces rms 0.6731″ / 145 images and the six recorded shared
  pairs; 16 `absent` and 2 `confused` → `model_topology`, 1192 `confused` → `mu_model_dependent` (ratio 2.07, narrow);
  no rule-only rows → gate R passes. Defining field only: not adopted as a class until a second-field gate. No flag,
  no candidate.
- **Deviations (post hoc, outcome unchanged):** a radec-rounding key mismatch in the first gate run left 16's Sharon μ
  empty (now a 0.05″ match); after review the pair rule needs ≥ 2 shared images within 8″ (not every one) and the μ
  rule applies the 3.0″ second-model radius explicitly. **Failed approach:** none. **Services:** archive.stsci.edu with the proxy + certifi bundle;
  CDS still resets (15:09Z); #751 waits.
- **Handoff:** next on this item: gate both functions on a second field with hand-read topology / μ flags (MACS0416
  or Abell 2744 forced rows), then a `d037_label` column in `images --forced-image`; radii scaled to the rms stays open.

## 2026-11-08: D-042 second copy rule as a function: gate U fails as frozen on MACS0416; system 122's copy reading not reproduced (D-042 addendum)
- **Question:** does D-042's one-to-one, same-parity copy rule (6.5 × rms) reproduce its own hand reading? Plan first
  (`results/lens_consistency/copy_rule_unique/PLAN.md`); `lens_consistency.model_copies_unique` unit-tested before the
  run; `scripts/copy_rule_unique_gate.py` on a re-run of MACS0416 `images` (F277W by S3 byte range).
- **Result** (`RESULT.md`, `summary.json`): route reproduces the recorded counts (143 predicted; recovered 3,
  confused 13, absent 2); 1 and 15 labelled, 45 not (opposite parity); 122 ×2 not labelled → gate U fails, rule not
  adopted. Post hoc: the 122 rows are 6.44–7.00″ from 122.2 / 122.3 (`post_hoc_122.json`), so the field note's copy
  reading for 122 is not reproduced; still `confused`, no flag, no candidate.
- **Failed approach:** both copy rules (D-041, D-042) fail as frozen functions on their own defining fields.
  **Services:** MAST S3 byte ranges with the proxy + certifi bundle; CDS still resets (14:07Z); #751 waits.
- **Handoff:** copy-rule route closed; next on the forced-check item: radii scaled to the rms in `forced_check`, or the
  D-037 rules as code.

## 2026-11-08: D-041 model-copy rule as a function: gate G fails as frozen on MACS0717; not adopted as a class (D-041 addendum)
- **Question:** can the D-041 copy rule (TASKS Supporting 1, `forced_check` item) label `absent` / `confused` rows
  automatically? Plan first (`results/lens_consistency/model_copy_rule/PLAN.md`); `lens_consistency.model_copies`
  unit-tested before the run; `scripts/model_copy_gate.py` on the stored MACS0717 table.
- **Result** (`RESULT.md`, `summary.json`): rms 3.2117″ reproduced by `validate`; 33 / 44 rows flagged (the docs'
  first-pass count); `confused` 28 / 28 per system; `absent` 5 vs 3, rule-only the system-7 pair → gate G fails,
  rule kept as a diagnostic only. Post hoc: the hand verdict for that pair is also model position error (filed
  under μ-untestable); both rows map to 7.2 (no one-to-one assignment). No flag, no candidate.
- **Failed approach:** the positional rule alone does not reproduce the hand bookkeeping. **Services:**
  archive.stsci.edu with the proxy + certifi bundle; CDS still resets (13:08Z); #751 waits.
- **Handoff:** next on this item: a frozen one-to-one amendment gated on a second field, or radii scaled to the rms
  (open half of the item).

## 2026-11-08: `arcs` MACS0308 2157 under the Zitrin realisations: frozen `model error does not remove the tested rows` (D-024 addendum 14)
- **Question:** does the Zitrin LTM-Gauss model's own statistical error (100 RELICS `range/` realisations, 36 MB
  pixel-unit maps) move 2157 out of `anti`? Plan first (`results/arcs/anti-shear-error-2157/PLAN.md`);
  `scripts/arcs_shear_error_2157.py` reads one byte-range row strip per map; strip reader tested offline before the run.
- **Result** (`RESULT.md`, `summary.json`; contact sheet `../anti-bands/anti_bands.png` looked at): route gates pass
  (pixel × 0.06″ = arcsec maps to 7.6 × 10⁻⁶″; the stored Zitrin run's 18 classes reproduced, Δoffset 0.0°); κ gates
  pass; control median 1.0; 2157 `anti` in 100 / 100 (offset_min 78.9–79.2° at 16–84 %) → `robust`. The realisations
  barely move the prediction, so this is one model's statistical error only. Open set: 581, 2157. No candidate.
- **Failed approach:** none. **Services:** archive.stsci.edu byte ranges with the proxy + certifi bundle (~14 MB/s, not stored,
  per connection); #751 waits.
- **Handoff:** the `arcs` model-error route is exhausted for published RELICS models; next on this line only a
  public spectrum (membership of 581 / 2157) or a new independent model.

## 2026-11-08: `arcs` single-component anti rows, model shear error: frozen `model error explains WHL0137 2194` (D-024 addendum 13)
- **Question:** do the models' own statistical error (RELICS `range/` realisations) or further independent models
  move the open anti rows out of `anti`? Plan first (`results/arcs/anti-shear-error/PLAN.md`);
  `scripts/arcs_shear_error.py`, rule functions unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`; contact sheet `../anti-bands/anti_bands.png` looked at): WHL0137 2194 is
  `mixed` under RELICS Zitrin LTM-Gauss (offset 48.3°) and WSLAP (53.5°), both gates passed → `model_sensitive`, it
  leaves the open set. RXC J0600 581 stays `anti` in 100 / 100 Lenstool realisations (offset ≥ 74.6° at 16 %; control
  median 0.727) → `robust`. MACS0308 2157 untested (36 MB realisation maps). No candidate.
- **Failed approach:** none. **Services:** archive.stsci.edu with the proxy + certifi bundle worked; CDS still
  resets (11:08Z); #751 waits.
- **Handoff:** next on this line: MACS0308 2157 under the Zitrin `range/` maps by byte-range reads; membership of
  581 / 2157 only with a spectrum.

## 2026-11-08: `arcs` anti null with an empirical CEERS shape prior: frozen `excess persists` (D-024 addendum 12)
- **Question:** is the pooled anti excess a too-thin Gaussian shape-noise tail (σ_ε 0.26)? Plan first
  (`results/arcs/shape-prior/PLAN.md`); `scripts/arcs_shape_prior.py`, rule functions unit-tested before the run (a
  Gaussian-drawn prior reproduces `anti_probability`).
- **Result** (`RESULT.md`, `summary.json`; `prior.png` looked at): CEERS F200W prior (1108 sources, rms 0.233) has a
  thinner tail than the Gaussian (e ≥ 0.5: 0.371 vs 0.436); gate passes (weak B 9 vs 7.42, P 0.654); pooled B 6 vs
  1.392, P 0.0031 → `excess persists under the empirical prior`. Post hoc, ≥ 6 px prior: 6 vs 2.352, P 0.033. Shape
  noise only; addendum 9's clump-aware expectation still explains the pooled count. No candidate.
- **Failed approach:** none. **Services:** MAST S3 worked; CDS still 503 (10:08Z); #751 waits.
- **Handoff:** next on this line: the deciding models' local shear error at the 3 single-component rows; membership
  only with a spectrum.

## 2026-11-08: `arcs` pooled anti rows, second-band shapes: frozen `blend veto passed; the rows stay open` (D-024 addendum 11)
- **Question:** are the axes of the 3 single-component anti rows (WHL0137 2194, RXC J0600 581, MACS0308 2157) set by a
  colour blend or colour-dependent structure? Plan first (`results/arcs/anti-bands/PLAN.md`);
  `scripts/arcs_anti_bands.py` reuses `arcs_bands.py` matching unchanged; rule functions unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`; contact sheet `anti_bands.png` looked at): both band gates pass (F150W
  control 29 / 30 stay aligned, LW 28 / 28); all 3 rows keep their F200W axis within 4.4° in F150W and F444W / F410M
  and stay `anti` → 3 `same_axis`. Each is a single object in all bands (581 a near edge-on disc). Not a lensing
  test; no candidate.
- **Failed approach:** none. **Services:** S3 catalogues and cutouts worked; RELICS model files needed the certifi +
  proxy CA bundle; CDS still resets / 503 (09:08Z); #751 waits.
- **Handoff:** next on this line: the deciding models' local shear error at the 3 rows and whether intrinsic shape
  noise at e 0.531–0.795 explains an anti axis at g_min 0.24–0.64; membership only with a spectrum.

## 2026-11-08: `arcs` pooled anti rows, photo-z contamination: frozen `mixed / undetermined` (D-024 addendum 10)
- **Question:** are the 3 single-component anti rows left open by addendum 9 (WHL0137 2194, RXC J0600 581, MACS0308
  2157) members or foreground galaxies counted as background? Plan first (`results/arcs/photoz-contam/PLAN.md`);
  `scripts/arcs_photoz_contam.py`, rule functions unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`; contact sheet looked at): all 3 `undetermined`. No NED or DJA v4.6
  spec-z. The HST F606W − F814W red sequence fails its validation gate in all three clusters (false-member rate
  0.461–0.839); the RELICS BPZ second photo-z of 581 (0.537, 0.457–0.665) and of 2194 (unconstrained, odds 0.165)
  reaches the member cut. No candidate.
- **Failed approach:** F606W − F814W red sequence as a membership veto at z_cl 0.36–0.57 (do not reuse).
- **Services:** archive.stsci.edu needs the proxy + certifi bundle (as before); NED TAP and DJA S3 worked; CDS still
  unreachable (08:10Z); #751 waits.
- **Handoff:** next on this line: second-band (F150W / F444W) shapes of the 3 rows and the deciding models' local
  shear error; membership only with a spectrum.

## 2026-11-08: `arcs` pooled anti rows, clump-pair census: frozen `explained`; 3 single-component rows stay open (D-024 addendum 9)
- **Question:** is the pooled anti excess (variant B, 6 vs 2.27) a clump-pair effect, as in MACS1423? Plan first
  (`results/arcs/pooled-census/PLAN.md`); `scripts/arcs_pooled_census.py` reuses #273's census code unchanged; rule
  functions unit-tested before the run; 104 rows of 5 fields as 8″ F200W S3 cutouts (not stored).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): 73 / 104 rows pass the gate, f̂ 0.26; clump-aware
  expectation 5.538, P(≥ 6) 0.484 → frozen `anti excess explained by clump orientation (exploratory)`. Post hoc
  (`posthoc.json`): only 1 / 6 anti rows is a gate-passed two-knot; the 3 single-component anti rows (WHL0137 2194,
  RXC J0600 581, MACS0308 2157) give, post hoc, 3 vs 0.631 within their class (P 0.024). No candidate.
- **Failed approach:** none. **Services:** MAST S3 worked; CDS still times out (07:08Z); #751 waits.
- **Handoff:** next on this line: photo-z contamination of 581 and 2157 (mag 21.2 / 20.6, low background z_phot 0.70 / 0.76)
  and 2194 (DJA / spec-z, second band).

## 2026-11-08: `arcs` pooled anti rows under second published models: `mixed`, 4 / 6 persist (D-024 addendum 8)
- **Question:** is the pooled anti excess (`results/arcs/pooled-tally/`, variant B 6 vs 2.27) a deciding-model
  shear-direction error? Plan first (`results/arcs/anti-model-swap/PLAN.md`); `scripts/arcs_model_swap.py`, rule
  functions unit-tested before the run; stored tables only.
- **Result** (`RESULT.md`, `summary.json`): control 66 / 76 aligned rows stay aligned (0.868); 4 / 6 anti rows stay
  anti → frozen `mixed`. WHL0137 2194, RXC J0600 581, MACS0308 2157 and MACS0417 4071 persist; MACS0417 1993
  (g_min 3.69) and 2341 do not. Secondary: second runs swapped in, variant B 13 vs 2.63 (P 4.1 × 10⁻⁶). Model choice
  does not explain the excess (with S1063's 4 / 4 in three HFF models). No candidate.
- **Failed approach:** none. **Services:** LAM atlas API path refused by this session's tool policy (bot-check
  cookie; not retried); CDS still resets the connection (06:08Z); #751 waits.
- **Handoff:** next on this line: a blend / clump-pair check of the 10 pooled anti rows (MACS1423 census method),
  then photo-z contamination; MACS1423 has no second model.

## 2026-11-08: Two-epoch NIRCam inventory refresh on 34 cluster fields: no new public epoch (D-027 addendum 2026-11-08)
- **Question:** any NIRCam epoch added or released since the 2026-10-26 / 10-27 inventories? Rule: yes → grid plan
  on the best pair; no → wait for the first `upcoming` release.
- **Result** (`results/transients/epoch_inventory_refresh/RESULT.md`, frozen rules re-run unchanged): 0 / 34 fields
  changed → no new two-epoch input. Next public epochs: Abell 370 9371 o001 2026-12-29, 7345 o101–o104 to
  2027-01-28 (MJD 61433.2), MACS J0138 8799 o003 2027-01-07.
- **Failed approach / services:** `mastresolver.stsci.edu` fails TLS from cloud sessions; the inventory scripts fall
  back to `Mast.Name.Lookup` on `mast.stsci.edu` (4 ext centres move 8.6–28.4″, epoch sets identical). CDS still
  unreachable (05:08Z, connection reset); #751 waits.
- **Handoff:** re-run both inventories (`scripts/epoch_inventory_diff.py` against this snapshot) after 2026-12-29;
  meanwhile TASKS Next M2 / Later items.

## 2026-11-08: Abell 2744 700.1 vs public NIRSpec MSA coverage: `no new input` (D-036 addendum 2026-11-08)
- **Question:** 700.1 (UNCOVER 78) was parked until "spectra of both arc ends"; NIRSpec MSA programme 8204 in
  Abell 2744 became public on 2026-11-05. Does any public spectrum now measure the a or b end?
- **Plan first** (`results/lens_consistency/a2744_s700_nirspec/PLAN.md`); `scripts/a2744_s700_nirspec.py` (MAST
  footprints on the 8 knots, DJA v4.6 streamed and deleted); `decide` unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`): gate K passes; no DJA row within 0.5″ of a or b; the system 78 z_spec rests
  on UNCOVER 60018 at the c knots (78.13 / 78.23), so the a/b z is assigned. Footprints: 2561 and unexecuted 6793 /
  9645 → `no new input`. Post hoc (`side_checks.json`): 8204 misses 700.1; no DJA table newer than v4.6 by name; El
  Gordo has no NIRSpec in MAST, so the MACS1149 16.2 and El Gordo third-image rechecks stay unmet.
- **Failed approach:** CAOM `s_ra` / `s_dec` of MSA rows are pointing centres, not sources; use `s_region` and
  source tables.
- **Services:** MAST and DJA S3 worked; CDS still unreachable (04:08Z, connection reset); #751 waits.
- **Handoff:** recheck 700.1 when 6793 / 9645 is released; TASKS Next M2 / Later items otherwise.

## 2026-11-08: SN Athena: no reappearance in HST 18470 visit 5 (2026-10-28); both predictions open (D-034 addendum 2026-11-08c)
- **Question:** the open MACS0417 h002 = SN Athena item (#323): has the next image appeared in the first unchecked
  public HST 18470 visit? Discovery team: mid-Aug 2026 to early Mar 2027; our RELICS glafic: 2027-09-14 to 2027-11-22.
- **Plan first** (`results/transients/athena_hst18470_v5/PLAN.md`); `scripts/athena_hst18470.py` generalises #323's
  forced photometry; `decide` unit-tested before the run; visits 1–4 reproduce #323.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): visit 5 vs visit 1 Δ +0.77 σ_d at Athena-2 and
  +0.38 σ_d at the glafic 7.6″ image, no point source → `not seen`. No lens-model residual.
- **Failed approach:** none. **Services:** MAST worked; CDS still unreachable (03:10Z, connection reset); #751 waits.
- **Handoff:** re-run at each new public HST 18470 visit and the JWST 12781 epochs (2027-01/02); TASKS Next M2 /
  Later items.

## 2026-11-08: RXC J0018 SN Helios image order in the pre-JWST RELICS Lenstool map: `agrees` (D-034 addendum 2026-11-08b)
- **New input:** SN Helios (arXiv:2609.30440v2, lensed SN II at z 3.34, one image); JWST-era models (not public) put
  the next image 2.32–6.0 yr later. Found while checking the Atalanta citation of #237 (valid: the paper lists it).
- **Plan first** (`results/lens_consistency/rxc0018_helios/PLAN.md`); `scripts/rxc0018_helios.py` reuses the
  Fermat-potential functions of `smacs_at2024jfz.py`; `decide` unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): 5 images; no image within 1 yr before Helios;
  first later image +6.753 yr, 2.384″ from the published next-image centre → `agrees`. Post hoc: past image 29.61 yr
  ago, 4.238″ from the published LENSTOOL past image; amplitude sensitivity: `differs` at 0.85, single image at 0.70
  (map amplitude untested, D-034 addenda bi–bk).
- **Failed approach:** none.
- **Services:** CDS still unreachable (02:10Z, no connection); #751 still waits. MAST HLSP and arXiv worked.
- **Handoff:** next: TASKS Next M2 / Later items; #751 when CDS is reachable; the other VENUS SNe (Athena, DD 12781)
  when a position and public model exist.

## 2026-11-08: SMACS `f356w_1243` two-epoch F444W check: constant flux, no motion detected (TASKS Next M2, D-017 addendum 4)
- **Question:** the record's open question, whether a second NIRCam epoch tests the transient hypothesis for this red
  point-like z_phot ≈ 5.7 source. VENUS 6882 o057 covers it in F444W only; 12774 does not.
- **Plan first** (`results/smacs_jwst3/epochs_1243/PLAN.md`; two nearest-row magnitudes seen in the coverage check,
  disclosed); `scripts/smacs_epochs_1243.py` reuses `compare_epochs` and the peer selection; `decide` unit-tested.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): Δm −0.0329 vs σ_peer 0.0187 (15 peers) →
  `constant` (fade bound 0.056 mag); residual 14.13 mas ≤ peer p95 20.40 → `no motion detected` (≤ 5.10 mas/yr).
  A 2022 transient and a fast brown dwarf are disfavoured; verdict unchanged. Post hoc: centred on the peer median
  |Δm| is 0.0365, still `constant` but by < 0.001 mag (marginal).
- **Code:** the peer null moved into `epoch_compare.py` (`peer_null`, third use, D-017 addendum 3);
  `compare_epochs` also returns `reference_dmag_median`.
- **Failed approach:** none.
- **Services:** CDS still unreachable (01:08Z, connection reset); #751 still waits. S3 worked.
- **Handoff:** next: TASKS Next M2 / Later items; #751 when CDS is reachable.

## 2026-11-08: MACS J0308 SN Ares image order in the pre-JWST RELICS maps: both `agrees` (D-034 addendum 2026-11-08)
- **New input:** SN Ares (arXiv:2610.33161v1, lensed SN IIb, z 1.276); three JWST-era models (not public) say it
  arrives first, the others after 72–79.1 yr. Found by an arXiv search this run; Zenodo had no new cluster lens-model
  record since 2026-10-24.
- **Plan first** (`results/lens_consistency/macs0308_ares/PLAN.md`); `scripts/macs0308_ares.py` reuses the
  Fermat-potential functions of `smacs_at2024jfz.py`; `decide` unit-tested before the run.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): GLAFIC v2 and Zitrin LTM-Gauss v1 both give 3
  images with Ares first; later arrivals 57.21 / 65.0 and 76.92 / 85.44 yr; path checks ≤ 3.51e-05. No earlier image,
  so no archival-epoch prediction. Post hoc: the later images lie 0.326–5.023″ from programme 9478's planned targets;
  the central one is demagnified (μ 0.359 / 0.395) against the paper's ~1.5× (core-profile dependent).
- **Failed approach:** none. The top-k reuse of classify's SIMBAD/Gaia matches (TASKS Later) was checked first and
  dropped: every config uses classify 0.5″ vs crossmatch 1.0″, so subset reuse would never apply (not stored).
- **Services:** CDS still unreachable (00:08Z, connection reset); #751 still waits. MAST HLSP, arXiv, Zenodo worked.
- **Handoff:** next: TASKS Next M2 / Later items; a JWST-era MACS0308 model when public; #751 when CDS is reachable.

## 2026-11-07: SMACS 2736 NIRISS / MIRI coverage of the open records; Noirot+2023 redshift types (TASKS Later)
- `scripts/smacs_niriss_miri_coverage.py` (reuses `grism_4043_coverage` geometry; matching unit-tested); result
  `results/smacs_niriss_miri_coverage/RESULT.md`.
- **Result:** 5 / 11 records inside the 2736 NIRISS footprints, 4 also MIRI; `384` and `1816` outside all, so no
  second 2022 instrument can test the 2736 position of `384` (stays "needs spectroscopy"). `1096` and `2925`
  match Noirot+2023 at ≤ 0.29″ with Q_FLAG 2 (single feature): their NED redshifts are single-line grism values
  (answers the `2925` open question; verdicts unchanged).
- **Services:** CDS still unreachable (23:08Z, XMatch 503, connection reset); #751 still waits. MAST, arXiv and
  niriss.github.io worked.
- **Handoff:** next: TASKS Later / Next M2 items; #751 when CDS is reachable.

## 2026-11-07: SMACS `f200w_1096` ICLv2 shear and magnification: orientation consistent, weak shear (TASKS Later M3, D-024 addendum 7)
- **Plan first** (`results/smacs_1096_shear/PLAN.md`); `scripts/smacs_1096_shear.py` reuses `lens_consistency`
  (`load_model`, `load_shapes`, `anti_probability`); `decide` unit-tested.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): at the NED z 1.3618, g 0.132, μ 1.515
  (best model); F200W / F444W major axis 25.39° from the predicted stretch, P 0.4661 under shape noise:
  `consistent`. The record's open question is closed; verdict unchanged. Post hoc: the F150W segment is one
  deblended part of the galaxy (e 0.388), not its overall shape.
- **Deviation:** no posterior (ICLv2 has no pinned `bayes.dat`).
- **Services:** CDS still unreachable (22:08Z, connection reset); #751 still waits. S3 worked.
- **Handoff:** next: TASKS Next M2 / Later items; #751 when CDS is reachable.

## 2026-11-07: M2 image-embedding pilot on SMACS F200W: H-emb not supported; embeddings not adopted (TASKS Next M2, D-010 addendum)
- **Plan first** (`results/m2_embeddings/PLAN.md`, frozen; one pre-run host-rule deviation: too few `is_extended`
  hosts, widened to 20–27 mag before any embedding). `scripts/m2_embeddings.py`; `decide` unit-tested before the run.
- **Test:** 50 noiseless arc injections (f = 0.3, 1.0 of host flux; 3 seeds) into 1000 + 50 F200W cutouts streamed
  from S3; pooled features → PCA 50 → Isolation Forest; recall@50 (random 0.048).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at: arcs visible): mean recall pixel 0.033 / 0.08,
  Zoobot 0.173 / 0.173, DINOv2 0.047 / 0.06. Zoobot beats only at f = 0.3; DINOv2 ties. H-emb not supported.
  Post hoc: scaling injected cutouts by the host's clean range leaves Zoobot at 0.16 / 0.16 (not a rescaling artefact).
- **Failed approach:** DINOv2 in timm defaults to 518 px input; `img_size=224` is required.
- **Services:** CDS still unreachable (21:08Z, no HTTP response); #751 still waits. S3 and the Hugging Face Hub worked.
- **Handoff:** unsupervised global embeddings closed for M2 ranking; a lens finder needs labelled JWST lenses
  (D-010 M3 bullet). Next: TASKS Next M2 / Later items; #751 when CDS is reachable.

## 2026-11-07: SMACS `f200w_384` third epoch (12774): frozen rule undetermined; 2026 position reproduced post hoc (TASKS Next M2, D-017 addendum 3)
- **Plan first** (`results/smacs_jwst3/epoch3_384/PLAN.md`); `scripts/smacs_epoch3_384.py` reuses the image-level
  centroid functions; `decide` unit-tested. New data: program 12774 o002 (SN Atalanta follow-up, 2026-07-06).
- **Validation:** +20 mas injections on 12774 cutouts recovered to ≤ 0.043 mas (n = 10 per band).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): 2736 → 12774 residual 25.87 / 21.17 mas (F150W /
  F444W), 4.3° / 12.5° from the 2736 → 6882 vectors; F444W 0.9 mas below the peer p95 (22.07): undetermined.
  Post hoc: 6882 → 12774 residual 1.69 / 3.48 mas (below the peer median), so the two 2026 programs agree and a
  6882 systematic is disfavoured; motion (≈ 6 mas/yr, star) and a 2736 systematic remain.
- **Services:** CDS still unreachable (20:10Z, connection reset; XMatch 503); #751 still waits. MAST API and S3 worked.
- **Handoff:** astrometric route for `384` closed (no 2736-independent early epoch in MAST); record needs
  spectroscopy. Next: image embeddings (TASKS Next M2); #751 when CDS is reachable.

## 2026-11-07: SMACS `f200w_1816` / `f200w_384` image-level two-epoch centroids: 1816 no motion detected, 384 undetermined (TASKS Next M2, D-017 addendum 2)
- **Plan first** (`results/smacs_jwst3/epochs_1816_384_img/PLAN.md`); `scripts/smacs_epochs_img.py` (`decide`
  unit-tested); S3 byte-range cutouts, 2-D Gaussian centroids, peer frame tie and leave-one-out null.
- **Validation:** synthetic +20 mas shifts recovered to ≤ 0.031 mas (30 peers per band).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): `1816` residual 1.53 / 2.45 mas (F150W /
  F444W), below the peer median in both: no motion detected (peer p95 4.69 / 6.51 mas/yr). `384` 25.03 / 22.61 mas:
  F150W above all 16 peers, F444W below the peer p95 (27.60): undetermined. Post hoc: the two bands point 12.3°
  apart (~6 mas/yr if motion); suggestive, not established.
- **Handoff:** next: a third epoch covering `384` (check later programs' footprints), else close both records
  as "compact, unresolved; needs spectroscopy"; image embeddings (TASKS Next M2).

## 2026-11-07: SMACS `f200w_1816` / `f200w_384` two-epoch check (2736 → VENUS 6882): undetermined (TASKS Next M2, D-017 addendum)
- **Plan first** (`results/smacs_jwst3/epochs_1816_384/PLAN.md`); `scripts/smacs_epochs_1816_384.py` (`decide`
  encodes the frozen rule, unit-tested); CATs and cutouts from S3 (MAST portal API "Request failed").
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): frozen rule `undetermined` for both, since no
  F444W catalog pair exists, yet a compact source is visible at both positions in all four F444W cutouts (post hoc, not
  stored). F150W
  only: residual 6.89 / 20.95 mas (D-017 significance 5.18 / 17.41), Δm +0.015 / +0.092. Post hoc, 8 peers of
  similar magnitude and size (same tie) scatter by a median of 12.97 / 11.41 mas; the targets exceed 2 / 8 and 7 / 8
  of them (not significant with n = 8). The D-017 error model (1.33 / 1.20 mas) is ~10× too small for faint
  compact sources (D-017 addendum).
- **Failed approach:** catalog-only two-epoch vetting for ~26 mag compact sources (no F444W rows; error model not
  calibrated there).
- **Services:** CDS (SIMBAD, XMatch) still unreachable (18:10Z, connection reset); #751 still waits. S3 worked.
- **Handoff:** next: image-level F444W centroids with a peer-calibrated tie (new plan), or retire the two
  records as "compact, unresolved; needs spectroscopy"; image embeddings (TASKS Next M2).

## 2026-11-07: Cutouts: north-up panels and shared brightness scaling (TASKS Next M2, D-005 addendum)
- `viz.north_up` (local sky Jacobian of the cutout WCS; NaN-aware bilinear); `contact_sheet(north_up=,
  scale="panel"|"band"|"all")`, `cutout_png(north_up=)`. Default orientation and scale unchanged; the sheet
  footnote now states the orientation (default PNG text changes).
- **Validated** (`results/viz_north_up/RESULT.md`): synthetic rotations, both parities and a mosaic-offset WCS
  (unit tests); SMACS F200W real cutouts (35.39° WCS rotation): 10 / 11 catalogued pairs matched within 4 px
  (max 3.47 px; post hoc rule), the miss an elongated galaxy; stored-orientation control ≤ 0.199; contact sheets
  looked at.
- **Failed approaches:** nearest neighbour dropped a one-pixel artefact at 210°; `mode="constant"` blanked the
  last row and column of an identity transform; a 0.5 coverage threshold filled isolated NaN pixels.
- **Services:** CDS (SIMBAD, XMatch) still unreachable (17:10Z, connection reset); #751 still waits. S3 worked.
- **Handoff:** next: wire `north_up` / `scale` into pipeline configs (contact-sheet options) or image embeddings
  (TASKS Next M2); `f200w_1816` / `f200w_384` still need a vetting route.

## 2026-11-07: Program 4043 F444W grism: pipeline c1d not adopted; covers no record that needs a spectrum (TASKS Next M2, D-110)
- **Plan first** (`results/grism_4043/PLAN.md`); scripts `grism_4043_coverage.py`, `grism_4043_lines.py` (frozen
  rule, unit-tested before the run but committed with the result), `grism_4043_fluxcheck.py` (post hoc).
- **Result** (`RESULT.md`, `coverage.json`, `lines_2915.json`, `fluxcheck.json`; spectrum plot looked at): only
  `f200w_2915` has a pipeline c1d spectrum; `f200w_2804`, `f200w_1816`, `f200w_384` lie outside the footprint. The
  2915 line test failed its injection gate (0.71 / 0.655 / 0.0 < 0.90), so no verdict; post hoc, c1d levels are a
  median 23–26× the imaging flux. Grism route closed for the open SMACS records (post hoc: rests on coverage and
  the flux check, not on the plan's outcome rule).
- **Failed approach:** a "both dispersions" line rule: Paβ is on both spectra in only 9 / 200 draws (grismc ends
  at 4.7579 µm); the window argmax has no band-edge mask. `/code-review` fixes: NaN injections off the spectrum,
  the zero-amplitude "rate" dropped (not a rate), fluxcheck guard; the rule functions were committed with the result.
- **Services:** CDS (SIMBAD, XMatch) still unreachable (16:08Z); MAST API timed out, MAST TAP and S3 worked; #751 still waits.
- **Handoff:** next: image embeddings (TASKS Next M2) or cutouts north-up; `f200w_1816` / `f200w_384` still need a
  vetting route.

## 2026-11-07: SMACS MIRI colours from DJA fixed apertures: not adopted (TASKS Next M2, D-013 addendum)
- **Plan first** (`results/miri_dja_colours/PLAN.md`, DJA v7.4 0.7″ aperture); runs `20261107T151133Z-675b4a49`
  (`configs/smacs_jwst3_miri_dja.yaml`) vs `20261107T151133Z-0490f84e`; rules V / C / B as tested functions in
  `scripts/miri_dja_colours.py`.
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): V passes (MAD 0.058), C passes (134 / 160), B
  = no bias (F770W−F1000W ρ `aper50` +0.067, `dja07` +0.053, 124 rows); pipeline MIRI colours kept. Top-20 Jaccard
  0.60 vs baseline. Post hoc: F1000W−F1500W ρ −0.335 / −0.367 is not removed by a fixed aperture (cause untested).
- **Services:** CDS (SIMBAD, XMatch) still unreachable (15:12Z, proxy tunnel closed); #751 still waits.
- **Handoff:** next: image embeddings (TASKS Next M2) or the NIRCam F444W grism item; `f200w_1816` / `f200w_384`
  still need a vetting route.

## 2026-11-07: SMACS point-source screen v2 (locus 20–24 mag): not validated (TASKS Next M2, D-022 addendum 7)
- **Plan first** (`results/smacs_jwst3/point_source_v2/PLAN.md`, stating that the window was chosen after v1); run
  `20261107T141219Z-86cb61bb` (ranks reproduce #766); `scripts/smacs_point_source.py --plan v2` (`decide_v2`,
  `held_out_by_group` unit-tested before the run).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): cut 2.7257 px from 101 stars; V1a 0.6909 / 0.9348
  and V1b (spatial halves) 0.9608 / 0.76 fail; V2 0 / 19. The plan's expectation that V1a would pass was wrong (the
  MAD narrowed). Only 5 stars at 24–27 mag, so no size label is possible at the targets' magnitude here.
- **Failed approach:** constant-width `flux_radius` locus on SMACS, closed (post hoc: median 2.649 px at 20–20.7 mag);
  a magnitude-dependent locus or a saturation flag stays open. `/code-review` fixes: a failed gate wins over an
  unsplit one, RA-wrap guard, unlabelled target rows carry `below_cut`.
- **Services:** CDS XMatch still refuses Gaia (14:19Z; host resets at 14:08Z); #751 still waits.
- **Handoff:** next: MIRI fixed-aperture colours (TASKS Next M2), which could also place `f200w_1816` / `f200w_384`.

## 2026-11-07: SMACS point-source screen on DJA `flux_radius`: not validated (TASKS Next M2, D-022 addendum 6)
- **Plan first** (`results/smacs_jwst3/point_source/PLAN.md`); run `20261107T131039Z-cd7a1929` (ranks reproduce #765);
  `scripts/smacs_point_source.py` (rule functions unit-tested before the run).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): locus cut 2.9605 px from 113 Gaia-split stars;
  V1 held-out star recovery 0.7333 / 0.9057 fails (≥ 0.90 both ways); V2 passes (0 / 19 ICLv2 images below the cut).
  No screen; `f200w_1816`, `f200w_384` stay for normal vetting. Post hoc: 9 / 14 locus outliers are brighter than 20 mag.
- **Services:** CDS XMatch still refuses Gaia (13:11Z); the Gaia `field` fallback carried the star split; #751 still waits.
- **Handoff:** next: re-freeze the screen with a 20–24 mag locus window or a saturation flag, or MIRI fixed-aperture colours.

## 2026-11-07: SMACS eazy `z_phot = -1` rows are compact; coverage criterion not met (TASKS Next M2, D-022 addendum 5)
- **Plan first** (`results/smacs_jwst3/zphot_nofit/PLAN.md`); run `20261107T121058Z-86f3f464`;
  `scripts/smacs_zphot_nofit.py` (rule unit-tested before the run).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): 156 no-fit rows, none below the fitted
  `nusefilt` 5th percentile (frozen coverage criterion not met); `flux_radius` median 1.972 px vs fitted 10th percentile 3.105 px, also at fixed
  `ref_mag` (post hoc). Frozen rule: H-star supported. No screen adopted; a validated point-source screen is queued.
- **Services:** CDS (SIMBAD, XMatch) unreachable from the cloud session (12:10Z, proxy tunnel closed); #751 still waits.
- **Handoff:** next: build and validate the SMACS point-source screen (TASKS Next M2), or MIRI fixed-aperture colours.

## 2026-11-07: DJA z_phot as a SMACS ranking stratifier: not adopted (TASKS Next M2, D-022 addendum 4)
- **Plan first** (`results/smacs_jwst3/zphot_stratify/PLAN.md`). Run `20261107T111137Z-3978d5de` of
  `configs/smacs_jwst3_gaia_only.yaml`; `scripts/smacs_zphot_stratify.py` (baseline reproduces all 2938 ranks).
- **Result** (`RESULT.md`, `summary.json`, contact sheet looked at): members 614 / 2938 ranked but 2 / 20 of the top
  20, so H0 (minority-population effect) fails the frozen rule; background-only top 9 holds 7 of the overall top 20.
  ICLv2 images in the background stratum: the plan's raw median-rank trigger is met (2.323 > 2) but equals the
  list-length ratio (2.306); as percentiles 0.4835 vs 0.48, so its consequence is not taken (deviation, in the PR).
- **Post hoc:** eazy `z_phot = -1` rows are 4 / 20 of the top 20 vs 156 / 2938 ranked; 2 are screened spiked stars.
- **Services:** CDS XMatch still refuses Gaia (11:15Z); #751 still waits for CDS.
- **Handoff:** next unblocked: the `z_phot = -1` point-source test (TASKS Next M2), or MIRI fixed-aperture colours.

## 2026-11-07: CEERS t021 with stars split: no verdict changes, background match unchanged (TASKS Then 8, D-022 addendum 3)
- **Plan first** (`results/ceers_star_split/PLAN.md`). Run `20261107T101020Z-c9a64ce3` of `configs/reference_sample.yaml`.
- **Result** (`results/ceers_star_split/RESULT.md`, `summary.json`, plot looked at): 6 catalogued stars (ref_mag ≤ 21.1)
  leave the 3156 ranked CEERS rows; no verdict changes; largest move `ref_log_ci_70_50` ≤ 24 D 0.363 → 0.308; all
  other bins and the SMACS background match move ≤ 0.010. Post hoc: 11 / 49 bright CEERS rows look point-like and blue.
- **Services:** CDS XMatch refuses Gaia/SIMBAD tables and SIMBAD TAP resets (10:18–10:26Z); the Gaia `field` and CfA
  mirror fallbacks carried classification. ESA Gaia TAP up. #751 still waits for CDS.
- **Handoff:** Then 8 done. Next unblocked: Next (M2) MIRI fixed-aperture colours, or DJA photo-z as a stratifier.

## 2026-11-07: SMACS f200w_3670 is a foreground star on lensed image 2.3; no lens anomaly (TASKS Then 4 closed)
- **Plan first** (`results/smacs_jwst3/f200w_3670/PLAN.md`): star (A) vs compact lensed knot (B), rules frozen before viewing.
- **Result** (`RESULT.md`, `summary.json`, `sheet.png`; `scripts/smacs_f3670_sheet.py`): own segment 0.81″ from the 2.3
  arc segment; F090W−F444W −0.95 vs arc 2.3 +2.28 and counter-image 2.1 +2.41 (2.1 / 2.3 agree within 0.13 mag); six-spike
  PSF pattern in F150W / F200W (looked at). Outcome A; the stellar-locus label is right.
- **Services:** CDS SIMBAD TAP / XMatch still reset (09:10Z); #751 still waits.
- **Handoff:** TASKS Then 8 (needs Gaia XMatch) is blocked on CDS; next candidates are Next (M2) MIRI fixed-aperture
  colours or DJA photo-z as a stratifier.

## 2026-11-07: Spike-geometry check for single-band streaks: no rule adopted (TASKS Then 6, D-014 addendum 7)
- **Plan first** (`results/spike_geometry/PLAN.md`, rule A and addendum B frozen before each run; rules as functions with
  unit tests). Runs `20261107T081028Z-c5afef2f` (CEERS) and `-369d1097` (SMACS), jwst 3.0.0 catalogs.
- **Rule A** (radial alignment, ≥ 3 mag brighter neighbour ≤ 10″): misses the positive `f200w_2842` (13.8° > 10°), flags
  at chance (CEERS 31 vs 28 rotated; SMACS 200 vs 93), and flags an arc segment (`f444w_1970`, looked at).
- **Addendum B** (W1 `findsat_mrt` mask reused, F200W streamed): trail arm misses the positive, enrichment 2.5× / 1.1×
  (< 3×); trail + row-segment arm catches it but covers 47 % / 75 % of single-band rows and 24 / 36 matched ICLv2 images.
- **Looked at:** `f200w_2842` lies on a straight line crossing the 16″ cutout (F200W, fainter F356W) that misses the
  4.6″ bright source; the 2026-10-08 "spike from the bright source" reading is replaced (visual).
- **Services:** CDS XMatch still refuses Gaia/SIMBAD tables 08:11Z; #751 still waits.
- **Handoff:** Then 4 (view f200w_3670), Then 8 (control comparability), or Next (M2) items.

## 2026-11-07: MIRI `G_Lens` object is the vetted system-3 image; MIRI flux ratios of ICLv2 images: no anomaly
- **Plan first** (`results/miri_confirm/PLAN_glens.md`, rules frozen before reading fluxes); TASKS Then 5 closed.
- **Result** (`results/miri_confirm/RESULT.md` § MIRI `G_Lens`, `scripts/miri_fluxratio.py`, run
  `20261107T071516Z-7e9ac450`): only top-20 `G_Lens` row is `f770w_118` (already vetted). D-032 rules on MIRI:
  F770W 6 images (systems 1, 4) rms 0.36 mag, no flag; F1000W 8 images (1, 3, 4) flags 4.2/4.3, chromatic
  (isophotal F770W−F1000W −1.14 / −1.91 vs `aper_total` −0.33 / −0.36), so isophote truncation. Cutouts viewed.
- **Services:** CDS SIMBAD TAP / XMatch still reset 07:12Z; #751 still waits.
- **Handoff:** next is Then 4 (view f200w_3670) or Then 6 (spike-geometry check).

## 2026-11-07: segment-overlap MIRI band association: reaches the vetted singles but at 22–40 % chance; line closed
- **Plan first** (`results/miri_confirm/PLAN_segoverlap.md`); TASKS Then 7. D-014 addendum 6.
- **Code:** `scripts/miri_segoverlap.py` → `summary_segoverlap.json` (rule functions unit-tested before the run).
- **Result** (`results/miri_confirm/RESULT.md` § Segment-overlap band association): post hoc validation: all 232 F770W
  pairs within 0.1″ overlap ≥ 0.75. The vetted `_221`, `_239`, `_118`, `_240` merge at every f, but the extra pairs'
  chance fractions are 0.395 / 0.345 / 0.303 / 0.221 at f 0.1–0.75, all above 0.10: no f adopted
  (post hoc corrected counting after review: 0.280–0.174, still none). MIRI association
  stays 0.1″; association line closed with the stated "single band" limitation. Segmentation view of the five
  inspected (scratch, not tracked).
- **Handoff:** TASKS Then 7 is done apart from the limitation; next candidates are Then 4 (view f200w_3670), Then 5
  (vet MIRI `G_Lens`) or Then 6 (spike-geometry check). #751 still waits for CDS XMatch.

## 2026-11-07: size-aware MIRI band association: passes the chance rule at α 0.25 but does not explain the vetted singles
- **Plan first** (`results/miri_confirm/PLAN_sizemerge.md`); TASKS Then 7. D-014 addendum 5.
- **Code:** `catalog.merge_bands(size_factor=α)`, pipeline key `stages.catalog.merge_size_factor` (default off);
  `scripts/miri_sizemerge.py` → `summary_sizemerge.json`.
- **Result** (`results/miri_confirm/RESULT.md` § Size-aware band association): α = 0.25 adopted (31 added pairs,
  chance share 0.040; 0.115 at α = 0.5). Only 1 / 4 vetted singles merge (plan: 3 / 4), so the radius is not the
  explanation. Re-rank (run `20261107T051243Z-b065bb6d` vs `20261107T051306Z-bfc1921b`): gate 168 both, top-20
  Jaccard 0.739, two new F1500W `blue_dropout` rows (split or diffuse segments by eye, unvetted). Contact sheet
  viewed. Not the MIRI default.
- **Failed approach:** a common shift for all non-reference bands left them aligned with each other (93 "chance"
  pairs at 0.1″, not stored); fixed with per-band rotated shifts after that first, invalid run (whose table showed no α passing); the frozen rule was applied to the fixed test (deviation, in RESULT).
- **Services:** CDS XMatch HTTP 503 (not stored) / SIMBAD TAP unreachable again 05:08Z; #751 still waits.
- **Handoff:** next is a segment-overlap MIRI band association (shared footprint pixels across bands; plan first).

## 2026-11-07: vetting of the five new MIRI top-20 singles: all ordinary; "single band" is a merge-radius effect
- **Plan first** (`results/miri_confirm/PLAN_vet.md`); TASKS Then 7. Record:
  `docs/candidates/smacs_miri_f770w_top20_singles.md`, `results/miri_confirm/vet_xband.json`.
- **Re-run** `20261107T042021Z-8f4189cd` reproduces #754's top 20 exactly (first attempt failed on a MAST proxy reset).
- **Result:** `_239` the BCG (NED z 0.391 SLS), `_240` a cluster member (z 0.3915 SLS), `_118` Mahler+2022 image 3.1
  (z 1.99 SLS), `_221` a deblended z 1.1616 galaxy, `_176` a faint z_phot 0.34 galaxy (hypothesis). None unexplained.
  4 / 5 have F1000W/F1500W counterparts at 0.18–0.66″, beyond the 0.1″ merge radius: plan trigger met. Contact
  sheets viewed.
- **Services:** SIMBAD via the CfA TAP mirror, NED and ESA Gaia TAP worked; CDS XMatch and CDS SIMBAD TAP still fail
  (#751 waits).
- **Handoff:** next is a size-aware MIRI band association (plan first), then re-rank (TASKS Then 7).

## 2026-11-07: MIRI deblend-fragment check: frozen mechanism not supported; all five new top-20 singles go to vetting
- **Plan first** (`results/miri_confirm/PLAN_fragments.md`, committed before measuring); TASKS Then 7.
- **Result** (`results/miri_confirm/RESULT.md` § Deblend-fragment check, `summary_fragments.json`,
  `scripts/miri_fragments.py`; MAST L3 F770W cat + segm, CAL_VER 3.0.0): bright-adjacency 14 / 240; overall CI
  difference p 1.1e-5 but too few per flux tertile, so the frozen rule says not supported. Bright-adjacent: 0 / 97
  baseline, 1 / 45 admitted, 1 / 5 new top 20 (`_240`). D-014 addendum 4.
- **Post hoc:** 4 / 5 at the CI_50_30 flat-profile ceiling 2.409; `_221`, `_239` footprints exceed the background
  annulus' inner radius (contamination hypothesis). Contact sheet viewed.
- **Deviation:** baseline = 97 NIRCam-matched gate passers (the all-113 list was not stored).
- **Handoff:** #751 still waits for CDS (connection reset 03:08Z). Next: `/vet-candidate` on the five.

## 2026-11-07: MIRI band-restricted NIRCam confirmation wired into the pipeline; gate 113 → 168
- **Plan first** (`results/miri_confirm/PLAN_rerank.md`); TASKS Then 7.
- **Code:** sample block `position_confirmation` (`photometry.load_detection_positions`,
  `join_position_confirmation`), `quality.assess_sources(confirm_bands=...)`, pipeline stage
  `photometry.join_position_confirmation`; config `configs/smacs_jwst3_miri_confirm.yaml`. D-014 addendum 3.
- **Result** (`results/miri_confirm/RESULT.md` § Re-rank, `summary_rerank.json`, `scripts/miri_rerank_compare.py`;
  runs `20261107T021815Z-a98aae0e` vs `20261107T022631Z-036f249e`): gate 168 (frozen expectation met; the 55
  admitted equal #752's F770W/F1000W matches). Top-20 Jaccard 0.60; all 5 new entries are F770W singles; contact
  sheet viewed: 3 sit on extended light of bright neighbours, 1 elongated faint feature by a compact source, 1
  faint compact source. Below the plan's "more than half" stratum trigger.
- **Failed:** first launch hit a MAST proxy reset on `list_products` (retry worked); CDS SIMBAD TAP and XMatch still
  unreachable (classify fell back), so #751 stays waiting.
- **Handoff:** next is a deblend-fragment check for the high-CI new singles (TASKS Then 7), then `/vet-candidate`.

## 2026-11-07: MIRI per-band confirmation gate: F770W and F1000W pass, F1500W and F1800W are at chance
- **Plan first** (`results/miri_confirm/PLAN_bands.md`): the #752 gate per detection band, n ≥ 15.
- **Result** (`results/miri_confirm/RESULT.md` § Per-band gate, `summary_bands.json`): re-run reproduces #752's
  matched lists exactly. F770W 45 / 66 vs chance 0.046, F1000W 10 / 20 vs 0.020 (adopt); F1500W 3 / 42 vs 0.069,
  F1800W 3 / 35 vs 0.057 (not adopted). D-014 addendum 2. Ranking unchanged.
- **Handoff:** #751 still waits for CDS (connection reset again 01:08Z). Next: position-only DJA join for MIRI plus
  `confirm_bands` in the quality gate, then MIRI re-rank (TASKS Then 7).

## 2026-11-07: SMACS MIRI single-band detections: 61 / 163 have a NIRCam counterpart, F770W real, F1500W/F1800W near chance
- **Plan first** (`results/miri_confirm/PLAN.md`); TASKS "Then" 7, D-014 "Revisit if".
- **Result** (`results/miri_confirm/RESULT.md`, `scripts/miri_confirm.py`): jwst 3.0.0 MIRI run (908 sources, 113
  pass the gate). Of the 163 sources failing only `single_band`, 61 match a DJA v7.4 NIRCam source (S/N ≥ 5,
  0.3″) vs a 0.051 shifted-position chance rate: frozen rule "adopt". By band F770W 45 / 66, F1000W 10 / 20,
  F1500W 3 / 42, F1800W 3 / 35. Positive control: gate-passing sources match 97 / 113. Contact sheet viewed:
  unmatched F770W singles lie on star spikes or halos; unmatched F1800W ones are noise or edge.
- **Deviation:** not wired into the pipeline (about 8 expected chance confirmations, mostly F1500W/F1800W; a band
  restriction is post hoc). Ranking unchanged.
- **Handoff:** #751 (XMatch cause) still waits for a session that reaches CDS (unreachable again 2026-11-07
  00:08Z). Next: frozen band-restricted MIRI confirmation join and MIRI re-rank; CEERS star split re-run (after
  #751); Zoobot/DINOv2 reuse check.

## 2026-11-06: SMACS vs CEERS t021 ranked features differ strongly, carried by z_phot cluster members
- **Plan first** (`results/science_control_features/PLAN.md`, frozen rule as a tested function); TASKS "Then" 8.
- **Result** (`results/science_control_features/RESULT.md`, `scripts/science_control_features.py`, run
  `20261106T220924Z-df2b1117`): colours (max binned KS D 0.31–0.59), size (0.298) and CI / ellipticity "differ
  strongly"; `ref_mag` intermediate (0.118). Post hoc: SMACS members (z_phot 0.25–0.55) carry it (F277W−F356W D
  0.79–0.86); background (z_phot ≥ 0.8) matches CEERS at D ≤ 0.12 in most 24–28 bins. D-022 addendum 2.
- **Deviation / failed:** CEERS `classify_sources` failed (Gaia XMatch `vizier:I/355/gaiadr3` refused; Gaia TAP 503
  and timeouts), so CEERS was ranked unsplit. Taken over from the stale claim of an earlier session on #750.
- **Handoff:** fix the Gaia XMatch table name (handoff item "CDS XMatch table names"); lensing grid line still waits
  on the owner's G1 ruling (D-027). Next unblocked: Zoobot/DINOv2 reuse check; MIRI confirmation (Then 7).

## 2026-11-06: DJA v7.4 colours vs CEERS DR1.0: two LW colours carry a −0.05 to −0.07 mag PSF term
- **Plan first** (`results/ceers_dr1_colours/PLAN.md`); TASKS "Then" 8 / M2 validation target (D-010, D-022).
- **Result** (`results/ceers_dr1_colours/RESULT.md`, `scripts/ceers_dr1_colours.py`): 0.5″ colours on 19k–28k
  matched sources: F115W−F150W +0.018, F150W−F200W −0.006, F277W−F356W −0.003 (pass); F200W−F277W −0.069 and
  F356W−F444W −0.054 (fail the 0.05 mag ASSUMPTION gate). Size-dependent, magnitude-independent, LW bands fainter in
  DJA: the missing PSF homogenisation. Catalogue errors under-state bright-source scatter ×4–5. `dja05` stays for
  ranking (D-022 addendum). Both catalogs (454 MB) streamed to scratch and deleted.
- **Handoff:** lensing grid line still waits on the owner's G1 ruling (D-027), D115b on its reopen. Next unblocked:
  science vs control feature distributions (Then 8, incl. size); Zoobot/DINOv2 reuse check; CDS XMatch table names.

## 2026-11-06: SMACS jwst 3.0.0 star stratum vs NED: 3 / 139 galaxy-like matches, no star rule change
- **Plan first** (`results/smacs_jwst3/star_ned/PLAN.md`), TASKS "Then" item 4 on jwst 3.0.0.
- **Result** (`results/smacs_jwst3/star_ned/RESULT.md`, `scripts/smacs_star_ned.py`): NED galaxy-like match within
  0.5″ for 1 / 36 astrometric stars (f200w_3588: Gaia parallax 15.7 σ, a star; NED "G" is a WISE label) and 2 / 97
  locus stars: f090w_1561 = `[NDA2023] 00713` at 0.03″, NED z 0.3828, compact non-PSF profile (likely cluster
  member mislabelled by the locus, hypothesis); f200w_3670 0.369″ from `[MJR2023] 002.3` (neighbour). Below the
  plan's re-rank threshold; no candidate.
- **Failed / blocked:** ESA Gaia TAP mostly 503 (two runs failed classify; Gaia fetched in a retry loop and read from
  the cache). CDS XMatch answers but rejects `simbad` and `vizier:I/355/gaiadr3` as unknown tables; not investigated.
- **Handoff:** lensing grid line still waits on the owner's G1 ruling (D-027), D115b on its reopen. Next unblocked:
  DJA colours vs CEERS DR1.0; the XMatch table-name rejection; Zoobot/DINOv2 reuse check.

## 2026-11-06: SMACS 0723 Gaia proper-motion check: no star label changes, propagation not built
- **Plan first** (`results/gaia_pm_epoch/PLAN.md`): would J2016 → 2022.43 motion cost D-012 star labels?
- **Result** (`results/gaia_pm_epoch/RESULT.md`, `scripts/gaia_pm_epoch.py`): of 96 Gaia sources with proper
  motions, 1 shifts > 0.3″ (0.350″, PM S/N 480, still a star via astrometry inside the 0.5″ query radius) and
  0 shift > 0.5″. Propagation brings the fast stars from 0.15–0.34″ to 0.009–0.019″; slow stars sit at a
  median 0.028″. TASKS M2 item closed for SMACS; SIMBAD near source 4025 not checked (post hoc caveat).
- **Handoff:** lensing grid line still waits on the owner's G1 ruling (D-027), D115b on its reopen (D-109
  addendum 9). Remaining unblocked M2 items: DJA colours vs CEERS DR1.0, Zoobot/DINOv2 embeddings (reuse check).

## 2026-11-06: SIMBAD via the CfA mirror; SMACS jwst 3.0.0 star rule changes no rank
- **Tool:** `crossmatch` SIMBAD chain `xmatch → tap → mirror` (`simbad.harvard.edu`, same TAP tables; D-006
  addendum). CDS still resets connections from cloud sessions; the mirror matches the CDS fixture recording on all
  three objects. New offline tests (mirror fallback, server routing) and `test_live_simbad_mirror_backend`.
- **Result** (`results/smacs_jwst3/simbad_mirror/RESULT.md`, run `20261106T171253Z-28af4751`): with SIMBAD in
  `classify` and `crossmatch`, star counts and all 2938 galaxy ranks equal #743's; records 2804 6, 829 7, 1032 8,
  438 11, 1243 15, 2915 27. None of the six Gaia-position-only stars has a SIMBAD object within 2″; their Gaia DR3
  DSC star probabilities are ≥ 0.9993 (post hoc). SIMBAD adds no lens type to the top 20. No verdict changes.
- **Handoff:** SMACS jwst 3.0.0 re-run is closed. The lensing grid line still waits on the owner's G1 ruling
  (D-027), D115b on its reopen (D-109 addendum 9). Other cloud CDS uses (VizieR, XMatch) can try
  `vizier.cfa.harvard.edu` (answers, untested in code).

## 2026-11-06: Gaia `field` backend: row cap and one shared TAP runner (#743 follow-ups)
- **Change:** a field cone now runs with MAXREC `FIELD_MAX_ROWS` = 20,000 (ASSUMPTION, ~1 MB); reaching it (or
  OVERFLOW) is refused, so a dense low-latitude field falls back to per-target cones instead of a large download.
  `field` and `tap` share `_run_tap` and one `_adql_cone` builder; per-target queries are unchanged text.
- **Evidence:** offline suite 2400 passed; two new tests (dense-field fallback with a bounded MAXREC; same SELECT and
  CONTAINS form for both backends). Live: `test_live_gaia_field_backend` passed twice (88 s, 25 s; one Gaia 503
  retried); `test_live_fallback_backends` fails only on SIMBAD TAP (CDS unreachable from the cloud session, as in
  the earlier 11-06 runs).
- **Handoff:** SIMBAD star rule and lens flags for SMACS still wait on CDS; lensing grid line on the owner's G1
  ruling (D-027), D115b on its reopen (D-109 addendum 9).

## 2026-11-06: Saved features re-score exactly: `rank.feature_names` follows column order
- **Why:** #743 found that an ECSV round trip sorts `meta["feature_spec"]` keys and `feature_names` followed them,
  so re-scoring a saved `features.ecsv` permuted the isolation-forest and LOF inputs (2822 / 2938 SMACS ranks moved).
- **Change:** names are the spec's columns in table order. `build_features` writes spec keys in column order, so
  in-memory pipeline ranks are unchanged (offline suite: 2394 passed); re-loaded tables now
  score identically (`test_ecsv_round_trip_keeps_scores` fails before the fix, passes after).
- **Handoff:** the SIMBAD star rule and lens flags for SMACS wait on CDS reachability; the lensing grid line on the
  owner's G1 ruling (D-027), D115b on its reopen (D-109 addendum 9).

## 2026-11-06: SMACS jwst 3.0.0 galaxy stratum with Gaia-only star separation: six records stay in the top 31
- **Plan** (`results/smacs_jwst3/PLAN_galaxy_stratum.md`, pushed first): star separation from Gaia only while CDS
  is unreachable, with the missing SIMBAD-galaxy override bounded.
- **Tool:** `crossmatch` gains a Gaia `field` backend (one TAP cone around all targets, local association; refused
  above `FIELD_MAX_RADIUS_DEG` 0.25°, ASSUMPTION), chain `xmatch → field → tap`. On the five fixture targets it
  matches the per-target `tap` backend live and recorded (`tests/data/xmatch_raw_gaia_field.ecsv`). SMACS classification took
  48 s, against > 10 min unfinished for per-target cones earlier today. A fresh `tap` cache entry serves `field`
  and vice versa (`_CACHE_EQUIVALENT`), so cached samples still re-run offline with `field` ahead of `tap`.
- **Result** (`results/smacs_jwst3/galaxy_stratum/RESULT.md`, run `20261106T142054Z-68e24ff4`): galaxy ranks of the
  six records: 2804 6 (6), 1032 8 (8), 438 11 (11), 1243 15 (12), 829 7 (3), 2915 27 (21), with the old ranks in
  brackets. The ±3 hypothesis fails for 829 and 2915, but no record leaves the top 50. A paired re-score returning
  the 6 Gaia-position-only stars moves the records by −1 to +2; four of those stars would rank 9–21 (bound post hoc). No verdict
  changes. Of 15 top-25 entries not among the records (contact sheet seen), f200w_3177 sits in a bright star's
  spike and halo (likely artefact); none is vetted.
- **Failed:** CDS (SIMBAD, XMatch) still drops connections from the cloud session. Re-scoring from saved
  `features.ecsv` first missed 2822 of 2938 pipeline ranks: the ECSV round trip sorts `feature_spec` keys, which
  permutes the isolation-forest and LOF inputs. The script restores column order and now reproduces every rank.
- **Handoff:** SIMBAD-based star rule and lens flags when CDS is reachable (it would settle the four Gaia-position
  stars). The lensing grid line still waits on the owner's G1 ruling (D-027), D115b on its reopen (D-109 addendum 9).

## 2026-11-06: SMACS 0723 on MAST's jwst 3.0.0 catalogs: six of nine candidate records reproduce
- **Why:** TASKS "Next (M2)" re-fetch of program 2736; MAST has served jwst 3.0.0 builds since at least 10-26 (#374),
  while hourly runs since 11-04 only added tally lines. Plan pushed before any fetch (`results/smacs_jwst3/PLAN.md`).
- **Result** (`results/smacs_jwst3/RESULT.md`): 2736 NIRCam rows per band +22–30 %; merged sources 5254 → 6879
  (MIRI 530 → 908), while byte-identical CEERS still merges to 7582. The six records with an astrophysical or open
  verdict (2804, 829, 1032, 1243, 438, 2915) reproduce at ≤ 0.004″ with ranks ±1; the three "catalog effect"
  records drop out (1096, 2559: sharpness NaN by the later D-013 gate; 2925: no counterpart within 0.15″).
- **Failed / blocked:** CDS (SIMBAD TAP, XMatch) reset every connection from the cloud session, so star separation
  (D-012) and spike screening (D-019) did not run; the mixed top 20 is not a candidate list.
- **Handoff:** galaxy-stratum re-run when CDS is reachable; the lensing grid line still waits on the owner's G1 ruling
  (D-027), D115b on its reopen (D-109 addendum 9).

## 2026-11-02: Network tests get a 5-min per-test timeout (#374)
- **Why:** the 2026-11-02 weekly run (41476680422) stalled 22 min on one line of live crossmatch tests, hit the 30-min
  job timeout and ended cancelled with no test summary, so `report-failure` never fired.
- **Change (no guarded file):** `pytest-timeout` joins the `dev` extra; `tests/conftest.py` gives every network test
  a 300 s cap when network tests run (ASSUMPTION; `JWST_ANOMALY_NETWORK_TIMEOUT`, 0 disables). A hung service now
  fails one named test with a traceback, so the job can end as a failure and comment on #374. Complements #676
  (needs-human: 45-min cap, report on cancel, `-rf`).
- **Evidence:** a synthetic hang fails in 2.1 s at a 2 s cap; offline suite 2393 passed; live MAST query/acquire
  tests 3 passed (slowest 36 s).
- **Handoff:** #374 stays open until a weekly or owner-started run is green; the lensing grid line still waits on the
  owner's G1 ruling (D-027), D115b on its reopen (D-109 addendum 9).

## 2026-10-27: Neutrino Frontier benchmark 2: SkyLLH time-integrated fits on all DR2 seasons reproduce Table 8
- **Plan, written before any fit** (first commit of this PR): fit the arXiv:2605.19040 Table 8 sources
  time-integrated with SkyLLH on every DR2 season; agreement |Δn_s| ≤ max(1, 0.05 n_s), |Δγ| ≤ 0.1 (ASSUMPTION).
  The plan named TXS and NGC 1068; after reading Table 8 the other two sources (PKS 1424+240, GB6 J1542+6129) were
  added before any fit, and v2 was run after v1 (both as allowed by the plan).
- **Result** (`results/nf/ti_skyllh_benchmark.json`, D-080 addendum): Dataverse 1.0 IRFs, all four agree (n_s / γ):
  NGC 1068 80.09 / 3.21 vs 80.1 / 3.2; PKS 1424+240 75.62 / 3.59 vs 75.6 / 3.6; TXS 0506+056 8.80 / 1.97 vs 8.8 / 2.0;
  GB6 J1542+6129 49.64 / 3.84 vs 49.6 / 3.8. With the 3.1 IRFs GB6 J1542+6129 misses in γ (48.09 / 3.64); the
  other three agree. Wilks half-χ²₂ p (an approximation; the paper's p come from trials) are in the JSON.
- **Fix:** Dataverse answers 403 to python-requests' default User-Agent (curl works); both benchmark scripts now send
  an explicit User-Agent.
- Disk: 2.61 GB (1.0) and 3.65 GB (3.1) of events, uptime and IRFs streamed (sums of the manifest sizes), md5-checked, sha256-pinned in
  `data/manifests/nf_skyllh_dr2_all.ecsv` and deleted.
- **Handoff:** multi-season SkyLLH time-integrated fits on DR2 are benchmarked; Neutrino Frontier item 2 is done.
  The lensing grid line still waits on the owner's G1 ruling (D-027) and D115b on its reopen (D-109 addendum 9).

## 2026-10-27: Queue blocked on owner calls (no science run this cycle)
- **Handoff:** the two-epoch grid line waits on the owner's G1 ruling (D-027; four consecutive pairs fail G1: #576, #577, #579, #580),
  and D115b waits on a BayeSys / fixed-Lenstool reopen (D-109 addendum 9). The remaining inventory pairs (MACS J0308
  6882 o015 → 9478 o002, Abell 1689 5782 o001 → 6882 o048) are not run before that ruling. #374 waits for the next
  weekly job. Tally line in `docs/state/trial.md`.

## 2026-10-27: MACS J0138 two-epoch grid 2345 o005 → 6549 o003 (52 d, core): outcome U, G1 fails 0.50; SN Encore control not recovered
- **Result** (`results/transients/macs0138_grid/RESULT.md`; plan pushed before any pixel was read): F150W / F444W,
  tool as on main with `--coverage`. G1 fails: −0.75 mag injections recovered 0.50 (< 0.85); G2 passes (1.52 /
  1.31). 7 hits in 4 groups, all read as instrumental: spike residuals of two bright point sources at a 30.1° roll (not stored)
  change (groups 0–2) and a registration dipole on a bright compact knot of the radial arc (group 3).
- **Positive control:** SN Encore (discovered in epoch 1) is not a hit. By eye, its southern MRG-M0138 arc shows a
  registration dipole in e2 − e1 in both bands, and no catalogue position on the arc passes.
- **Post hoc:** recovery 0.831 where expected σ ≥ 5 in both bands (236 / 500); the 5–6σ bin is 0.556. So the
  σ ≥ 5 G1 amendment of #579 would also fail on this pair.
- **Failed approach:** a known lensed SN on a bright arc does not give the catalogue-position grid a positive control.
- **Deviation from the #579 handoff** (next grid only after the owner's G1 ruling): this pair was run because it
  was the only one with a known transient; it adds evidence for that ruling, and it changes no rule.
- **Handoff:** the G1 amendment remains the owner's call (D-027); four consecutive pairs fail G1. #374 waits for the
  next weekly run.

## 2026-10-27: Abell 1689 two-epoch grid 1840 o019 → 5782 o001 (870 d, core): outcome U, G1 fails 0.42; 12 groups instrumental
- **Result** (`results/transients/a1689_grid/RESULT.md`; plan pushed before any pixel was read): F277W / F356W, tool
  as on main with `--coverage`. G1 fails: −0.75 mag injections recovered 0.42 (< 0.85; nominal 0.678); G2 passes
  (1.41 / 1.38). 15 hits in 12 groups, all instrumental: diffraction spikes / wings of bright stars after a 171.6°
  roll change (11; one 3.11″ from the star, just outside the post hoc 3″ cut, read by eye) and the epoch-1 mosaic
  edge (1). No positive control.
- **Post hoc:** recovery follows each injection's expected calibrated σ (noise-free, the tool's error model):
  0.010 / 0.000 / 0.219 / 0.794 / 0.988 below 3σ, 3–4σ, 4–5σ, 5–6σ, 6–8σ; 0.939 over the 214 injections ≥ 5σ in both
  bands. Coverage is not the cause (495 / 500 on ≥ 2 epoch-1 exposures, recovery 0.420).
- **Failed approach:** a GO-vs-GO pair with wide LW bands still fails G1; the gate counts positions where a −0.75 mag
  brightening cannot reach 5σ.
- **Fix:** `m0308_grid_posthoc.n_bits` miscounted a `CON` plane with bit 31 set (int32, negative); it now masks to 32
  bits (test added). The stored #576 / #577 coverage counts are ≤ 4, and a negative plane with few exposures set reads far higher (inferred,
  not re-run), so those results are unaffected. This run's post hoc uses `transient_grid.n_exposures`.
- **Handoff:** a G1 amendment (score injections with expected σ ≥ 5 in every band, or a σ-based floor, #578) is the
  owner's call (D-027); not adopted. Three consecutive pairs (#576, #577, this run) fail G1. #374 waits
  for the next weekly run.

## 2026-10-27: Grid G1 failures on MACS J0308 / J2129: outcome U; ≥ 2-exposure recovery still < 0.85, floor-set injections sit near or below 5σ
- **Tool:** `scripts/transient_grid.py` now writes `injections.ecsv` (one row per injection) and, with `--coverage`,
  per-position `CON` exposure counts and a split of the recovery by the smallest epoch-1 count. Re-running both
  frozen grids reproduces #576 / #577 exactly (0.518, 0.78; same hits).
- **Result** (`results/transients/grid_g1_coverage/RESULT.md`; plan pushed first): frozen outcome U, because the
  single-exposure subsets hold < 100 injections (67, 50). Recovery at −0.75 mag on ≥ 2 epoch-1 exposures is 0.806
  (J2129) and 0.540 (J0308), both < 0.85, so single-exposure strips alone do not account for G1. No rule changes.
- **Post hoc:** the misses concentrate where the floor (10 × median epoch-2 error) set the flux: recovery 0.473 / 0.065
  there against 0.947 / 0.785 for nominal injections on ≥ 2 exposures. At median errors the floor flux reaches
  5.53–5.61σ (J2129, just above the 5σ threshold) and 3.68–3.74σ (J0308) after the noise scale. G1 mixes a −0.75 mag
  brightening with a fixed-flux floor test.
- **Failed approach:** restricting G1 to multi-exposure coverage does not rescue either pair.
- **Handoff:** a G1 amendment (score nominal injections only, or define the floor in calibrated σ) is the owner's call
  (D-027); not adopted. Next grid: Abell 1689 5782 o001 → 6882 o048 with `--coverage` (plan first). #374 waits for
  the next weekly run.

## 2026-10-27: MACS J2129 two-epoch grid 4903 o004 → 6882 o040 (392 d, core): outcome U, G1 fails 0.78; 13 groups star spikes / single exposure
- **Result** (`results/transients/macs2129_grid/RESULT.md`; plan pushed before any pixel was read): F277W / F444W,
  tool unchanged. G1 fails: −0.75 mag injections recovered 0.78 (< 0.85; F277W 0.878, F444W 0.824); G2 passes
  (1.47 / 1.25). 16 hits in 13 groups, all read as instrumental: spikes / wings of two bright stars 2.54–2.84″ away
  (7) and compact epoch-1-only spots on single-exposure epoch-1 coverage in both bands (6). No positive control.
- Post hoc: the #576 fixed-offset star vector rotated to this roll (8.33″, 122.14°) matches no group; 124 / 121 of
  the grid rows with epoch-1 flux lie on single-exposure epoch-1 coverage (`posthoc.json` `grid_e1_n_exp`).
- **Failed approach:** two consecutive VENUS pairs against a shallower GO epoch 1 fail G1 (0.518, 0.78). The tool
  does not store injection positions, so whether single-exposure rows carry the misses is not counted.
- **Handoff:** next is either a tool change (store injection positions in `transient_grid.py`, report G1 by epoch-1
  exposure count; new plan, then re-score MACS J0308 / J2129) or the Abell 1689 core pair 5782 o001 → 6882 o048
  (343 d; plan first). #374 waits for the next weekly run.

## 2026-10-27: MACS J0308 two-epoch grid 5293 o005 → 6882 o015 (200 d, core): outcome U, G1 fails 0.518; SN Ares not a hit
- **Result** (`results/transients/macs0308_grid/RESULT.md`; plan pushed before any pixel was read): F300M / F410M
  (the only shared LW bands), tool unchanged. G1 fails: −0.75 mag injections recovered 0.518 (< 0.85); G2 passes
  (1.57 / 1.50). 27 hit groups, all read as instrumental: star wings (5), single-exposure epoch-1 coverage (19),
  and a fixed-offset star image (3). SN Ares (programme 9478 target list) has no grid row within 0.5″; the nearest
  row is at +3.5σ / +4.4σ, so it is not a hit and the run has no positive control.
- **Post hoc artefact family:** groups 1, 3, 4 are compact epoch-1-only sources at the same sky offset from three
  bright stars (8.32–8.35″, PA 120.0–120.2° at `PA_APER` 75.12°). Groups 1 and 3 are present only in dithers 2–3 of
  the `_cal` exposures in both filters, while steady control rows are seen in every dither; group 4 is on a detector
  in dither 3 only. On another pair, rotate the vector by the `PA_APER` change before using it.
- **Failed approach:** a two-medium-band grid on this pair (both bands must pass) is too insensitive for the frozen G1.
  The G1 failure is not diagnosed.
- **Handoff:** next two-epoch input is MACS J2129 4903 o004 → 6882 o040 (four filters incl. F277W / F444W, 392 d;
  plan first). A MACS J0308 retry would need SW bands (≈ 1.7 GB per mosaic) or a three-band pair with 9478 o002 (F444W
  only shared with VENUS). #374 waits for the next weekly run.

## 2026-10-27: Two-epoch NIRCam inventory on 15 further lensing clusters: 8 public pairs through a core on 4 clusters
- **Result** (`results/transients/epoch_inventory_ext/RESULT.md`; plan and tool committed before the query): 15 / 15
  fields resolved, 29 public epochs, 8 `core` pairs (> 1 arcmin² of both footprints inside a 1′ disc), 2 `overlap`.
  Core pairs: MACS J0308 ×3 (5293 o005 → 6882 o015: full disc in five filters, 200.2 d), Abell 1689 ×3 (5782 o001 →
  6882 o048, 342.9 d), MACS J2129.4-0741 ×1 (4903 o004 → 6882 o040, 392.1 d, four filters), MACS J0138 ×1 (52.0 d).
- Deviation: a separate script (same rules) instead of `--field-set ext` on the first tool. Metadata only; none of the four clusters has a pinned, validated lens model here except via the MACS J0138 SN
  work, so a grid there is a core transient search, not a lens-model test.
- **Failed approach:** none.
- **Handoff:** next two-epoch input (plan first, D-027 grid): MACS J0308 5293 o005 → 6882 o015 or MACS J2129 4903
  o004 → 6882 o040; check MACS J0308 9478 o002 / MACS J0138 6549 for a known transient (positive control) first.
  #374 waits for the next weekly run.

## 2026-10-27: SN Eos leading pair: no public HST / JWST epoch can test the model's two leading images (outcome U)
- **Result** (`results/transients/sneos_lead/RESULT.md`; plan committed before the run): 138 epoch × filter × image
  rows over both leading-image positions, 0 pass frozen rule T (band red of Lyα, 101.1-equivalent date inside the
  window where 101.1 is known bright with a ±20 % Δt allowance, a 101.1 measurement in the same filter).
- The only epochs between CLASH 2012 and HST 2024-03 are ACS FR505N (2019-10-01; blueward of Lyα) and MIRI F2100W
  (2023-09-30; no 101.1 reference). This closes the open "other archival epoch" question of `sneos/RESULT.md`. Not a
  lens-model residual.
- **Deviation:** the first run used the uncommitted tool (lint stopped the commit chain); rules unchanged, re-run
  after the commit, only that run reported.
- **Handoff:** the SN Eos extra-image line is closed for public data; the 101.1 / 101.2 ratio line waits on new
  epochs. #374 waits for the next weekly run. Next new two-epoch input: Abell 370 from 2026-12-29.

## 2026-10-26: MACS J1931 two-epoch grid 6882 o038 → 9493 o001 (37 d, core): outcome N, 12 groups all star spikes / edges; SN Eos declines below 5σ
- **Result** (`results/transients/macs1931_grid_9493/RESULT.md`; plan pushed before any pixel): 20 hits in 12 groups
  among 902 positions; G1 0.942 at −0.75 mag, G2 noise 1.13–1.53. Every group sits on spikes or wings of the five
  brightest stars (roll change 76.5° → 80.4°) or a mosaic edge. 0 candidates.
- Known case: SN Eos 101.2 / 101.1 fade 0.31–0.62 / 0.14–0.39 mag at 1.9–4.4σ over 37 d (not hits).
- With #571 the MACS J1931 core now has a 37 d and a 392.6 d null.
- **Failed approach:** none. Deviation: a first run with `--epoch2-catalogs 3` was re-run with `3 4 5` before any hit
  was read.
- **Handoff:** the last MACS J1931 inventory pair (9493 o001 → 12299 o001, 355 d, both shallow) is not queued; it
  overlaps #571's baseline. Next new two-epoch input: Abell 370 from 2026-12-29 (`upcoming.json`).

## 2026-10-26: RX J0152 family 4: RELICS BPZ photo-z cannot decide the three chance-level matches (gate P fails; D-034 addendum br)
- **Result** (`results/lens_consistency/rxj0152_fam4_photoz/RESULT.md`; plan frozen before any catalogue row):
  gate P fails, 5 / 14 SLICE control images inside BPZ's 95 % interval; the spectroscopic family 1 fails too.
  Outcome U, no reading. Family 4's own images get z_b 3.266 (4.1) and 0.209 (4.2).
- Post hoc: removing the median control offset (−0.238″, +0.277″) gives 6 / 14, still failing.
- **Failed approach:** HST-resolution BPZ (RELICS v1) as the photo-z discriminant on RX J0152 arcs. DJA v7 has no RX
  J0152 field (public index read 2026-10-26). The LAM atlas still answers with a JavaScript bot check (HTTP 418);
  not bypassed.
- **Handoff:** the family-4 line stays paused (addendum br "Revisit if"). #374 waits for the next weekly run.

## 2026-10-26: MACS J1931 two-epoch grid 6882 o038 → 12299 o001 (392.6 d, core): outcome N, 12 groups all ordinary; SN Eos 101.2 recovered fading
- **Result** (`results/transients/macs1931_grid/RESULT.md`; plan pushed before any pixel): 17 hits in 12 groups
  among 976 positions measured in ≥ 1 LW band; G1 0.94 at −0.75 mag, G2 noise 1.20–1.54.
- Known case: SN Eos 101.2 fades 1.65–2.31 mag at ≥ 9σ in all bands; 101.1 has no position of its own (nearest row
  0.43″, not a hit).
- Other groups: star spikes after the roll change, a mosaic-edge star dipole, and six detector-fixed pixels (post hoc
  `posthoc.json`: the same NRCBLONG pixel in all three filters' `_cal` exposures, DQ JUMP_DET, single-exposure
  coverage). 0 candidates.
- **Failed approach (first reading, corrected before review closed):** "cosmic rays" for the three-band dots; one
  cosmic ray cannot hit three filter exposures, the detector-pixel test replaced it.
- **Handoff:** MACS J1931's other inventory pairs (9493 o001, 773 s per band) are shallower and shorter; not queued.
  Next new two-epoch input: Abell 370 epochs from 2026-12-29 (`upcoming.json`).

## 2026-10-26: D115b stage F-P: the penalised source-plane re-fit is not validated (gate VFP `undetermined`); post hoc at f 0.80 / 0.75 the D14a merge is repaired but two D115a images stay lost (D-109 addendum 9)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_FP.md`; plan, gate and rule committed before the run):
  - Objective g = source-plane χ² + 100 × L (L = image-plane warnings + proximity-penalty units); Nelder–Mead over
    O1–O6, four runs in parallel, 1,000 evaluations each, initial simplex 0.003.
  - f 1.00: A stays feasible, 227.92 → 225.85; B (start 0.3 % off `best.par`) goes from L 3 to L 2 and never reaches
    L 0, budget-ended. Gate VFP `undetermined`; rule FP not applied.
  - f 0.80 / 0.75: L 4 → 2, χ²_S 218.29 / 218.25, no D115b flag image; D converged by its own tolerances.
- Post hoc: both remaining warnings are D115a images; the D14a proximity penalty is gone at both end points.
- **Failed approach:** a penalised local Nelder–Mead re-fit of this model in a cloud slot (does not recover
  feasibility from a 0.3 % start). By the plan, the local derivative-free route is closed for cloud slots.
- **Handoff:** D115b stays `inconclusive`. Reopen the re-fit only with a multi-hour owner-machine BayeSys run
  (addendum 4) or a Lenstool build with D52b's matching fixed; owner's call. Nothing queued on D115b.

## 2026-10-26: D115b stage F-S: the source-plane re-fit is not validated (gate VFS `undetermined`); post hoc every end point loses images in the image plane (D-109 addendum 8)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_FS.md`; plan, gate and rule committed before the run):
  - Nelder–Mead over the O1–O6 parameters on the `forme 0` χ², four runs in parallel, 2,000 evaluations each.
  - At f 1.00 the run from `best.par` reached 174.900 and the run from the perturbed start reached 193.797. Both
    ended on the budget and they disagree, so gate VFS is `undetermined` and rule FS is not applied.
  - f 0.80 and f 0.75 reached 172.37 and 172.58.
- Post hoc: no end point is clean in the image plane. Each has `nwarn` 6–9 and `chipenalty` 7496.88–14993.75 (image
  plane `chimul` 7831–15335 against 344.42). Lowering the free source-plane χ² moves the model away from the
  catalogued images.
- **Failed approach:** an unconstrained source-plane χ² as the objective of a local re-fit of this model.
- **Handoff:** next a frozen plan whose objective keeps image-plane feasibility: the source-plane χ² plus a
  lost-image / penalty term, or the image-plane χ² with D52b's matching fixed (needs Lenstool source changes, addendum 7). Validate it at f 1.00 first. D115b
  stays `inconclusive`.

## 2026-10-26: D115b stage VS: Lenstool's source-plane χ² is smooth at `best.par` (gate VS passes; D-109 addendum 7)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_VS.md`; plan, gate and tool committed before the run):
  - `forme 0` gives χ² 227.92 at `best.par`.
  - All 56 single-parameter series (28 O1–O6 parameters × 2 signs, 6 steps from 3 × 10⁻⁵ to 10⁻² of the range) are
    `smooth`: no jump above |Δχ²| 2 at offsets ≤ 10⁻³. Smaller jumps are not tested.
  - At 3 × 10⁻⁵ the changes are ±0.0001 to ±0.058 and scale about linearly. The image plane jumped by +12.1 at the
    same step.
- Post hoc: `best.par` is not the source-plane optimum, so the re-fit validates against its own optimum.
- **Environment:** piping micro.mamba.pm into tar was refused again. The sha256-checked conda-forge
  `micromamba-2.10.0-0.tar.bz2` worked, and Lenstool installed into the scratchpad.
- **Handoff:** next a frozen F-S plan: Nelder–Mead on the source-plane χ², validation (f 1.00) first, then f 0.80 / 0.75 / 0.70
  with the D115b extra image read at each end point. D115b stays `inconclusive`.

## 2026-10-26: D115b stage V3′: every small-step start is infeasible (gate `uninformative`); post hoc `best.par` sits on a χ² discontinuity in family D52b (+12.1) (D-109 addendum 6)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_V3P.md`; plan and tool frozen before the run):
  - Ladder of all-parameter starts at 0.1–2 % of each range: 8 / 8 infeasible, so no optimiser run; the hard-constraint
    local route is closed as the plan said.
  - Post hoc: single offsets of 3 × 10⁻⁵ of a range already switch D52b's χ² by +12.1 (D52c +14.2); 33 / 56 single
    ±0.1 % offsets feasible, 12 / 56 within 1 of 344.42; the 10⁻⁴ all-parameter start is feasible at 357.66.
- **Failed approach:** a χ²-tolerance gate (1 %, 3.44) around a published optimum that lies on a discontinuity.
- **Environment:** archive.stsci.edu's chain now ends at emSign Root CA - G1, missing from the container store; use
  `SSL_CERT_FILE` = `/root/.ccr/ca-bundle.crt` + certifi's `cacert.pem` (concatenated in the scratchpad).
- **Handoff:** next a frozen plan for a continuous objective (Lenstool source-plane χ², or image-plane χ² with D52b's
  matching fixed), validated on `best.par` first; F2-L at f 0.80 / 0.75 / 0.70 only after that. D115b stays `inconclusive`.

## 2026-10-26: D115b stage F2-L: the local optimiser's validation start is infeasible; gate V3 `uninformative`; post hoc only 7 of 56 single ±3 % parameter offsets keep every image (D-109 addendum 5)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_F2L.md`; plan frozen before any run):
  - Bounded Nelder–Mead over the 28 O1–O6 parameters, each evaluation one Lenstool `inverse 0` χ²; infeasible = a
    lost image (`nwarn`) or a proximity penalty.
  - The validation start (3 % of each range, alternating sign) is infeasible, and so are all 299 distinct evaluations; gate V3
    `uninformative`. The optimiser was not tested.
  - Post hoc: the start has `chipenalty` 56226.57 and D33 loses images; 7 / 56 single offsets are feasible (none of
    O1–O3).
- **Handoff:** next a frozen V3′ plan with steps of order 0.3 % of the range (ASSUMPTION, not yet frozen; same gate), then F2-L at f 0.80 / 0.75 /
  0.70 only if V3′ passes. D115b stays `inconclusive`. Lenstool: micromamba binary from micro.mamba.pm into the
  scratchpad, then `micromamba create -p <scratch>/lt -c conda-forge lenstool` (worked this run).

## 2026-10-26: W3 TESS 120 s product-level injections: 0.477 and 0.459 of the ideally identifiable simulated events kept at the two #561 best masses; both intervals cross one half; low masses insufficient; a search is not worth starting now (D-107 addendum 7)
- **Result** (`results/w3_kepler/tess120_inject/RESULT.md`; plan frozen before any flux; 362,291,257 B):
  - Draws: 200 rate-weighted draws (184 SPOC 120 s star-sectors) × 4 frozen scenarios × 30 simulated events.
  - Each event is paired: noise-free ideal, the file's cadences, our quality screen, and injection into PDCSAP
    with a blind detector.
  - Retention L2 / ideal: 0.4772 (0.4075–0.5499) at 220 km/s, 5.623 × 10⁻⁶ M☉; 0.459 (0.3762–0.5407) at 30 km/s,
    3.162 × 10⁻⁶ M☉. Both intervals cross one half (not a robust pass).
  - 10⁻⁷ and 10⁻⁸ M☉: 26 and 4 ideal events, insufficient.
  - Kept per step (220 km/s): gaps and edges 0.851, quality flags 0.839, real background 0.6684.
  - The background had 0 flags.
  - Review: the retention averages about 0.585 for most draws and about 0.106 for faint distant dwarfs (TIC
    R < 1 R☉, D > 1.5 kpc; 5 % of draws, 23 % of ideal events).
- **Effect on #561:** one expected event at the best 220 km/s population needs about 0.183 M☉ pc⁻³ (was 0.08734,
  ideal), and a 90 % null needs about 0.4215. A full TESS 120 s search reads about 3.3 TB. Carrying this to all
  TESS stars needs the sample to be representative.
- **Handoff:** no search is started. Not measured: SPOC upstream processing of a real event. Nothing is queued.

## 2026-10-26: Weekly network tests: accept MAST's stale listing size only when the file's jwst version differs (#374)
- **Cause** (#374, run 40327757906): MAST serves reprocessed jw02736 level-3 products (jwst 3.0.0) while
  the CAOM listing still shows prvversion 2.0.1 and the old sizes; `acquire` already warns and accepts that by design.
- **Change** (tests only): `test_live_fetch_small_catalog_is_idempotent` and
  `test_live_list_products_excludes_level2_members` keep strict size equality, and accept a mismatch only when the
  file (or S3 object) records a jwst version different from the listed `prvversion`.
- **Evidence:** both pass with `--run-network` from the cloud session (26 s), with both acquire warnings logged
  (119,744 B listed vs 296,707 B served; jwst 3.0.0 vs 2.0.1); offline suite 2322 passed, 34 skipped.
- **Note:** cached or manifested jw02736 files from earlier runs are 2.0.1 builds; re-fetches differ in sha256.
- **Handoff:** #374 closes when the next weekly job is green. Science next is unchanged (D115b F2 local optimiser).

## 2026-10-26: D115b Lenstool stage F2-B: the smallest BayeSys budget writes 0 samples in 900 s; gate V2 undetermined, so F2 needs a local optimiser from best.par (D-109 addendum 4)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_F2.md`; plan frozen before the run, 8515 fixed):
  `inverse 3 0.5 20` with O1–O6 free (`nlens_opt 6`, `input.par`'s limits) hit the 900 s cap (ASSUMPTION) on 4 threads
  with 0 samples in `bayes.dat`, so gate V2 is `undetermined`. Lenstool's sampler is out of reach in routine slots.
- **Post hoc:** 40 burn-in lines (22.5 s each), best ln(Lhood) −89,515.45 vs −302.92 for the fixed model: still
  prior samples. No D115b number; D115b stays `inconclusive`.
- **Handoff:** next is a frozen plan for a local optimiser started from `best.par` (e.g. SciPy Powell or Nelder–Mead
  over O1–O6 wrapping Lenstool `inverse 0`, about 0.5 s per χ²; a lost image = infeasible, as BayeSys rejects it; the
  proximity penalty counted), validated at f 1.00 from a perturbed start before f 0.80. Weekly network run
  40327757906 was still running at 13:34Z (#374).

## 2026-10-26: D115b Lenstool: D14a's ≈ 3748 is Lenstool's image-proximity penalty (rule P confirmed); D14a.1 is traced onto D14a.2's image from 8515 σ × 0.9 (D-109 addendum 3)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_D14A.md`; plan frozen before the run, stating
  what the source code and the stored f 0.90 file already showed): at every f ≤ 0.90 Lenstool adds one
  `chipenalty` of (30″ / 0.49″)² = 3748.44 to D14a, its rule for two predicted images of a family that coincide
  within 10⁻³″ (`src/o_chires.c`). Without it, Δχ² is +7.28 to +21.15 over f 0.90–0.70; that still scores lost
  D115a images at 0, so it is not a cost, and D115b stays `inconclusive`.
- **Post hoc:** from f 0.90, D14a.1 and D14a.2 back-trace to one image (0.006–0.008″ apart vs 1.259″ at f 1.00), so
  the model loses D14a.1 before the D115b flag image goes (f_L* 0.80), priced in its own row only by distance.
- **Failed approach:** Python urllib and curl with the proxy bundle alone fail on archive.stsci.edu; the proxy
  bundle plus certifi in `SSL_CERT_FILE` works (as in earlier runs).
- **Source reading for F2 (not run):** in an optimiser run (`inverse` > 2) `chi2_img` returns −1 when any image is
  lost, and `bayesapp.c` then rejects the sample; only the `chires` path scores a lost image at 0. So an `inverse 3`
  F2 run never accepts a model that loses a D115a image; a merged D14a.1 costs the 3748.44 penalty instead.
- **Handoff:** next is the frozen F2 plan (`nlens_opt`, 8515 moved forward, fixed-σ validation near 344.42) that
  says how lost and merged images (D115a, D14a.1) are counted, given the rejection rule above.
  #374: no weekly network run yet at 12:24Z.

## 2026-10-26: D115b Lenstool stages V′ and F: V′ passes (344.42); σ(8515) profile `costly` as frozen, post hoc not a usable cost (D-109 addendum 2)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT_VPRIME_F.md`; plan frozen before any run): gate V′
  passes, χ²_pos 344.42 vs header 344.298308 with `input.par`'s reference. Rule F: the flag image is gone from
  f 0.80 (96.48 km/s; the port's all-sources scan: f* 0.75), Δχ²(0.80) +3758.77 > 6 (ASSUMPTION) → `costly`.
- **Post hoc:** about 3748 of that is D14a's family row outside its image terms (row 3759.12 vs image rows 10.68 at
  f 0.90; not diagnosed), and lost D115a images score χ² 0 (2 warnings). So Lenstool's fixed-parameter barycentre χ²
  does not price this question; D115b stays `inconclusive`.
- **Failed approach:** the F2 cost probe (`inverse 3`, `limit` blocks only) stops at once: Lenstool needs
  `grille nlens_opt` with the freed potentials first (8515 is the 31st). The first invocation stopped there before
  writing output; re-run after storing V′ / F first (deviation).
- **Handoff:** next is a frozen F2 plan (`nlens_opt`, 8515 moved forward, fixed-σ validation near 344.42, lost images
  counted), after diagnosing D14a's family term. Lenstool install: conda-forge micromamba 2.9.0 package, sha256-checked.

## 2026-10-26: W3 short-cadence reach: Kepler SC and TESS 20 s / 120 s pass the frozen investment gate only at |M| ≲ 2 × 10⁻⁵ M☉, where long cadence cannot resolve the shape; no product reaches 10× at the baseline's masses (D-107 addendum 6)
- **Result** (`results/w3_kepler/shortcad/RESULT.md`; metadata, catalogues and noise-free models only, 19,938,373 B):
  - Inventory: Kepler SC 5,337 stars (24,381 SC months); TESS 20 s 63,967 stars; TESS 120 s 592,890 stars
    (1,737,708 single-sector records). Coverage per star is an upper bound; TESS was sampled by TIC ID.
  - The shape (≥ 3 exposures ≥ 1 mag dark, ≥ 2 exposures ≥ 10 % bright per side) needs t_E ≳ 2.5 exposures and
    ρ ≲ 1.1, with t_E and ρ tied to |M|, x, v and R_*.
  - Best density for one expected event (220 km/s, ε = 1 inside the shape, uniform density): baseline 0.6684,
    Kepler SC 0.1511, TESS 20 s 0.05005, TESS 120 s 0.08734 M☉ pc⁻³. With lenses only within 1 kpc (post hoc):
    0.6959, 0.8977, 0.1177, 0.1155.
  - The gate passes for all three, but only at masses the baseline cannot resolve. At the baseline's masses TESS
    120 s reaches 4.69–8.748×, Kepler SC and TESS 20 s about 0.7–1.6×.
- **Review:** multi-sector CAOM records had inflated TESS 120 s coverage about 2.9× (not stored). They are excluded, and the
  first version's "TESS 120 s most robust" is withdrawn. Point-source lookup below ρ 0.001 was also fixed.
- **Handoff:** one minimal plan, a noise-included injection test on 200 TESS 120 s star-sectors (about 370 MB), is
  proposed and not run. It needs the owner's authorization. Nothing else is queued.

## 2026-10-26: W3 / Kepler physical mapping: for a uniform negative-mass population with t_E ≥ 0.1 d, one expected detection needs |ρ_neg| ≥ 0.69 M☉ pc⁻³ even with every umbra crossing detected (about 7.6× the local baryonic density); recommendation C, pause (D-107 addendum 5)
- **Result** (`results/w3_kepler/physical/RESULT.md`; no light curve, image or injection):
  - The 20 tested cells map, through ρ · t_E = t_* = x R_*/v and the DR25 radii and distances of 1,971 of the 2,000
    searched stars, to negative masses of about 2 × 10⁻⁵ to 0.15 M☉ at a few to about 600 pc (medians). At 220 km/s,
    cells with t_* ≥ 0.1 d (8 of 20) are unreachable.
  - Expected detections N = Σ ε (4/π) τ_i T_i / t_E for a uniform |ρ_neg| along the sight lines. Most lenses there
    have ρ outside the tested 0.01–0.1, so three bounds are given. For N = 1 at t_E 0.1 d: 0.6944 M☉ pc⁻³ with ε = 1
    (a floor), 0.8696–0.9277 with the measured ε at all distances, 6.252–6.67 (220 km/s) with only tested-ρ lenses.
  - The floor is about 7.6× the local baryonic density (0.0914, Flynn et al. 2006 via Read 2014; ratio not stored).
    The whole unread pool (16,240 stars) would still need 0.07614–0.09535.
- **Sky to SAP:** cosmic-ray correction (bit 128) may remove real caustic spikes and is masked; the SPSD flag may
  mark an ingress. Neither is verified; neither can move the ε = 1 floor.
  - The `QMASK` comment and the #500 plan labelled several bits wrongly. The comment is corrected (Kepler Archive
    Manual Table 2-3); the mask and all results are unchanged.
- **Review:** the independent review found the measured-ε requirement assumed ρ inside the tested range along the
  whole sight line; bounds (b) and (c) were added and the headlines made conditional.
- **Handoff:** recommendation C (pause the W3 / Kepler branch); the owner decides. Nothing is queued, and no other
  branch is opened.

## 2026-10-26: D115b Lenstool re-fit stage V: gate V fails as frozen (+3.6 %); post hoc the cause is best.par's rounded reference (D-109 addendum)
- **Result** (`results/lens_consistency/d115b_lenstool_refit/RESULT.md`; plan frozen before any run): Lenstool 8.15.5
  (`inverse 0` + `chi2 1`) on `best.par` gives χ²_pos 356.67 vs the header's 344.298 (+3.59 % > 1 %, ASSUMPTION).
- **Post hoc:** with `input.par`'s full-precision reference (best.par rounds it to 6 decimals), Lenstool gives 344.42,
  within 0.04 % (not stored). Grid size does not matter. The 1.3 mas reference shift costs Δχ² 12.25 on this model (not stored).
- **Deviations:** the tool and tests were committed only after the first runs (a lint failure stopped the
  commits); the reported numbers are a re-run of the committed tool. The first run kept `input.par`'s unpublished
  `multfile` name and printed no χ².
- **Handoff:** next is stage V′ (the same gate with the full-precision reference, frozen as a deviation), then a frozen
  stage F plan (8515 σ free, Δχ² against V′). #374: the weekly network run had not started by 10:30Z.

## 2026-10-26: Lenstool 8.15.5 runs in the cloud; it matches the port on CANUCS MACS0416 and predicts the D115b image too (D-109)
- **Result** (`results/lens_consistency/lenstool_cloud/RESULT.md`; plan frozen before the run, gate R amended
  before the port comparison): conda-forge `lenstool` installs with micromamba into the scratchpad; `lenstool best.par`
  runs the pinned model unchanged. Gate R passes: 912 / 912 Lenstool-predicted images within 0.1″ of the port
  (median 0.00093″, max 0.033″); both codes predict the D115b extra image. The port finds 67 images Lenstool's
  `image.all` lacks (not diagnosed).
- **Deviation:** gate R re-stated after a look at `image.all` (per-image like-for-like reference); the first tool run
  failed at its output path and was re-run.
- **Handoff:** the D115b re-fit (8515 σ free) is no longer owner-machine-only: next, a frozen plan for a restricted
  `runmode inverse`, validated by a no-free-parameter run against `best.par`. #374: no weekly network run yet today
  at 09:26Z (the scheduled runs so far started 2026-10-12 15:29Z and 2026-10-19 13:20Z).

## 2026-10-26: W3 / Kepler fixed-rule search of new stars: 1,500 of 2,000 read, 0 reach the 1-mag pre-screen, 0 survivors; 3,710–4,855 effective star-years per cell (D-107 addendum 4)
- **Result** (`results/w3_kepler/s2000/RESULT.md`; list, batches, seeds, vetting order and stop rules frozen before
  any flux):
  - Batches 1–3 (1,500 stars, 0 download failures, 5,195.2 observing star-years) have no good cadence ≥ 1 mag below
    the quarter median, so there was nothing to flag or vet.
  - The #546 injection-recovery on each batch (3 × 20,000 events, 0 spurious) gives 3,710.2–4,855.0 effective
    star-years per W3 cell, and 4,958.9–6,475.3 with the #546 batch (same definitions).
- **Deviation:** batch 4 (500 stars) was not fetched. The download rate fell to 466,733 B/s, which projected
  its end after the 6-h limit (`batch4_decision.json`); the stars are unread.
- **Limits:** per-cell product-level joint limits (efficiency integrated, flat rate prior) are 4.628–6.044 × 10⁻⁴
  per star-year with #546 (95 % credible). They are conditional and separate per cell, not physical rates.
  #546's 2.996 / E_low stacked two 95 % steps and is 1.031–1.049 × the joint value, so it is relabelled
  approximate and conservative.
- **Fixed:** a screen crash before any output (missing descriptive field); `check_results.py` now keeps the decimals
  of comma-grouped numbers.
- **Handoff:** nothing is queued. Batch 4 or any further batch is the owner's call. No cache is left.

## 2026-10-26: SN Refsdal SX delay and μ ratio vs the seven blind models: no anomaly (D-034 addendum bq)
- **Result** (`results/lens_consistency/refsdal_sx/RESULT.md`; plan frozen before the tables were read): outcome N.
  Measured Δt_X1 376.0 +5.6 / −5.5 d (Kelly et al. 2023) vs Treu et al. 2016 blind models 224–361 d: 5 / 7 within 3σ;
  Sha-g / Sha-a flag (z +5.84 / +4.76), explained by their documented redshift-entry error (recalculated z +2.06 /
  +1.37, post hoc). μX/μ1 0.299 agrees with all seven (|z| ≤ 2.32). Every blind delay is short of the measurement
  (the known H0 < 70 preference; post hoc).
- **Handoff:** the lensed-SN blind-model series (H0pe, Encore, Requiem, Refsdal) is complete with no flag.

## 2026-10-26: Abell 2744 GLASS flanking pair 1324 o001 → o007: two-epoch grid, 0 hits
- **Result** (`results/transients/a2744_glass_flank/RESULT.md`; plan frozen before any pixel): outcome N, 0 hit
  groups among 4,795 catalogued positions (F277W / F356W / F444W, 373 d, outside the core). Injections −0.75 mag
  0.956, −0.44 mag 0.65; noise scales 1.16–1.38. Single-band passes are pixel blocks and one star dipole (contact
  sheet looked at, post hoc). A general two-epoch null at low magnification, not a lens-model test.
- **Deviation:** first invocation had `--epoch2-catalogs 3` (not `3 4 5`); re-run, only the corrected run reported.
- **Data:** six `_i2d` (1.9 GB) streamed from MAST and deleted.
- **Handoff:** the other frozen candidate is 2561 o002 → o006 (5.8 arcmin², 366 d). Abell 2744 core still waits for
  a new epoch; Abell 370 epochs from 2026-12-29. #374 waits for today's 06:17Z weekly run.

## 2026-10-26: SN Requiem measured delays vs the seven blind MACS J0138 lens models: no flag (D-034 addendum bp)
- **Result** (`results/lens_consistency/requiem_dt/RESULT.md`; plan frozen before the tables were read): outcome N.
  H0-free ratio Δt_2c,2a / Δt_2b,2a measured 1.148 (σ_ln 0.146) vs models 1.12–2.37 (z +0.02 to −1.97);
  Δt_2b,2a is longer than every model at H0 70 (z −0.65 to −2.86), below the flag.
- **Deviation:** Rodney et al. give delays relative to SN1 (= 2b); they were combined by independent draws (no
  covariance published). Their colour-only ages are figure-only and not used.
- **Handoff:** the MACS J0138 SN line waits on the Encore template photometry and the 1d / 2d reappearances.
  #374 waits for today's 06:17Z weekly run.
## 2026-10-26: SN Encore measured magnifications vs the seven blind MACS J0138 lens models: no flag, low power (D-034 addendum bo)
- **Result** (`results/lens_consistency/encore_mu/RESULT.md`; plan frozen before the tables were read): outcome N.
  Image z −1.75 to +1.36, ratio |μ_1b/μ_1a| observed 1.486 vs models 0.60–1.76 (z −0.29 to +1.33). The errors are
  dominated by simulated micro/millilensing: a flag needs a factor ≥ 2.90–3.62.
- **H0pe question (bn):** pooled offset +0.086 mag, 5 / 7 models positive ("same sense" by the frozen rule, each
  offset within about one σ_obs); Encore cannot test the 0.633 mag shared over-prediction. H0_MST in 64–80 for 4 / 7
  (point estimates); post hoc 6 / 7 1σ intervals reach it (not WSLAP+).
- **Deviation:** the rule tests were written after the first run (functions unchanged).
- **Handoff:** rerun `scripts/encore_mu_check.py` when template photometry or the image 1d reappearance is published.
  No other lensed-SN standard-candle table is queued. #374 waits for today's 06:17Z weekly run.
## 2026-10-26: SN H0pe measured magnifications vs the seven blind G165 lens models: no image or ratio flag; common offset (D-034 addendum bn)
- **Result** (`results/lens_consistency/h0pe_mu/RESULT.md`; plan frozen before the tables were read): outcome N.
  No image has |z| > 3 in every model; all 14 model ratios μ_b/μ_a, μ_c/μ_a agree (|z| ≤ 0.96, shared
  calibration cancelled). Deviation after review: microlensing from Pierel et al. Table 4 instead of the placeholder.
- **Common offset:** all 7 models over-predict μ by +0.247 to +0.883 mag (WSLAP+ +1.714); pooled 0.633 mag (0.453
  without WSLAP+, post hoc). Agrawal et al.'s 1.073 mag reads "method-dependent" under the frozen rule (the tabulated μ
  give less; the cause of the gap is not tested).
- **Mass sheet:** H0_MST 53.7–98.0 km/s/Mpc for the six usable models, 0 / 7 point estimates in 64–80 (frozen); post
  hoc every usable 1σ interval reaches 64–80, so no power to reject a sheet.
- **Reading:** a factor shared by all images (calibration, model slope or sheet, or uniform demagnification) cannot be
  separated on these tables. Not a candidate.
- **Other checks this run:** DJA has no NIRSpec table newer than v4.6 (v4.7–v5.1 keys absent), so the MACS1149 16 and
  El Gordo third-image rechecks still wait. The LAM atlas still redirects to `restricted.html` (02:10Z).
- **Handoff:** rerun `scripts/h0pe_mu_check.py` when the GO 4744 template photometry or the revised G165 models are
  public. #374 waits for today's 06:17Z weekly run.
## 2026-10-26: Cosmic Gems arc (SPT0615) vs the HST-era RELICS maps: no curve between the mirror clumps (D-034 addendum bm)
- **Result** (`results/lens_consistency/spt0615_gems/RESULT.md`; plan before the arc was evaluated): neither RELICS
  Lenstool v1 nor GLAFIC v2 crosses the tangential critical curve between clumps A.1 and A.2 at z 10.0, 10.2 or
  10.4 (both clumps negative parity, |μ| 3.70–5.68). Joint flag under the frozen rule, read as pre-declared: an
  HST-era model limitation, not an anomaly (the JWST-era models put the curve through the arc).
- Lenstool v1: curve 7.95″ from the symmetry point, counter-image 2.335″ from the JWST candidate (z 10.2, `offset`);
  GLAFIC v2: no curve within 15″, counter-image 18.898″ away (`none`).
- **Known-case check:** |μ| agrees in order with Salmon et al. 2018's RELICS μ ~ 4–7 for the same arc.
- **Deviation:** the rule-and-test commit failed on lint and landed after the run (line breaks only; re-run gave the
  same summary). The configured frame offset is 0 for both maps, so none was applied.
- **Hosts:** archive.stsci.edu (proxy + certifi bundle in `SSL_CERT_FILE`) and arxiv.org answer.
- **Handoff:** no SPT0615 follow-up queued (waits for a public JWST-era model or image table, or an arc z_spec).
  #374 waits for today's weekly network run.
## 2026-10-26: W3 / Kepler effective search volume of the #542 sample: 1,249–1,620 effective star-years per cell (D-107 addendum 3)
- **Result** (`results/w3_kepler/effsearch/RESULT.md`; plan frozen before restore and injection):
  - 20,000 injections on the 500 searched stars. The data were restored by list and sha256 (8,500 files; Q0 not
    fetched), and the uninjected re-screen equals #542.
  - E = 1,248.7–1,620.3 effective star-years per W3 cell (recovery 0.625–0.811 of 1,997.9 sampling star-years);
    0 spurious passes.
- **Losses** (post hoc grouping of the frozen stages, 5,052):
  - insufficient data in the edge or shoulder window 3,050 (at t_E ≤ 1 d mostly near gaps or quarter boundaries,
    post hoc);
  - coverage 681;
  - shape tests 581 (82 `edge:slow` and 25 `shoulder:no` on the 10 catalogued EBs);
  - grazing or short 483.
  - One EB (KIC 3954798) can never pass the one-off test.
- **Zero result:** product-level per-cell Γ95 is 1.909–2.522 × 10⁻³ per star-year. These are separate,
  conditional statements, not physical rates, and not an exclusion.
- **Expansion:** +500 stars halves each limit (about 3.8 GB, about half an hour of machine time, not
  stored); +5,000 cuts each
  limit to 0.091.
- **Handoff:** nothing is queued. A larger batch, or work on the edge losses, is the owner's call. The cache is
  deleted after the review re-check.
## 2026-10-26: Abell 2744 unused NIRCam epochs: footprint check, no unused pair through the core
- **Result** (`results/transients/a2744_epoch_footprint/RESULT.md`; plan and tested tool pushed before the one MAST
  query): outcome O. Of the 78 inventory pairs (#539, an upper bound), 0 are `core`, 28 `overlap` (outside the 1′
  core), 50 `none`. No unused epoch covers more than 0.315 arcmin² of the core disc. Largest off-core overlaps:
  1324 o001 → o007 (6.327 arcmin², 373.3 d) and 2561 o002 → o006 (5.817 arcmin², 365.6 d).
- **Post hoc control:** the used core epochs (2561 o001, 2883 o002, 3516, 3538 o007 / o008, 4111 o001) cover
  3.04–3.14 arcmin² of the core in their best filter, so the projection finds the core where it is imaged.
- **SN Eos note (no run):** a stacked HST ratio cannot settle Q2 of #544: separating R_HST 1.655 from JWST 1.382 at
  3σ needs σ_ln < 0.06 (not stored; ln(1.655 / 1.382) / 3), against 0.152 now. Not queued.
- **Hosts:** LAM atlas still `restricted.html` (00:10Z). MAST answers.
- **Handoff:** the Abell 2744 core waits for a new epoch (none in `upcoming.json`). Next two-epoch input: Abell 370
  epochs from 2026-12-29. #374 waits for today's 06:17Z weekly run.

## 2026-10-26: Efficiency rules for every round (owner rule; D-108)
- **New:** `docs/efficiency-rules.md` and `docs/pre-review-checklist.md`. They change process only; no
  method, threshold, review count or quality requirement changes.
- **Automated:**
  - the pre-commit hook `results-output-size` (`scripts/check_results.py --sizes`) fails on tracked plain
    outputs under `results/` above 500 kB and on tracked raw ledgers (28 older files grandfathered);
  - `.gitignore` covers `net_ledger*.jsonl`;
  - `scripts/push_branch.sh` merges a moved `main` before pushing;
  - `scripts/check_results.py --review` gives an advisory pre-review report (checklist items 1, 2, 3, 5,
    6).
- **Pointers:** root and `scripts/` CLAUDE.md now point to both files. The guarded "Owner decisions"
  section is untouched.
## 2026-10-25: SN Eos HST F110W 2024 − 2012 difference-image ratio: R_HST 1.66 (σ_ln 0.15), "agrees" with the model; cannot separate Table S1 1.81 from JWST 1.38
- **Result** (`results/transients/sneos_hst/RESULT.md`, plan frozen before any pixel): 4 of 6 PID 17504 F110W visits
  minus CLASH 2012 pass registration, detection and injection gates. Q1 (`sneos_ratio.decide`): "agrees" with
  R_model 1.162 (Δ 0.354 < 3σ 0.456; not stored). Q2: consistent with both Table S1 1.805 and JWST 1.382.
  101.1 is at S/N 3–6.5 per visit, which limits the precision.
- **Deviation:** the template pre-shift used a NaN edge that biased re-registration (5 / 6 visits failed on the
  first run); fixed to `mode="nearest"` and re-run. Synthetic test does not reproduce the edge bias.
- **Post hoc:** random apertures kept 0.85″ (not 0.6″) from the SN: R 1.48, σ_ln 0.17, 3 visits, same decisions
  (`posthoc_minsep085.json`); the central value depends on that choice.
- **Hosts:** `s3://stpubdata/hst/public` byte ranges work; MAST and VizieR answer.
- **Handoff:** next: a deeper HST ratio needs the visits stacked (one ratio per epoch-group) or a forced-PSF fit; a
  ratio difference between HST F110W 2024 and JWST is not established by our pixels. #374 waits for the 2026-10-26
  weekly run.

## 2026-10-25: W3 / Kepler fixed-rule expansion search: 500 new stars, 1,732 star-years, 0 survivors; one catalogued EB triggers the pre-screen (D-107 addendum 2)
- **Scope:** owner-authorized exploratory search, `results/w3_kepler/expand/` (frozen `PLAN.md` before any new
  flux). The #529 rule is unchanged.
  - 500 never-used pool stars, all read (0 failures); 3.82 GB through the ledger.
  - 495 / 500 are inside the PLAN §3 applicability proxy. #529's recovery was not re-measured on this batch.
- **Layers:**
  - 1 star has cadences ≥ 1 mag dim: KIC 3954798, 2,848 cadences, 86 flagged runs.
  - All 86 runs fail the edge test ("slow"); they also fail one-off and the local shoulder test.
  - 0 survivors, so nothing vetted.
  - The other 499 stars have no cadence ≥ 1 mag dim.
- **KIC 3954798:** a Kirk et al. 2016 EB, P 0.91848 d, eclipses to 1.66 mag (post hoc description; not vetted).
  - Its edge rejection comes from the neighbouring eclipse falling inside the 1-d span window; its own edges are
    fast.
  - A similar EB with P ≳ 1.1 d (estimated) would rest on the one-off and shoulder tests.
- **Correction:** the "425 stars" in my chat answer after #529 was wrong. The earlier rounds read 372 distinct
  stars: 325 FGK pool stars (development 20, validation 45, search 260), 46 EB controls and 1 interface star.
## 2026-10-25: SN Eos flux-ratio literature check: no published ratio; HST 2024 F110W ratio 1.81 from published photometry
- **Result** (`results/transients/sneos_ratio/LITERATURE.md`, `literature.json`): neither Coulter et al. 2026
  (arXiv:2601.04156v2) nor Allingham et al. 2026 (arXiv:2602.14074) states a 101.2 / 101.1 flux ratio or discusses
  microlensing. Their |μ| give R_model 1.066 / 1.174 (pinned map 1.162), so #541's "agrees" stands.
- **New (post hoc, not a candidate):** from Coulter et al. Table S1, HST F110W 2024 R = 1.805 (σ_ln 0.039, stat), 0.43
  in ln above the model range; delay × light-curve slope gives ≤ 0.20. JWST 6882 / 9493 R = 1.100 / 1.118, inside it.
  Our 9493 pairs agree with the table's flux-drop ratios within about 1σ (not stored). A time- or wavelength-dependent
  ratio points first to microlensing; untested.
- **Correction:** the SN Eos predicted-images entry below said 101.2 "trails" 101.1; in our map it leads by 0.32 d
  (Δt −0.324 d), as in Allingham et al.; Coulter et al. Table S2 lists it 0.99 d after.
- **Handoff:** next: own HST 17504 − 2012 difference-image ratio (frozen plan, injections). MAST lists 38 public
  PID 17504 observations here (WFC3/IR F110W, WFC3/UVIS F814W, 2024-03) and 2012 CLASH templates (WFC3/IR F110W;
  F814W only from ACS/WFC, a different camera); counts from a session query (not stored). #374 waits for the
  2026-10-26 weekly run.

## 2026-10-25: SN Eos 101.2 / 101.1 flux ratio agrees with the VENUS model under the frozen rule
- **Result** (`results/transients/sneos_ratio/RESULT.md`; plan frozen in a3665b33 / 8450e58f before any pixel was
  read): difference-image aperture ratio R_obs 1.382 (σ_ln 0.083, 5 of 6 band × epoch pairs) vs R_model 1.162:
  "agrees" (below the 0.30 floor, an ASSUMPTION; about 2σ above the model on statistics alone). Per-pair ratios
  1.16–1.93 scatter beyond their errors (cause not tested).
- **Deviation:** an injection edge crash fixed before any measurement was read. **Post hoc:** gate I is weak (tests
  aperture linearity only); pairs share the early stamp.
- **Hosts:** `s3://stpubdata` anonymous byte ranges work; VizieR (Gaia DR3) works.
- **Handoff:** next: the literature check named in the plan (do Allingham et al. 2026 / the SN Eos discovery paper
  report the image flux ratio or microlensing?), then the ±1σ maps for an R_model range. #374 waits for the
  2026-10-26 weekly run.

## 2026-10-25: SN Eos predicted images and delays from the VENUS AstroLensPy v2.1 maps: every extra image leads
- **Result** (`results/transients/sneos/RESULT.md`; plan frozen in 89c06718, tool and tests committed before the run):
  gate P (`Lens_pot` is the potential of α: s 1.0000004, median residual 7.0e-5), S (101.1 / 101.2 matched) and M
  (|μ| / map 0.998, 1.000) pass. Five images at z 5.133; the three extra ones lead 101.1 by 1,238 d (μ −11.9),
  1,321 d (μ 14.5) and 19,656 d (μ 2.2); 101.2 leads by 0.32 d (corrected from "trails"). No extra image is a target in the three NIRCam epochs.
- **Post hoc:** the leading pair sits by a member's galaxy-scale critical curve; no MACS J1931 NIRCam epoch precedes
  2025-09-01. No Δt / μ uncertainty yet.
- **Handoff:** next: 101.2 / 101.1 SN flux-ratio test across the three epochs (model ratio ≈ 1.16, independent of the
  light curve; plan first). #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: Two-epoch NIRCam inventory on 19 cluster fields: SN Eos follow-up epoch is new data
- **Result** (`results/transients/epoch_inventory/RESULT.md`; plan frozen before the query, rule tested): 117 public
  or pending NIRCam epochs within 3′ of 19 cluster centres; 82 pairs pass the new-pair rule (Abell 2744 78, an upper
  bound: no footprint check; MACS J1931 3; MACS0647 1); 14 fields have none.
- **New input:** MACS J1931 programs 9493 (2025-10-08) and 12299 (2026-09-28) observe SN Eos (lensed system 101 of the
  pinned AstroLensPy v2.1 model) in F277W / F356W / F444W, the same pointing as VENUS.
- **Deviation:** the query ran before the tool was committed (lint stops); rule code unchanged.
- **LAM atlas:** still `restricted.html` at 20:09Z.
- **Handoff:** next: SN Eos lens-model test (predicted image positions and delays from the pinned maps, forced
  photometry in the three epochs with injections; plan first). Abell 370 epochs 7345 / 9371 / 5324 o015 become
  public 2026-12-29 to 2027-08-11. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: MAST HLSP search for JWST-era cluster lens models: none new
- **Result** (`results/lens_consistency/hlsp_search/RESULT.md`): HLSP cone queries at 18 lensing-cluster centres
  find lens-model HLSPs only from BUFFALO, CANUCS, RELICS, CLASH and Frontier, all used already. JWST-ERO, GLASS-JWST,
  TEQUILA and EVEREST hold mosaics, spectra or light curves. With the 2026-10-24 Zenodo search, the TASKS
  "MAST HLSP / paper-data" item is closed.
- **Hosts:** LAM atlas still redirects to `restricted.html` (19:09Z). archive.stsci.edu needs the proxy bundle +
  certifi (unchanged).
- **Handoff:** issue #465 closed (answered by D-034 addendum h and #468). Next: LAM atlas retry for SLICE Lenstool
  models; otherwise the lens-consistency line has no queued input. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: SPT0615 published images vs RELICS Lenstool v1 / GLAFIC v2: both near 1, no flag (D-034 addendum bl)
- **Result** (`results/lens_consistency/spt0615_images/RESULT.md`; plan frozen in a6ba478c): Paterno-Mahler et al. 2018
  Table 2. Both maps pass P, K0 (0.447″ / 0.283″) and F; at z_spec 0 misses; amplitude 0.987 / 0.997 (`near_1`): Q1
  `H_none`. The less-secure 3.3 / 3.4 / 3.6 miss Lenstool v1 but match GLAFIC: no joint flag.
- **Post hoc:** from the secure source Lenstool v1 predicts 5 system 3 images, GLAFIC 7; so addendum bk's SPT0615
  "intermediate" is a shape difference, not an amplitude offset.
- **Deviation:** the GLAFIC gate-P validate (κ / μ only) ran a minute before the plan commit was pushed.
- **Handoff:** the RELICS Lenstool v1 amplitude line has no open test left (bk paused, bl answered). Next: LAM atlas
  retry for SLICE Lenstool models, else the TASKS "Supporting" queue. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: SLICE Lenstool models: LAM atlas still closed, no other host found
- **Hosts:** data.lam.fr/sl-cluster-atlas (page and the ANIS `server/search/sl-cluster-atlas/model` API, with the
  cookie) still redirects to lamwws.lam.fr/restricted.html at 17:10Z. Cerny et al. 2026 name only the LAM atlas as
  the model host; a Zenodo API search (SLICE / "Strong LensIng and Cluster Evolution") and a web search find no
  mirror. Do not repeat this search; retry only the LAM atlas.
- **Handoff:** no authorized trial unit is open (X3, X4 wait on the owner) and the lens-consistency line waits on
  the SLICE models, so this run did no new measurement. Next: LAM atlas retry, then the TASKS "Supporting" queue.
  #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: RELICS Lenstool v1 amplitude over the |μ_ref| ≥ 10 region: gates pass, H_K undetermined (D-034 addendum bk)
- **Result** (`results/lens_consistency/relics_lenstool_mu/RESULT.md`; plan frozen in 09620d66 / c3d60577): region
  |μ_ref(z 2)| ≥ 10 from each reference's deflection Jacobian (gate T: derived κ matches published κ, ≤ 1.1e-5).
  Gate V passes (MACS J0553 1.635, Abell 3192 1.277 offset; RXC J2211 1.070, RX J0152 1.059 near 1; S ≤ 10 % of the
  overlap). Batch maps RXC J0600 1.384, MACS J0417 1.375 offset; WHL0137 1.038 near 1; SPT0615 0.772 intermediate →
  H_K undetermined (not rejected); batch line paused per plan.
- **Post hoc:** 1/R runs 0.05–0.10 below f_obs; inside S the RXC J0600 / MACS J0417 ratios vary (contact sheet), so
  their offset is partly a shape difference.
- **Handoff:** the per-cluster amplitude check (addendum bd) stays the rule. Next lens-consistency action: the SLICE
  Lenstool maps when the LAM atlas reopens (retry), or the newest TASKS "Now" item. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: RELICS Lenstool v1 2017-12 batch map-ratio test: gate V fails, H_K undetermined (D-034 addendum bj)
- **Result** (`results/lens_consistency/relics_lenstool_batch/RESULT.md`; plan frozen in cf7ec7d8): R = median
  |α_LT| / |α_ref| over |α_ref| ≥ 0.5 max on eight clusters. Gate V fails on Abell 3192 (R 1.247, offset cut 1.25);
  MACS J0553 1.543, RXC J2211 1.036, RX J0152 0.889 in class. H_K undetermined; RXC J0600 1.016, MACS J0417 1.129,
  WHL0137 1.037, SPT0615 0.605 stored, not read.
- **Failed approach:** a peak-fraction |α| region covers 84–99 % of each map overlap (post hoc), not the multiple-image
  region. Next statistic needs a critical-curve or image-position region.
- **Hosts:** archive.stsci.edu again needs the proxy bundle + certifi concatenated in `SSL_CERT_FILE`. ~0.8 GB streamed
  to memory, nothing stored.
- **Handoff:** next: re-frozen statistic on |μ_ref(z = 2)| ≥ threshold, gate V on the same four clusters. #374 waits
  for the 2026-10-26 weekly run.

## 2026-10-25: RELICS Lenstool v1 amplitude offset is not one z_ref normalisation (D-034 addendum bi)
- **Result** (`results/lens_consistency/relics_lenstool_zref/RESULT.md`; plan frozen in 909bd8dd): H_U (every
  RELICS Lenstool v1 map at z_ref 2.09) rejected: RXC J0232, RXC J2211 and RX J0152 miss f_pred by +0.22 to +0.58;
  the two offset clusters imply z_ref 1.73 (MACS J0553) and 2.09 (Abell 3192). H_C not supported: the 10 kappa /
  deflection headers carry no source-z or D_LS/D_S keyword. No global correction; the addendum-bd per-cluster check stays.
- **Post hoc:** MACS J0553, Abell 3192 and SMACS 0723 maps share one map maker (header `MAPMKR`) and dates
  2017-12-03…06; the three near-1 maps have three other makers. An association, not a cause.
- **Handoff:** next cheap test (H_K): RXC J0600 and MACS J0417 Lenstool v1 (same batch) should need 0.65–0.72 against
  z_spec families or a second model; RXC J0018 / SPT0615 / WHL0137 should not. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: SLICE MACS J0358 vs RELICS Abell 3192 maps: no flag; Lenstool v1 amplitude 0.69 again (D-034 addendum bh)
- **Result** (`results/lens_consistency/slice_relics_macs0358/RESULT.md`; plan frozen in 56a0b3bb): Lenstool v1 and
  GLAFIC v2 both usable (P, K0 0.25″ / 0.96″, F). No image missed by both models in reading A (families 4–6,
  exploratory) or B (families 1–3 at z_spec). Lenstool v1 needs one factor 0.674–0.721 in all six families
  (GLAFIC 0.999): Q1 H_sys, the third such RELICS Lenstool v1 map out of 5 usable.
- **Post hoc:** 0.692 = D_LS/D_S at z_ref 2.09 (hypothesis: map normalised at z ≈ 2, not at D_LS/D_S = 1).
- **Hosts:** archive.stsci.edu again needs the proxy bundle + certifi (`SSL_CERT_FILE`); arXiv e-print served.
- **Handoff:** next cheap test: the z_ref hypothesis on SMACS 0723 and MACS J0553 (their stored amplitude factors and
  z_lens; no new data). Remaining SLICE clusters have no RELICS or CLASH maps on MAST. #374 waits for the 2026-10-26
  weekly run.

## 2026-10-25: RX J0152 family 4 revised forced photometry: gate V fails at the Lenstool position, undetermined; chance-level matches (D-034 addendum bg)
- **Result** (`results/lens_consistency/rxj0152_fam4_photometry_v2/RESULT.md`; plan frozen in e566d3e): ten VENUS
  bands, 0.3″ forced apertures, single-image injection. Gate V 27 / 30 overall but 2 / 3 at the predicted positions
  (Lenstool missed); C 7 / 12; D fails (1.50 < 1.67); chance gate X: λ 2.27, observed 3, P 0.40. Outcome O3
  undetermined; no flag. Had V passed: O1c (not distinguished from field sources).
- **Failed approach:** a fixed 0.3 dex colour tolerance over nine bands rejects faint true injected copies (detected
  at the right flux, colour failed; post hoc) and still admits λ ≈ 2 field sources per region. Gate V credited a
  recovery to a pre-existing match (GLAFIC; strict count 1 / 3 at the predictions): a recovery test must require a
  counterpart absent without the injection.
- **Handoff:** the line is paused; reopen only with photo-z / spec-z of segments 127 / 131 / 112 or family 4 (D-034
  bg "Revisit if"). Still untested: SLICE MACS J0358 = RELICS `abell3192`. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: W3 / Kepler hard tests: simulated hard cases fool the #500 shoulder rule, real deep EBs fool neither; local rule adopted; 200-star search 0 flags (D-107 addendum)
- **Scope:** owner-authorized follow-up to #500; `results/w3_kepler/hard/` (frozen `PLAN.md`
  before any new flux or comparison). 2.19 GB through the ledger.
- **Phase A** (seen backgrounds, same injections): the #500 rule passes, per 100:
  - simulated eclipse inside a real in-quarter brightening: 56 (4 / 4 sources);
  - single unflagged bright cadences: 72;
  - synthetic 10–20 % brightening + eclipse: 86.

  The frozen local shoulder rule passes 0 in every family. Most of these 0s are guaranteed by the
  family definitions; RESULT §2 names the untested case (≥ 2 bright cadences in both shoulder
  windows, e.g. flares).
- **Real deep EBs** (10 stars, 2,892 windows): no window has a shoulder under either rule. The 32
  Kirk single events are all shallower than 1 mag (deepest 0.54 mag, post hoc) and are never
  flagged.
- **Validation** of the local rule on 25 unread stars passes:
  - W3 55–86 / 100 per cell (ρ 0.1 / blend 0.7 / t_E 10 d: 55, Wilson lower bound 0.45);
  - 10 families 0 / 100.
- **Cost:** 177 of 2,000 val W3 injections lost (10.6 % of the old rule's recoveries). Post hoc:
  72 of them at t_E 10 d, and 141 local-insufficient.
- **Search:** 200 new stars, 0 flagged runs, 0 survivors.
- **Failed approach:** a plain-JSON per-window dump and the ledger exceeded the 1 MB rule (about
  2.3 and 2.4 MB, not stored). They are now stored as gzip.
## 2026-10-25: RX J0152 family 4 forced photometry: injection gate fails, undetermined (D-034 addendum bf)
- **Result** (`results/lens_consistency/rxj0152_fam4_photometry/RESULT.md`): VENUS NIRCam (4 bands) at the three
  predicted third-image positions of family 4. Gate V fails (1 / 3 injections recovered), C passes 11 / 12, D passes;
  outcome O3 undetermined. Three colour-matched segments in the region are not read.
- **Failed approach:** injecting the whole pair stamp and using isophotal segment sums; faint copies fragment to cores
  (F277W 1.56–2.27 vs window floor 4.51). Post hoc chance control: 1.53 expected vs 3 observed (P 0.20) at 0.3 dex.
- **Handoff:** next is a re-frozen plan: single-image injection (4.1 × μ3/|μ4.1|), 0.3–0.5″ aperture forced fluxes,
  all ten VENUS bands, the chance control as a frozen gate. Also untested: SLICE MACS J0358 = RELICS `abell3192`.
  #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: SLICE RX J0152 vs three RELICS maps: no flag; Lenstool v1 amplitude normal here (D-034 addendum be)
- **Result** (`results/lens_consistency/slice_relics_rxj0152/RESULT.md`): RX J0152.7−1357 (RELICS `cl0152m13`) has three
  HST-era map sets on MAST (Lenstool v1, GLAFIC v2, Zitrin LTM-Gauss v1), missed by the addendum-bc search. Frozen
  addendum bc/bd rules: all three pass P, K0 (rms 1.22″ / 0.49″ / 0.63″) and F; family 7 (JWST-new) and family 1 at
  z_spec 3.93 matched by all; no joint flag. Amplitude factors 1.045 / 1.028 / 1.045, all `near_1` (Q1 = H_none):
  the Lenstool v1 offset is per-cluster (2 of 5 clusters), so addendum bd's check stays a per-cluster step.
- **Post hoc input:** all three models predict an uncatalogued positive-parity image of family 4 (merging pair
  4.1 / 4.2) 16.7–22.2″ from the pair, μ +2.4 to +3.8, model positions 2.5–5.6″ apart (`posthoc.json`). Not tested
  against imaging; ordinary explanations listed in RESULT.md.
- **Handoff:** next is a frozen plan for forced photometry at the three predicted family-4 positions in NIRCam
  imaging (expected flux = pair flux / μ ratio 4.7–7.7). A MAST CAOM query (r = 0.001°; not stored) finds level-3
  NIRCam images of GO 5594 (SLICE; F150W2, F322W2) and GO 6882 (VENUS; F090W–F444W, 10 filters) at all three
  positions and at the pair. Also untested: SLICE's MACS J0358.8−2955 is RELICS `abell3192` (glafic/ and lenstool/
  model directories on MAST). LAM atlas still "restricted" (10:10Z). #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: RELICS GLAFIC v2 vs SLICE images: MACS J0553 Lenstool flags are Lenstool-specific (D-034 addendum bd)
- **Result** (`results/lens_consistency/slice_relics_glafic/RESULT.md`): frozen addendum-bc rules with the second
  HST-era model. MACS J0553 GLAFIC passes P, K0 (0.88″) and F; 11.1 at 0.08″ (Lenstool v1 3.49″); z_spec families
  11 / 11; amplitude factor 0.966 (0.83–1.05) vs Lenstool v1 0.64–0.71. RXC J2211 GLAFIC usable (Lenstool was not):
  reading A 16 / 22, flags in families 4, 5, 8, all family-wide. No image missed by two usable models; no flag.
- **Derived rule:** RELICS Lenstool v1 maps need an amplitude check against a second model before any reading
  (SMACS 0723 and MACS J0553 both off in the same direction; readme v3 says D_LS/D_S = 1 for all).
- **Hosts:** LAM atlas still redirects to "restricted" (09:10Z). archive.stsci.edu works with the proxy CA plus certifi
  concatenated as `--cacert`.
- **Handoff:** RXC J2211 families 4, 5, 8 and MACS J0553 12 wait on the SLICE Lenstool models. Next: another
  lensing-consistency observable on a JWST-era list, or the D115b Lenstool re-fit (owner machine). #374 waits for the
  2026-10-26 weekly run.

## 2026-10-25: RELICS Lenstool maps vs SLICE images on three clusters: one held-out flag, MACS J0553 11.1 (D-034 addendum bc)
- **Result** (`results/lens_consistency/slice_relics_heldout/RESULT.md`): frozen addendum-bb rules, one model per cluster.
  RXC J0232 usable (K0 0.69″; z_spec families 8 / 8); RXC J2211 fails F (Dec −0.52″); MACS J0553 usable (K0 1.32″),
  reading A 26 / 27 with 11.1 at 3.49″ (lensing-residual input), reading B 4 / 11 at z_spec.
- **Post hoc:** the MACS J0553 z_spec misses fit one D_LS/D_S factor (0.637–0.708 over all 21 families; RXC J0232 /
  J2211 0.97–1.09): a model-amplitude difference, cause not isolated; published κ and μ(z = 2) maps agree with the deflections.
- **Handoff:** 11.1 and the MACS J0553 amplitude wait on the SLICE Lenstool models (LAM atlas still "Restricted access"
  at 08:10Z). No other SLICE cluster has public HST-era deflection maps found on MAST (SMACS J2031: none).

## 2026-10-25: MACS J2129 CLASH HST-era maps vs the SLICE JWST-era images: both fail K0 and F (D-034 addendum bb)
- **Result** (`results/lens_consistency/macs2129_clash_heldout/RESULT.md`): SLICE (Cerny+2026) Table 8 gives 53 images
  in 17 families (13 spectroscopic). Under the frozen MACS0647 rules both CLASH Zitrin v2 models fail gate K0 (rms 2.05″
  / 2.03″ > 2.0″) and frame check F (Dec +0.59″ / +0.74″ > 0.5″); no usable model, no reading. Post hoc: 18.1 / 18.2 miss
  by 4.9–6.7″ in both; PIEMD + eNFW fits z below z_spec for 12 / 13 families.
- **Hosts:** the LAM SL Cluster Atlas (data.lam.fr, holds the 14 SLICE Lenstool models) answers "Restricted access"
  (security suspension). archive.stsci.edu still needs the certifi CA bundle (`SSL_CERT_FILE`).
- **Handoff:** retry the LAM atlas for the SLICE models (14 JWST-era clusters with image lists in SLICE Table 8;
  only the MACS J2129 block is transcribed). #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: MACS0717 MARS held-out stage: no held-out spectroscopic images exist (input check)
- **Result:** the MARS MACS0717 catalogue (31 images, systems 1, 3, 4, 6, 12, 13, 14, 15, 19, 68;
  `results/lens_consistency/mars_hff_inputs/imageplane_MACSJ0717.ecsv`) is exactly Limousin et al. 2016's ten
  spectroscopic systems (A&A 588, A99, Tables 5–6), and all 26 stored Sharon v4cor gold images
  (`macs0717_models/sharon_gold_images.ecsv`) are MARS images. So no spectroscopic image is held out from MARS on
  MACS0717; the CATS list adds only model-z systems (not a held-out test: z is the other model's parameter). One web
  search found no JWST-era MACS0717 image list (VENUS 6882 imaging only, D-041 inputs). MARS stays unvalidated on
  MACS0717; no run, no flag.
- **Handoff:** MACS0717 held-out route closed until a JWST-era spectroscopic image list is published. Next unchanged:
  the D115b Lenstool re-fit (owner machine) or a newly public JWST-era list. #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: El Gordo third-image candidates at DJA NIRSpec redshifts: no input (D-034 addendum ba)
- **Result** (`results/lens_consistency/elgordo_third_specz/RESULT.md`): DJA v4.6 (all 99,478 rows) has no row within
  0.5″ of any Diego+23 image, so the frozen control gate Z fails and 6c / 13c / 20c (and 4c, 15c, 18c, 19c) are
  `not decided`. Post hoc: no DJA row within 10′ of El Gordo; MAST lists only NIRCam imaging there (1176, 6882).
- **Handoff:** the El Gordo third-image question waits on a public NIRSpec / MUSE z at the candidates or a JWST-era
  model with maps. The position-residual route stays floor-limited (addendum az). Next: the D115b Lenstool re-fit
  (owner machine), or another lensing-consistency observable (flux ratios on new JWST-era image lists). #374 waits
  for the 2026-10-26 weekly run.

## 2026-10-25: Held-out residuals across fields and models: no flag; per-field floors (D-034 addendum az)
- **Result** (`results/lens_consistency/heldout_synthesis/RESULT.md`): the 11 stored held-out tables (addenda ap–ay)
  under one frozen rule set. No image is missed by two primary models and isolated in its family (0 flags); no
  isolated miss in any table; the only shared misses (SMACS 6.1, 7.1, 17.1) are family-wide offsets. Floors (P95 of the
  best primary model): MACS0416 1.31″, MACS1149 2.40″, SMACS 0723 3.39″, Abell 2744 4.07″, Abell 370 5.76″, El Gordo
  7.36″. Post hoc, counting seen siblings, El Gordo 6c / 13c / 20c are isolated (single model; addendum ay).
- **Handoff:** the image-position residual route on these six fields is limited by the floors above until finer or
  second JWST-era models are public. Next: a JWST-era model of one of these fields fitted without part of a later
  list, or the D115b Lenstool re-fit (owner machine). #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: El Gordo Caminha+2023 vs the JWST-era Diego+2023 images: gate H fails (D-034 addendum ay)
- **Result** (`results/lens_consistency/elgordo_heldout/RESULT.md`): 218 Diego+23 image rows, all 56 Caminha images
  seen, 162 held out. Primary (MUSE z_spec families, 46 images): rms 1.64″, 93 % within 3″, fails on rms; > 3″ are
  6c, 13c, 20c. Post hoc: all three are JWST-proposed third-image candidates; the 7 tested candidates give 3.55″,
  the other 39 images 0.961″. Caminha's own predictions there are m ≈ 29 (`undetectable`); faint sources sit at the
  candidate positions (contact sheet). Misidentification vs model error not separated. No second model; no flag.
- **Failed approach:** LaTeX footnote marks in the table's z columns broke the parser; fixed before the run.
- **Handoff:** gate H now fails on SMACS 0723, Abell 370, MACS1149, Abell 2744 and El Gordo (passes only MARS on
  MACS0416). Next: spectroscopic z for El Gordo 6c / 13c / 20c if published, a JWST-era model with public maps and
  a held-out list (GLASS / MARS JWST releases), or the D115b Lenstool re-fit (owner machine). #374 waits for the
  2026-10-26 weekly run.

## 2026-10-25: Abell 2744 Bergamini+23 and MARS vs UNCOVER v2.0-only images: both fail gate H (D-034 addendum ax)
- **Result** (`results/lens_consistency/a2744_heldout/RESULT.md`): Bergamini+23 on 43 held-out UNCOVER spectroscopic
  images: rms 1.78″, 88 % within 3″, fails on rms; the 5 images > 3″ are all family 80 (z 3.67). MARS (reported
  only): 67 / 78 held-out images off its map. Post hoc, in the NW clump the z ≥ 3 families 72 / 80 / 81 (mostly family 80) have
  2.34″ against 0.27″ for the z < 3 ones; ordinary causes (mass slope, z, estimator) not separated.
  No validated second model on Abell 2744; no flag.
- **Handoff:** gate H passes only for MARS on MACS0416 (addenda ap, at, au, aw, ax). Next: a JWST-era model with a
  published constraint list that leaves out part of a later image list (Abell 2744 GLASS / MARS-JWST, El Gordo,
  Bullet), or the D115b Lenstool re-fit (owner machine). #374 waits for the 2026-10-26 weekly run.

## 2026-10-25: RELICS HST-era SMACS 0723 models vs the JWST-era images: all three fail gate H (D-034 addendum aw)
- **Result** (`results/lens_consistency/smacs_relics_heldout/RESULT.md`): seen = Golubchik+22's five HST families,
  held-out = 44 ICLv2 images of 16 JWST-era families. glafic v2 2.23″ (84 % within 3″), zitrin-ltm-gauss v2 2.73″
  (73 %), lenstool v1 7.28″; their seen-family rms is as large (2.43″, 2.68″, 9.27″). No validated second model on
  SMACS 0723; no flag.
- **Failed approach:** the first run overwrote arcs.dat spectroscopic z with `best.par`'s free-z dict (0 for systems
  1–5, 7); fixed and tested before any reading. Post hoc: the lenstool v1 arcsec map reads as about 1.25 × glafic;
  at 0.8 × it fits the seen families (2.29″). Treat RELICS lenstool v1 SMACS maps as unnormalised until checked.
- **Handoff:** held-out validation now fails on SMACS 0723, Abell 370 and MACS1149 (passes only MARS on MACS0416). Next:
  a JWST-era model of another field with a public held-out list, or the D115b Lenstool re-fit (owner machine). #374
  waits for the 2026-10-26 weekly run.

## 2026-10-25: MACS0416 MARS-only images in every CANUCS family: 2 absent, both ordinary; no candidate (D-034 addendum av)
- **Result** (`results/lens_consistency/m0416_mars_only_all/RESULT.md`): addendum as extended to all 111 families;
  gate R (reproduces the D115a target) and gate C2 (195 / 205) pass. 71 new families give 6 MARS-only targets, 2 read
  `lensing_residual_input`. Post hoc: D34 is MARS's image of the unpaired catalogued D34.2 (3.12″ > 3.0″ radius); D15
  is a MARS-only extra pair (critical curve 1.46″) the CANUCS model does not make (none within 10.89″); F200W shows
  nothing there. Vetting
  records `docs/candidates/macs0416-mars-D15-extra.md`, `-D34-extra.md`. The MARS / CANUCS route on MACS0416 is done.
  Correction: the MACS0416 MARS pixel is 1.263″ (addenda ar / as wrote 1.515″).
- **Handoff:** no held-out-validated second model exists on another field yet (MARS fails gate H on Abell 370 and
  MACS1149; addenda ap, at, au). Next: a MAST HLSP / Zenodo search for a JWST-era model of a field with a public
  held-out image list, or the D115b Lenstool re-fit (owner machine). #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: HST-era MACS1149 models (CATS v4.1, Sharon v4cor) vs the Schuldt+2024 new images: both fail gate H, no shared miss (D-034 addendum au)
- **Result** (`results/lens_consistency/m1149_hst_heldout/RESULT.md`): CATS v4.1 already lists 201, 301, SXa; on 11
  held-out images rms 2.46″ (82 % within 3″), carried by family 401 (4.50″, 6.00″). Sharon v4cor: rms 1.12″, 17 / 17
  within 3″ (fails on rms only). Post hoc, no image fails in two held-out models; the MARS miss is mainly
  MARS-specific (2.3× Sharon's and 3.1× CATS's rms on the same images). No validated second model on MACS1149; no flag.
- **Failed approach (again):** model fetches need `SSL_CERT_FILE` = proxy bundle + certifi (addendum aq note).
- **Handoff:** next, a two-model extra-image check on another field with a held-out-validated second model, or the
  D115b Lenstool re-fit with 8515's σ free. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MARS MACS1149 map vs the Schuldt+2024 new images: gate H fails, MARS-specific (D-034 addendum at)
- **Result** (`results/lens_consistency/mars_m1149_heldout/RESULT.md`): 18 post-2023 MUSE images (Schuldt+2024
  Table 2) as a held-out list; none in the MARS catalogue, 7 outside the map; gate H fails (rms 2.51″, 70 % within
  3″, 10 images). Post hoc, the CANUCS v1 maps (trained on them) give 0.849″, 17 / 17, so the families are
  self-consistent. MARS passes gate H on 1 of 3 fields; no MARS two-model stage on MACS1149.
- **Route found:** the CANUCS MACS1149 DR1 model has no public image list (readme: with v2); Schuldt+2024's new
  images are in the arXiv HTML Table 2 only (VizieR J/A+A/689/A42 holds the MUSE catalogue, not the images).
- **Handoff:** next, the same held-out test of the HST-era CATS v4.1 MACS1149 maps (pinned, D-035) on this list,
  or the D115b Lenstool re-fit with 8515's σ free. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS0416 forced photometry at the MARS-only image: the flux is the catalogued D115a.1 / D115b.1 arc (D-034 addendum as)
- **Result** (`results/lens_consistency/m0416_mars_only_phot/RESULT.md`): gate C2 at MARS positions passes (39 / 41);
  the MARS-only D115a image (|μ| 29.2) is `recovered`. Post hoc, the matching sources are the counterparts of
  catalogued D115a.1 and D115b.1 (0.85″ / 0.21″ from the target); D115a.2 (unpaired) is 3.24″ away. No new image;
  the D115 two-model route stops; D115b record unchanged (`inconclusive`).
- **Handoff:** next, a two-model extra-image check on another field with a held-out-validated second model, or the
  D115b Lenstool re-fit with 8515's σ free. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS0416 CANUCS extra images under the MARS maps: the D115b flag is CANUCS-only (D-034 addendum ar)
- **Result** (`results/lens_consistency/m0416_mars_extra/RESULT.md`): of 49 CANUCS extra-image predictions, 38 have
  a free MARS image within 3″ and 11 do not; all 5 with |μ_CANUCS| ≥ 10 are CANUCS only, the D115b flag included
  (7.29″). Vetting record updated; verdict stays `inconclusive` (MARS pixels 1.515″).
- **Handoff:** next, forced photometry at the one MARS-only D115a image (store its position first), or a
  two-model extra-image check on another field with a held-out-validated second model. #374 waits for the
  2026-10-26 weekly run.

## 2026-10-24: Abell 370 MARS held-out misses are reproduced by BUFFALO model A (D-034 addendum aq)
- **Result** (`results/lens_consistency/a370_mars_misses/RESULT.md`): the four Abell 370 images MARS misses by > 3″
  (3b.1, 5.3, 7.6, 24e.2) are all within 3″ under BUFFALO model A (0.49–2.18″); 36 / 40 reproduced by both, 0 by
  neither. Closed as MARS-specific model misses; no flag.
- **Failed approach:** `urllib` to archive.stsci.edu needs `SSL_CERT_FILE` = proxy bundle + certifi
  (docs/operations.md); the proxy bundle alone fails.
- **Handoff:** next, a MARS vs CANUCS two-model extra-image comparison on MACS0416 (MARS validated there by
  addendum ap). #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MARS HFF maps on held-out JWST-era images: MACS0416 reproduces, Abell 370 fails on rms (D-034 addendum ap)
- **Result** (`results/lens_consistency/mars_hff_heldout/RESULT.md`): first held-out test of a lens model on image
  positions it was not fitted to. MACS0416: 77 CANUCS images absent from the MARS catalogue, rms 0.514″, 100 % within
  3″ (gate H passes; training 0.513″). Abell 370: 40 images, rms 14.81″, 90 % within 3″ (fails; 4 images > 3″, two
  large misses 7.6 and 24e.2, not flags). MACS0717 / MACS1149 have no JWST-era list here.
- **Handoff:** next, Abell 370 7.6 / 24e.2 against BUFFALO model A under a frozen plan, or a MARS vs CANUCS
  two-model extra-image comparison on MACS0416. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MARS HFF free-form maps: C / U pass on six fields, gate K passes on four (D-034 addendum ao)
- **Search** (`results/lens_consistency/mars_hff_inputs/search.json`): Zenodo (12 queries) shows no JWST-era cluster
  map record not used or listed already; the unused HST-era Cha & Jee 2023 MARS record (six HFF clusters, 100 × 100
  maps, image catalogue) was taken instead.
- **Result** (`results/lens_consistency/mars_hff_inputs/RESULT.md`): plan frozen in 896c4c1, functions and tests in
  b28d5dd, both before the run. C passes and U picks arcsec on all six; gate K (mean source, catalogue z) passes on
  Abell 370 0.850″, MACS0416 0.513″, MACS0717 0.099″, MACS1149 0.742″; fails on Abell 2744 1.112″ and Abell S1063
  8.020″ (system 4 gets one predicted image; K-WLS 0.078″ reported). No flag read (frozen).
- **Handoff:** next, a frozen held-out stage on the four usable fields: JWST-era spectroscopic images absent from the
  2023 MARS catalogue (CANUCS DR1 lists for MACS0416 / MACS1149 / Abell 370 are pinned here). #374 waits for the
  2026-10-26 weekly run.

## 2026-10-24: SMACS 0723 Chow+2023 GLAFIC maps: U passes, gate K fails on systems 5 and 7 (D-034 addendum an)
- **Search:** Zenodo lens-model records (2026-10-24) show no new cluster-map record beyond those used, except Chow+2023
  SMACS 0723 (10.5281/zenodo.10158248, never used here). MAST HLSPs: archive.stsci.edu answers with the certifi CA
  bundle, but `/hlsps/glimpse/` and `/hlsps/pearls/` gave no directory listing; not searched further.
- **Result** (`results/lens_consistency/smacs_chow23/RESULT.md`): plan frozen in 014dc2c before any map value. On the
  16 fixed-z Mahler+22 images: C passes; U accepts only the arcsec, α_x-as-given reading (median 0.767″); gate K (mean
  source) fails, rms 10.18″, 12 / 16 within 3″; K-WLS (reported) 1.947″, 15 / 16. Systems 5 (mean-source estimator,
  WLS 0.62″) and 7 (4.82″ / 4.34″) fail. ICLv2 in the same run repeats 0.321″, so the harness is not the cause.
- **Post hoc:** system 7's free-z minimum is the grid edge (z 10, 1.08″); without it the WLS source gives 0.566″,
  13 / 13. The paper's spectroscopic systems are five at 1.38 ≤ z ≤ 2.21, so Mahler system 7's z 5.17 is a model
  value, not spectroscopic (D-034 addendum r rule 0 was an ASSUMPTION).
- **Deviation:** rule functions were written before the run but committed after it (a lint error stopped the commit).
- **Handoff:** route stopped as frozen. No other unused public JWST-era map record was found on Zenodo; next, a
  MAST HLSP / paper-data search for JWST-era maps (e.g. GLIMPSE, PEARLS) or new releases. #374 waits for the 2026-10-26
  weekly run.

## 2026-10-24: Abell S1063 WSLAP+ extra-image test (WLS source, DJA v7): C2 passes, no flag, 0 / 9 targets testable (D-034 addendum am)
- **Result** (`results/lens_consistency/s1063_extra/RESULT.md`): plan, functions and tests frozen in fdedcac before any
  value; WLS gate labelled as a post-failure deviation. F passes (22 / 36 within 0.5″, medians +0.008″ / +0.068″), K-WLS
  reproduced (0.5805″, 36 / 36), DJA v7 unit / grid pass, gate C2 passes 19 / 20 (arc 8 / 8) on GO 3293 F200W local
  noise; 9 targets, none testable (6 inconsistent_reference, 1 no_reference, 2 undetectable): no flag, no reach.
- **Reported:** without the containing-source rule C2 fails (15 / 20); without local noise it passes (22 / 23), no flag.
- **Contact sheet** (`sheet.png`) looked at: members near the system 10 / 12 circles, system 13 on a noisy streaked
  region; no class changed.
- **Handoff:** S1063 route closed (reopen with a deeper JWST-era S1063 catalogue or a WSLAP+ image list). Next: another
  field with public JWST-era maps and spec-z systems. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: Abell S1063 WSLAP+ JWST 2025: gate K fails on one system; WLS statistic 0.58″ (D-034 addendum al)
- **Result** (`results/lens_consistency/s1063_wslap/RESULT.md`): plan, functions and tests frozen in be21669 before any
  map value. Two α members streamed from the 1 GB Zenodo zip by range reads (≈ 262 MB, CRC-checked, deleted). On the 36
  Chan+2020 z_spec images: C passes, U picks arcsec (0.369″ vs 21.14″), gate K (mean source) fails, rms 4.197″, 94.4 %
  within 3″; system 10 (z 0.73) gets one predicted image. Declared WLS statistic (not a gate) 0.581″, 100 %. CATS v4.1
  gave 18.5″ on the same images (D-035 addendum b). DJA v7 lists `abells1063`.
- **Post hoc:** without system 10 the mean source gives 0.506″, 33 / 33.
- **Method:** HTTP range reads of single zip members (ZIP64 directory parsed, streaming inflate) avoid fetching a whole
  archive in cloud sessions (`s1063_wslap.fetch_member`).
- **Handoff:** next, a frozen S1063 plan gating on the WLS source (labelled deviation, addendum k precedent), then gate
  C2 on DJA v7 `abells1063` and the extra-image predictions. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: SPT-CL J0546-5345 LTM input check: unit check U fails; no spec-z systems (D-034 addendum ak)
- **Result** (`results/lens_consistency/spt0546_inputs/RESULT.md`): plan frozen in aa0a8ef, functions and tests in 4da5b19,
  both before any map value. Allingham+2025 LTM (Zenodo 10.5281/zenodo.16534337): α maps at z_s 3.5, 0.04″ / px, no unit
  keyword; 35 main images / 10 systems, 24 candidate rows. C passes (35 / 35 inside); Z: 0 systems with a spectroscopic z;
  U (per-system z free) fails: median minimum rms 27.72″ (arcsec; all minima on a z-grid edge) and 1.38″ (pixels) vs
  ≤ 0.5″, so the unit is undecided; K not run; no DJA v7 field.
- **Post hoc:** pixel reading, exact image plane at fitted z: rms 1.66″, 91.4 % within 3″; the authors report ≈ 1.2″
  (paper; other z and constraints, not directly comparable). The anchor system 3 fits at z 3.50.
- **Deviation (plan count correction):** the plan listed 45 / 14 main / candidate rows; the file has 35 / 24 (miscount; rule unchanged).
- **Handoff:** SPT-CL J0546 route stopped as frozen. Next: a field with public JWST-era maps and spectroscopic systems
  (Abell S1063 WSLAP+ is 1.0 GB, so it needs a stated reason). #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: RXCJ2211-0350 input check: no deflection maps; κ-derived deflections fail check D (D-034 addendum aj)
- **Search:** Zenodo lens-model records (2026-10-24) found VENUS GLAFIC v0.91 for RXCJ2211-0350 (10.5281/zenodo.20312327,
  CC0) and, not used, SPT-CL J0546 LTM, Abell S1063 WSLAP+ (1.0 GB) and CANUCS thesis image lists (SOURCES.md).
- **Result** (`results/lens_consistency/rxcj2211_inputs/RESULT.md`): checks frozen in e9ccd27, functions and tests
  before the run. Image list 146 rows / 43 systems (spec-z references for systems 1, 14, 32 only); maps κ, γ1, γ2 only.
  S passes (CSV source = image − deflection, 0.00016″, x along −RA). D fails: α from the κ map by FFT vs the CSV
  deflections, median 14.13″ (rule ≤ 0.10″); D-affine fails on the held-out half, 2.66″. No DJA v7 field. No gate-K
  residual or prediction read.
- **Post hoc:** one scale 0.763 ≈ D_ds / D_s(z_s 3) = 0.7575 leaves median 1.71″; the κ map may be normalised to
  D_ds / D_s = 1 (hypothesis).
- **Handoff:** RXCJ2211 map route stopped as frozen; only the header z_s reading was declared, so a retry that
  declares both normalisations before its run (as MACS J1931 check U did) is justified, but gate C2 would still lack a
  reference catalogue. Next: another field (e.g. SPT-CL J0546 LTM maps, input check
  first). #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS0647 at DJA NIRSpec redshifts: control S3 fails; held-out families not decided (D-034 addendum ai)
- **Result** (`results/lens_consistency/macs0647_specz/RESULT.md`): plan frozen in f537735, rules S1–S4 with tests in
  b91478c, both before the table was read. DJA v4.6 (same sha256 as the MACS1149 recheck) gives grade-3 z for 10
  Meena+2023 images, 9 families (one image each, 8 spectra: 6-1 and 6-2 share DJA source 3349). At those z the CLASH LTM-Gauss maps fail control S3: 11 / 19
  pre-JWST images within 3″ (rule ≥ 80 %); MACS0647-JD (z 10.17) and family 11 (z 2.59) miss by up to 10.9″ / 11.9″.
  Held-out families 13 and 15 are `not decided`. Post hoc, each source once: 10 / 16, still fails. Under this model
  the free z of addendum w hides these offsets; model error, a wrong spec-z match or a misidentified member are
  not separated.
- **Checked:** DJA has no table newer than v4.6 (v4.7, v4.8, v5.0, v5.1 HEAD 403, not stored), so MACS1149 system
  16 stays as recorded.
- **Handoff:** MACS0647 waits for a JWST-era model with public maps. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS J1931 stage 4 / 4b: MUSE Lyα references; gate L fails on count; 0 of 10 targets testable (D-034 addendum ah)
- **Result** (`results/lens_consistency/macs1931_muse/RESULT.md`): plan frozen in dea0952, deviation 4b in d2da6f9.
  ESO MUSE cube `ADP.2017-03-27T15:26:07.707` read as four 105 MB SODA band cutouts, deleted after use.
  - Stage 4 as frozen: no ≥ 5σ reference (best S/N 1.83); no reading.
  - Post hoc: the cube frame is offset from Gaia DR3 by ≈ (+1.30″, −0.88″) on 6 stars.
  - 4b (Gaia registration, MAD ≤ 0.062″): Lyα peaks at the nominal wavelengths; references 5.2, 6.1, 100.4 at
    15.4, 11.2, 7.0 σ. Gate L fails: 3 testable controls (rule ≥ 4), all 3 recovered (ratios 0.62–0.78).
  - Targets: 3 off the 1′ field, 1 at 1.36 σ, 6 without a reference (system 7 at 2.3 σ; 101 blended with 100).
    0 testable, no flag; not a null.
- **Looked at:** narrow-band contact sheet (not stored): line blobs at 5.1, 5.2, 6.1–6.3; no source at any in-cube target.
- **Failed approach:** a MUSE reference without frame registration (≈ 1.6″ offset, larger than the 0.8″ aperture).
- **Handoff:** the MACS J1931 extra-image line is exhausted with public data (F200W and MUSE). Next: another field with
  public JWST-era maps. #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS J1931 stage 3d: continuum-restricted F passes; 0 of 11 predictions testable (D-034 addendum ag)
- **Result** (`results/lens_consistency/macs1931_stage3d/RESULT.md`): plan frozen in 1314a97, functions and tests
  in bce45c1, both before any run. F_c counts only images with ≥ 5 σ F200W light at their position.
  - MACS0417 validation passes: 41 / 46.
  - MACS J1931: F_c passes, 17 / 18 (33 / 51 images faint).
  - Gate C2 passes: 11 / 11, arc-referenced 7 / 7.
  - 0 of 11 predicted extra images testable: 10 `no_reference` (systems 5, 6, 7, 100, 101, no F200W continuum at
    any observed image), 1 at 1.11 σ. No flag; not a null.
- **Looked at:** contact sheet of the 11 targets (not stored). No source at any target position.
- **Handoff:** the F200W own-reference route for MACS J1931 is finished. Next: a line-flux reference (public MUSE cube)
  for the five continuum-free spec-z systems under a frozen plan, or another field with public JWST-era maps.
  #374 waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS J1931 stage 3c: wider background box; frame check F fails again (D-034 addendum af)
- **Result** (`results/lens_consistency/macs1931_stage3c/RESULT.md`): plan frozen in e1f21a8 before any run. One builder
  change, background box 64 → 256 px (≈ 8″). MACS0417 gate passes (C2 shared 24 / 27, arc 10 / 10). MACS J1931: gate
  K-WLS repeats (0.630″); frame check F fails, 17 / 51 within 0.5″ (rule ≥ 20); new chance control passes (mean 3.6).
  No gate C2, no flag reading: not a null.
- **Failed approach:** a wider background box does not raise F (17 vs 18 with 2″). Contact sheet (not stored): about
  20 / 51 positions show no visible F200W emission (13 of them spec-z, systems 5, 6, 7, 100, 101); the 8″ box leaves
  cluster light as large segments.
- **Handoff:** single-band F200W own reference stopped for MACS J1931. Next: an F restricted by a pre-declared continuum
  criterion, frozen and validated on MACS0417 first, or another field with public JWST-era maps; #374 waits for the
  2026-10-26 weekly run.

## 2026-10-24: W3 / Kepler dense-cadence pilot: validation passes; 60-star search has 0 flags (D-107)
- **Scope:** owner-authorized pilot; `results/w3_kepler/` (frozen `PLAN.md` before any target flux;
  `scripts/w3_kepler.py`, a thin interface to the W3 model and the ZTF chain).
  - Data: Kepler DR25 long-cadence SAP light curves, 100 FGK dwarfs at Kp 12–14, split 20 dev,
    20 val and 60 search. 766 MB through the ledger.
- **Validation (gate passes):** the 20 W3 cells (t_E 0.1–10 d, ρ 0.01 / 0.1, blend 1 / 0.7) recover
  78–91 / 100.
  - Among recovered injections the median edge bound is 0.041 d (90th percentile 0.22–0.27 d,
    post hoc).
  - Six ordinary control families pass 0 / 100 each. Every family is rejected by a property of its
    model, so this checks the chain; it does not test real ordinary events.
- **The shoulder test** (the brightening just outside the umbra) is the only test that stops single
  eclipses: without it they pass 85–91 / 100.
  - At review, 4 of the 100 real SAP light curves already met the shoulder criterion within a
    quarter (up to rel 1.17; `posthoc2.json`). A deep single dip there would pass.
- **Search:** 0 flagged runs in 60 stars, so no survivors and nothing vetted.
  - No star of the 100 has any cadence ≥ 1 mag dim. The real-data check met no deep ordinary
    dimming.
- **Limits:** efficiency is from the SAP product onward only; single band (achromatic not tested);
  t_E ≥ 30 d excluded; no rate limit computed. The physical judgement is unchanged.
- **Failed approach:** setting `w3_ztf.EDGE_RULE` at import leaked into `tests/test_w3_ztf.py`. It
  was removed; outcomes are unchanged (`rerun_compare.json`).
## 2026-10-24: MACS J1931 stage 3 stops at frame check F (D-034 addendum ae)
- **Result** (`results/lens_consistency/macs1931_stage3/RESULT.md`): rules frozen in 052ba6a before the run. Gate
  K-WLS repeats (rms 0.630″, 26 / 26). Own deblended F200W catalogue: 897 rows, depth 26.76 AB. Frame check F fails:
  18 / 51 images matched within 0.5″ (rule ≥ 20), medians 0.045″ / 0.004″. Review found 3 images outside the section;
  deviation 3b (`PLAN_3b.md`, frozen before its run) widens only the section: F fails again, 18 / 51 with 51 / 51
  inside. No gate C2, no flag reading: not a null.
- **Failed approach:** the stage V builder (2″ background box, 3σ, 25 px) leaves most MACS J1931 images undetected:
  15 / 51 positions inside any segment (post hoc, `posthoc.json`); contact sheet (not stored): systems 5, 6, 7, 100,
  101 faint, arcs 8.2, 9.1, 10.1, 12.2 unsegmented. The pipeline catalogue's S/N 4–6 depth proxy is undefined here too.
- **Handoff:** MACS J1931 needs a new frozen reference plan (deeper / multi-band detection or arc-aperture sums,
  validated on MACS0417 first), or move to another field with public JWST-era maps; #374 still waits for the
  2026-10-26 weekly run.

## 2026-10-24: MACS J1931 stage V: own deblended reference passes the MACS0417 gate C2 at the threshold (D-034 addendum ad)
- **Result** (`results/lens_consistency/macs0417_ownref/RESULT.md`): photutils builder (2″ background box, 3σ, 25 px,
  deblend contrast 0.001) on an S3 section of the MACS0417 GO 1208 F200W mosaic, 1,577 sources. V1 as frozen: depth
  undefined (0 rows at S/N 4–6), gate not valid. V2 amendment (frozen before its run): gate C2 shared pairs 28 / 35
  = 0.80, arc-referenced 14 / 14, passes with zero margin (CANUCS 37 / 40, pipeline 10 / 27).
- **Failed approach:** the route's catalogue depth proxy (median mag at S/N 4–6) cannot be computed on a 3σ / 25 px
  catalogue; with a NaN depth the class rule silently returns `ambiguous` for everything unmatched.
- **Handoff:** next is freezing stage 3 for MACS J1931 (`macs1931_counter/PLAN.md`: gate K-WLS, frame tables, the
  same builder on the GO 6882 F200W section, V2 chain); #374 still waits for the 2026-10-26 weekly run.

## 2026-10-24: MACS J1931 imaging footprint for the counter-image route (D-034 addendum ac)
- **Result** (`results/lens_consistency/macs1931_counter/RESULT.md`, `summary.json`): VENUS GO 6882 tile `o038_t041`
  covers all 51 used images (26 spec-z) in 10 bands; F200W i2d 1.29 GB, read by S3 byte range (header: 0.0312″ / px).
  MAST and S3 work from the cloud session; only archive.stsci.edu fails TLS.
- **Route proposal** (`PLAN.md`, not frozen, nothing run): own photutils deblended catalogue on a background-filtered
  cutout, validated first against the frozen MACS0417 gate C2 (stage V).
- **Handoff:** next is `/reuse-check` for photutils, then freeze the plan and run stage V; #374 still waits for the
  2026-10-26 weekly run.

## 2026-10-24: MACS J1931 gate K passes on the VENUS maps (pixel unit, z_s 5.079 normalisation) (D-034 addendum ab)
- **Plan** frozen in b7ac41b (`results/lens_consistency/macs1931_gatek/PLAN.md`) before any map value was read: the
  α normalisation from the authors' `k_dlds` values, unit check U against their `sourcepos.txt`, then gate K.
- **Result** (`RESULT.md`, `summary.json`): normalisation check passes (z_s 5.079); U picks the header unit (pixels):
  median source distance 0.110″ vs 363″ for the README's arcsec; gate K passes, rms 0.919″, 26 / 26 within 3″
  (WLS source 0.630″, reported). Over the 44 non-zero-z images the rms is 4.83″ (reported; systems 8, 10 and the
  mixed-z systems). Spec-z systems with extra predicted images: 1, 5, 6, 7, 100, 101.
- **Post hoc** (`posthoc.json`): system 8's source lies 3.18″ from the authors' at the catalogue z; not tested.
- **Failed approach:** archive.stsci.edu fails TLS through the session proxy (curl and urllib), so the VENUS
  mosaics / HLSP were again not checked.
- **Handoff:** next is a counter-image test design for the six spec-z systems, which needs VENUS imaging (MAST, or a
  local session if archive.stsci.edu stays unreachable from cloud); #374 still waits for the 2026-10-26 weekly run.
## 2026-10-24: New-data screening closed by the owner; Abell 370 1565 estimate labelled as a flux-ratio uncertainty
- **Owner, 2026-10-24:** the screening round is closed. Sunrise n0153, S1063 1316 / 1557 and Abell 370 1565 stay
  paused. Do not re-query the same archives or redo #492. Re-evaluate only on substantive new data, a published
  measurement, or an explicit owner task.
- **Wording fix (no new numbers):** the 1565 figures 0.14–0.21 (now) and 0.13–0.16 (after 2027-01-28) are
  uncertainties of the F150W/F200W flux ratio, not magnitude errors. They assume F210M exposure counts as
  F200W-equivalent time (assumed bandwidth ratio 2.259), and they are optimistic, unmeasured estimates that do not
  establish the reopen condition. Stated in `SCREEN.md`, `estimates_a370_1565.json`, the screening entry below and
  TASKS.

## 2026-10-24: MACS J1931 input check: image list and maps public, unit conflict, no reference catalogue (D-034 addendum aa)
- **Survey** (research subagent; not stored): of PLCK G165.7+67.0, MACS J0138, SPT-CL J0615, Sunburst, Abell 1689 and
  others, only MACS J1931 has public JWST-era deflection maps (VENUS AstroLensPy v2.1, Zenodo 10.5281/zenodo.18646525).
- **Result** (`results/lens_consistency/macs1931_inputs/RESULT.md`, `summary.json`): 51 used images in 19 systems
  (9 spec-z systems, 26 images); 0.04″ maps, header `BUNIT = 'Pixels'` vs README arcsec; `chires` rms 0.444″ (Bary);
  DJA v7 has no MACS J1931 field, so only gate K can run.
- **Failed approach:** the record's MUSE z list confirms only systems 100 / 101; systems 1–7 have no entry there
  (Caminha+19 not read). archive.stsci.edu did not answer (connection failure), so a VENUS HLSP was not checked.
- **Handoff:** next is a frozen MACS J1931 gate-K plan resolving the deflection unit and α normalisation first
  (maps 2 × 67 MB zipped, under the 200 MB rule); #374 still waits for the 2026-10-26 weekly run.

## 2026-10-24: Bullet Cluster extra-image test (WLS source): gate C2 passes, no flag (D-034 addendum z)
- **Plans:** `results/lens_consistency/bullet_extra/PLAN.md` (frozen 2a7e851) and the post-failure deviation `PLAN_1b.md`
  (frozen 6d75951, code 72d7b61, before any CANUCS pixel was read): the F200W `bgsub-sci` header has `PC` without
  `CDELT` and a 0.08″ `CD`, so the WCS is the header's `CRPIX` / `CRVAL` / `PC` at 0.04″, gated by the catalogue (W1)
  and by point-source centroids (W2).
- **Results:** F passes (92 / 135, medians < 0.001″); W1 passes (rms 1e-10″, catalogue 0-based); W2 passes (Δx −0.035,
  Δy +0.205 px, 51 sources; Δy near the 0.25 px limit); gate C2 shared passes (58 / 67, arc 37 / 42); 0 / 22 targets
  absent, **no flag**. Without the local-noise rule 5 targets read absent (N2a, N5a ×2, N5b ×2); locally they are
  pred / σ 1.0–2.4 near stars, bCG residuals and cluster halos (contact sheet checked). `RESULT.md`.
- **Failed approaches:** `WCS(header)` of the mosaic as written (3600″ / px); a 10-min background limit killed the first
  run (rules 1–3 ~16 min). `--plan-1b` reuses stored rule 2–3 outputs (~9 min, `nohup`).
- **Handoff:** Bullet extra-image line closed (null, limited reach). Next: input check of another field with public
  JWST-era maps and an image list (TASKS.md); #374 still waits for the 2026-10-26 weekly run.

## 2026-10-24: Bullet Cluster gate K: fails as written (mean source); gate K-WLS passes (deviation)
- **Plan:** `results/lens_consistency/bullet_gatek/PLAN.md`, frozen and pushed (3613c8f) before any map value was
  read; the > 200 MB reason is stated there (best-fit maps only at 50 mas, 219 / 205 MiB).
- **Result** (`RESULT.md`, `summary.json`): gate K fails, rms 1.196″ (≤ 1.0″), 97.0 % within 3″. K1b and K1e get one
  predicted image instead of three. Lenstool's own rms on the same fit is 0.41″ (`chires.dat`).
- **Post hoc:** without K1b / K1e, 129 images give rms 0.435″ (Lenstool 0.419″); a 0.1″ grid changes nothing; their
  back-traced sources scatter by 0.026–0.061″ yet switch between 1 and 3 images (caustic-straddling).
- **Deviation** (`PLAN_1b.md`, frozen in 3774ed9 after the failure; the Abell 2744 addendum k precedent): gate
  K-WLS passes, rms 0.391″, 135 / 135 within 3″; 18 families have extra predicted images. D-034 addendum y.
- **Data:** the two maps lived in the session cache only and were deleted.
- **Handoff:** next is a frozen gate C2 / extra-image plan with the CANUCS Bullet catalogue and the WLS source,
  frame check F first.

## 2026-10-24: New-data screening of three other lines: none qualifies now; no recommendation
- **Scope:** owner request; metadata and literature only (2.6 MB through the ledger), `results/screening_2026_10_24/`.
- **Sunrise n0153:** MAST shows only the 2022 and 2025 epochs; no spectrum.
- **Abell S1063 1316 / 1557:** nothing released since 2026-10-16. 19 of 39 116.28VK.001 products are released
  2026-11-20 to 2027-03-12.
- **Abell 370 1565:**
  - Unused public data exist: GO 5890 F150W (37,106 s), F210M (30,257 s) and NIRISS F090W WFSS (GO 3362).
  - The estimated uncertainty of the F150W/F200W flux ratio (not magnitudes) is 0.14–0.21. It is optimistic,
    includes an F210M → F200W exposure conversion and is not measured, so it does not establish the ≤ 0.15 reopen
    condition; a ratio gives no redshift.
  - #199's forced-photometry scripts were not kept.
- **Paused lines unchanged.** Re-screen points are in TASKS.

## 2026-10-24: Bullet Cluster reference-route input check: image list, JWST-era maps and reference all public
- **Result** (`results/lens_consistency/bullet_inputs/RESULT.md`, `summary.json`): CANUCS Bullet DR1 (GO 4598,
  Rihtaršič+2026) has the Lenstool gold list (135 images, 49 systems, 27 galaxies, all with a system z; equals the
  full list's gold rows), best-fit deflection maps at 50 mas (≈ 0.2 GB each, not read) and a photometry catalogue whose
  header carries every column of the frozen CANUCS DR1 mapping (20,138 rows, F200W in nJy). D-034 addendum x.
- **Failed approach:** the paper's Dropbox link serves a 24.5 GB folder zip and ignored the range request; ≈ 5.0 GB
  landed in the scratchpad before the time limit, then deleted. The CANFAR vault serves per-file URLs with ranges.
- **Handoff:** next is a frozen-plan gate K on the Bullet best-fit maps (state the > 200 MB download reason) with a
  frame check against the CANUCS catalogue, then gate C2 and the extra-image test.

## 2026-10-23: MACS0647 CLASH held-out test: LTM-Gauss reproduces the JWST-first systems at fitted z; no flag
- **Plan:** `results/lens_consistency/macs0647_clash_heldout/PLAN.md`, frozen and pushed (031af83) before any model
  read; rule functions tested (`tests/test_macs0647_clash_heldout.py`).
- **Result** (`RESULT.md`, `summary.json`): at fitted family z, CLASH LTM-Gauss passes gate K0 on the pre-JWST
  families (rms 1.66″, 37 / 38 within 3″) and frame check F (+0.13″, +0.10″), and reproduces 31 / 31 certain images
  of Meena+2023 systems 13–23 (rms 1.41″); PIEMD + eNFW fails K0 (2.34″). No flag. Post hoc (not in the plan): at
  the family photo-z both models do worse on the pre-JWST systems than on the held-out ones (LTM-Gauss 20 / 35 vs
  25 / 31), so photo-z are no redshift constraint; the fitted-z test only finds images off by > 3″ at every z.
  D-034 addendum w.
- **Hosts:** `archive.stsci.edu` failed TLS here because the session trust store lacks its root (emSign Root CA -
  G1); verification works with the proxy bundle plus certifi's Mozilla bundle (`REQUESTS_CA_BUNDLE` pointed at the
  concatenation in the scratchpad). The four CLASH deflection maps (≈ 70 MB each, sha256-verified) were fetched to
  the session cache and are deleted at the end of the run.
- **Handoff:** the CLASH maps add no lensing-residual input on MACS0647. Next: an input check of another field with
  public JWST-era maps, or MACS0647 again with spectroscopic z for systems 13–23 or JWST-era maps.

## 2026-10-23: MACS0647 reference-route input check: image lists and reference pass, no JWST-era model maps
- **Result** (`results/lens_consistency/macs0647_inputs/RESULT.md`, `summary.json`): Meena+2023 (72 images, 23
  systems, photometric z only) and Nishida+2025 (86 images, 28 sources) parsed from their arXiv TeX and unit-tested;
  where they share images they agree to about 0.1″ (66 / 86 Nishida images within 0.3″). DJA v7.0 passes SMACS rule 2 (7,956 rows). No public
  maps of a JWST-era model (Meena dPIEeNFW / Glafic, Nishida GLAFIC); only the HST-era CLASH Zitrin v2 maps.
  D-034 addendum v: the fitted-model route does not run on MACS0647. No prediction or residual read.
- **/code-review:** fixed before commit (Nishida z carry across a non-JWST first row, strict row and z parsing,
  write after the network check, whole-table hash, offset wording conditional on the matched subset, not-stored
  labels).
- **Failed approaches / hosts:** arXiv e-print transfers are cut at 8 MB and `arxiv.org` answered 429 to a range
  read; `export.arxiv.org` served the remainder. `archive.stsci.edu` failed TLS from curl in this session.
- **Handoff:** next is a frozen-plan held-out test of the CLASH maps on the JWST-first systems (Meena 13–23), or an
  input check of another field with public JWST-era maps.

## 2026-10-23: RXJ2129 reference-catalogue route, stage 2: gate C2 fails (4 / 7, arc 2 / 5); no flag read
- **Plan:** `results/lens_consistency/rxj2129_djaref/PLAN_2.md`, frozen and pushed before any read (El Gordo stage
  2b's rules; deviation D1: overlapping targets of the one-galaxy group 3 / S3-1 / S3-2 joined for flags,
  `merge_knot_targets`, unit-tested). Footprint check first: GO 2767 `o002_t001` F200W contains all 31 images.
- **Result** (`RESULT.md` § Stage 2, `summary.json` `stage2`): rules 2a / 2b pass; gate C2 fails (0.57 and 0.40
  against 0.8; also without the containing-source or local-noise rule). No flag read.
- **Contact sheet** (`sheet_2.png`, post hoc) looked at: the 3 absent controls all take one reference row (DJA 1506,
  16.38 mag, 3a 8.7″); faint sources sit in two of their circles. Without that row C2 is still below its minimum
  counts. Route closed for RXJ2129. D-034 addendum u.
- **Data:** F200W SCI (≈ 82 MB) and DJA table in memory; Lenstool members (≈ 300 MB) re-staged by range reads and the
  pipeline `_cat.ecsv` in the session cache, deleted.
- **Handoff:** the reference route validated on Abell 2744 and El Gordo, failed on SMACS 0723 and RXJ2129. Next is
  an input check for the remaining fields (e.g. MACS0647: image list, model maps, a reference that deblends arcs
  from cluster light) before any new stage.
- **/code-review:** fixed (a "not stored" label in D-034 addendum u, a duplicate import); recorded, not changed
  (frozen before the run, no effect here): a joined knot set is named by its first row, not its first absent row,
  and D1 is not applied to the no-local-noise block; the stage-2 driver is a third copy of the SMACS / El Gordo one.

## 2026-10-23: RXJ2129 reference-catalogue route, stage 1: gate K passes (rms 0.449″, 31 / 31); DJA v7.0 reference has the stage-2b columns
- **Why RXJ2129, not WHL0137:** WHL0137's only JWST-era image list covers systems 1–2, already tested with four
  RELICS models (D-033 addendum 4, 0 flags), and its JWST-era model has an undocumented deflection unit. RXJ2129
  has a JWST-era Lenstool model with public maps and the image list it was fitted to (Dhanasingham+2026, Appendix B;
  the Zenodo zip has no image list).
- **Plan:** `results/lens_consistency/rxj2129_djaref/PLAN_1.md`, frozen and pushed before the run. Script
  `scripts/rxj2129_djaref.py` (transcription unit-tested, `tests/test_rxj2129_djaref.py`).
- **Result** (`RESULT.md`, `summary.json`): gate K passes on 31 spec-z images in 10 families; DJA v7.0 header check
  passes (3,295 rows; headers only); 6 families with more predicted than catalogued images (stage-2 inputs, not
  read). D-034 addendum t.
- **Data:** Lenstool members range-read from the Zenodo zip (≈ 300 MB session cache, never committed; deleted before the session ends).
- **Handoff:** next is RXJ2129 stage 2 under a frozen plan with El Gordo stage 2b's rules (F200W tile footprint
  check first; program 2767 `o002_t001`). The plan must say how the S3-1 / S3-2 knot families and system 3 are
  counted (they lie in the same arcs), before any read.
- **/code-review:** fixed (rule 2 header fetched before the solve, strict JSON, coordinates pinned by checksum in the
  test); recorded, not changed: the stage-1 driver repeats the SMACS / El Gordo pattern (module-global `FIELDS`,
  repo-root relative paths), as its siblings do.

## 2026-10-23: SMACS 0723 reference-catalogue route, stage 2: gate C2 fails (16 / 23, arc 7 / 12); no flag read
- **Plan:** `results/lens_consistency/smacs_djaref/PLAN_2.md`, frozen before any read (El Gordo stage 2b's rules;
  deviations D1–D3: all 60 images, z-edge family 8 not flaggable, fixed / fitted z labels; D2 / D3 unit-tested).
  Run `scripts/smacs_djaref.py --stage 2`.
- **Result** (`RESULT.md` § Stage 2, `summary.json` `stage2`): rules 2a / 2b pass; gate C2 fails (0.70 and 0.58
  against 0.8; also without the containing-source or local-noise rule). No flag read; 0 / 11 targets testable.
- **Contact sheet** (`sheet_2.png`, post hoc) looked at: 5 of 6 `absent` controls show a source in the circle, all
  6 `absent_sources_too_faint`: flux-ratio misses of the route, cause not isolated. D-034 addendum s.
- **Data:** DJA table (38.6 MB) and the F200W SCI extension (≈ 196 MB) read into memory; pipeline `_cat.ecsv` in
  the session scratchpad, deleted.
- **Handoff:** SMACS's reference route is closed. Next: WHL0137 first checks its inputs: four RELICS models already gave 0 counter-image flags on systems 1–2 (D-033 addendum 4), and the RELICS HLSP has no image list for gate K, so the route needs a public JWST-era image list (Welch+2022 / Scofield+2025 tables) or moves to another field.

## 2026-10-23: SMACS 0723 reference-catalogue route, stage 1: gate K passes (rms 0.321″, 16 / 16); DJA v7.4 reference has the stage-2b columns
- **Plan:** `results/lens_consistency/smacs_djaref/PLAN_1.md`, frozen before the run. Script `scripts/smacs_djaref.py`
  (rules 0 and 2 as unit-tested functions, `tests/test_smacs_djaref.py`).
- **Result** (`RESULT.md`, `summary.json`): gate K passes on the fixed-z systems 1, 2, 3, 5, 7 (rule 0 ASSUMPTION);
  9 families with more predicted than catalogued images (stage-2 inputs, not read). DJA v7.4 header check passes
  (13,554 rows; headers only). D-034 addendum r.
- **Handoff:** next is SMACS stage 2 under a frozen plan with El Gordo stage 2b's rules (F200W tile footprint check
  first; DJA table ≈ 38.6 MB in memory), then WHL0137.

## 2026-10-23: El Gordo reference-catalogue route, stage 2b: gate C2 passes (14 / 15, arc 7 / 8), no flag; 1 of 16 targets testable
- **Plan:** `results/lens_consistency/elgordo_djaref/PLAN_2b.md` (only rule 2a changed, to `flux_auto × tot_corr`;
  its outcome was known and disclosed). Run `scripts/elgordo_djaref.py --stage 2b`.
- **Result** (`RESULT.md` § Stage 2b, `summary.json` `stage2b`): C2 passes; no flag; targets mostly untestable
  (7 undetectable, 4 no_reference, 3 undetectable_local, 1 inconsistent_reference, 1 recovered).
- **Data:** DJA table and the F200W SCI extension (≈ 185 MB) read into memory; pipeline `_cat.ecsv` in the session
  scratchpad, deleted.
- **Contact sheet** (`sheet_2b.png`, `sheet_2b_t23.png`) looked at: controls agree with their classes. Post hoc,
  the one testable target (23, `missing`) is the model's 23c, 1.538″ from the catalogued 23c: a model position
  error (as Abell 2744 78.3c), not a candidate. D-034 addendum q.
- **Handoff:** El Gordo's reference route is closed (no flag, 1 / 16 testable). Next: the next field (SMACS 0723 or
  WHL0137) with a reference catalogue, gate K first.

## 2026-10-23: W2 J2244 follow-up: the STScI default F160W PSF hooks up to our FLT exposures, but a no-galaxy ~1″ star pair still leaves a residual at the lens position (z 19); image-modelling line paused
- **Plan:** `results/w2_j2244_stpsf/PLAN.md`, frozen before any fit. Development test on #474 controls; J2244 not
  measured.
- **Download control first:** `scripts/net_ledger.py`, a persistent shared ledger that reserves before each request,
  counts received bytes and cuts off at the cap. Unit-tested and live-tested (the live tests touched the target's
  drz header only; no pixels). Total 105.3 MB of 1 GB.
- **Route:** the hst_notebooks WFC3 PSF notebook §2.2.1, the default STDPSF grid via photutils, fitted on single FLT
  exposures. Positions agree across dithers to 1.3 mas (sub-pixel consistency).
- **Result** (`RESULT.md`, `result.json`):
  - S fails: a real G 18 star is not modelled to the noise (χ²/ν 31–39), and its wings at 3–12 px are 3.0–3.1 %
    brighter than the model.
  - P fails: the no-galaxy pair gives z_P = 19.0 at the lens position. Wing, core-shape and two-visit contributions
    are not separated.
  - I passes on R: injected Sérsic light is mostly not absorbed (R ≈ 0.9 at 20–22 mag). Its z condition is already
    met by the no-galaxy residual.
  - Not worth a formal validation. Recomputation verified (sha256 re-fetch, byte-identical rerun); scratch deleted.
- **Failed approach:** the official default model on FLTs; focus perturbation needs at least 10 bright stars per
  exposure (not available).
## 2026-10-23: El Gordo reference-catalogue route, stage 2: grizli total-flux rule frozen; the unit check fails as written (stopped before any flux was read)
- **Plan:** `results/lens_consistency/elgordo_djaref/PLAN_2.md`, frozen with `flux_unit_jy`, `grid_rotation_deg`
  and `to_cat_dja` (unit-tested) before the run. The grizli 1.14.3 source shows the total flux needs the detection
  `flux_auto / flux_aper_k` factor too, so the handoff's `flux_aper_k × tot_corr` is not used. Footprint: GO 1176
  `o241_t012` F200W contains all 56 images. `a2744_uncoverref._reference_run` takes `field` / `frame`.
- **Result** (`RESULT.md` § Stage 2, `summary.json` `stage2`): grid check passes (0.0400″, north-up); unit check
  fails (23.69 mag); stopped. Post hoc: with `tot_corr` the zero point is 23.9 mag in every row (µJy). D-034 addendum p.
- **Handoff:** next is stage 2b: rule 2a as `mag_auto + 2.5 log10(flux_auto × tot_corr)`, the rest of PLAN_2.md
  unchanged (the full run then reads the ≈ 185 MB F200W SCI extension by range stream). Alternative not inspected:
  the DJA photo-z tar's `elgordo-grizli-v7.0-fix_phot_apcorr.fits` (SOURCES.md) may already carry total columns.

## 2026-10-23: El Gordo reference-catalogue route, stage 1: gate K passes (rms 0.754″, 56 / 56); the DJA reference lacks total-flux columns (rule 2 fails as written)
- **Plan:** `results/lens_consistency/elgordo_djaref/PLAN_1.md`, frozen before the run. Script `scripts/elgordo_djaref.py`
  (rule 2 as a unit-tested function, `tests/test_elgordo_djaref.py`).
- **Result** (`RESULT.md`, `summary.json`): gate K passes on the Caminha+2023 spectroscopic images in the JWST frame;
  15 families with more predicted than catalogued images (stage-2 inputs, not read). DJA v7.0 `fix_phot` reachable
  (headers only), segment shapes present, no total-flux column; post hoc: aperture fluxes plus per-band `tot_corr`.
  D-034 addendum o.
- **Handoff:** next is a frozen stage-2 plan defining the reference flux from `flux_aper_k × tot_corr` (unit-tested),
  gated by C2 on the catalogued controls, with the F200W mosaic read by range.

## 2026-10-23: Abell 2744 78.3c vetted: a model c-position error, closed (no open flag left in stage 2c)
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN_vet78.md` (tests 1 and 1b, each frozen with its
  unit-tested rule before its run). Script `scripts/a2744_vet78_cats.py`.
- **Test 1, CATS v4.1:** "tool not validated": no critical curve between the 78 a/b images (both μ < 0), as in
  Bergamini+23 (`vet78_cats.json`).
- **Test 1b, UNCOVER v2.0 maps:** "explained": predicted from a+b, the 78.1 / 78.2 c images miss their catalogued c
  by 1.455″ / 1.293″ and sit 0.07″ / 0.17″ from the predicted 78.3c (`vet78_uncover2.json`). D-034 addendum n.
- **Data:** CATS deflection maps and UNCOVER maps cached in the session and deleted after use. Cloud TLS:
  `archive.stsci.edu` still needs the certifi bundle (`SSL_CERT_FILE`).
- **Handoff:** stage 2c closed with no open flag. Next on Abell 2744: none required by this line; TASKS "Now" next item.

## 2026-10-23: Abell 2744 UNCOVER-reference stage 2c: C2 passes in F277W and F356W; frozen flags 4.2 (the vetted 4.2c) and 78.3c (unvetted)
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN_2c.md`, frozen with `outcome_2c` (unit-tested)
  before any long-wavelength flux or pixel was read. Stage-2b rules per band on the committed stage-2b frame;
  `to_cat_super` takes a band; the stage-2b loop moved unchanged into `_reference_run`.
- **Result** (`RESULT.md` § Stage 2c, `summary.json` `stage2c`): gate C2 passes in both bands (arc-referenced 11 / 13
  and 14 / 16). Flags: 4.2 (15.8 σ / 12.5 σ) and 78.3c (F356W 13.2 σ; F277W 9.4 σ, ambiguous). 4.2 is D-036's
  vetted 4.2c; its sibling control 4.1c is also `absent` in all three bands. 78.3c is unvetted: the controls 78.1c and
  78.2c, which use the same arc reference, are recovered. Contact sheet looked at (`sheet_2c.png`).
- **Data:** DR3 SUPER re-streamed (sha256 matches); F277W / F356W SCI read by range stream into memory; nothing kept.
- **Handoff:** PR #480 stays a draft (trial T2: unvetted hits stay on the claim PR). Next: `/vet-candidate` on 78.3c
  (model dependence first: Bergamini+23 reproduces 700.1 at no z, so start with whether the CATS v4.1 maps predict 78.3c from 78.3a; then μ under ±30 % member / group changes; then the single-image identity of 78.3a).

## 2026-10-23: Abell 2744 UNCOVER-reference stage 2b: gate C2 passes (arc-referenced 11 / 13), no flag; 4.2 and 78.3 ambiguous just under 10 σ
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN_2b.md`, frozen with `to_cat_super` and
  `to_njy_per_pixel` (unit-tested) before the run. One GO 2561 tile (`o001_t003`) covers all images (footprint check),
  so no multi-tile extension. Small reuse hooks: `m0417_extra.run_field(bt_hook=)`, `m1423_canucsref` `pix=`.
- **Result** (`RESULT.md` § Stage 2b): gate C2 with shared pairs passes (30 / 34; arc 11 / 13); no flag. Without the
  local-noise rule 3.2, 4.2, 78.3 would be absent; with it 3.2 is undetectable_local, 4.2 (9.7 σ) and 78.3 (8.7 σ)
  ambiguous. Contact sheet looked at: 3.2 / 4.2 in BCG / ICL light; 78.3 in a clean field, circle empty except a
  faint edge knot. Without the containing-source rule C2 fails (7 / 13).
- **Data:** DR3 SUPER catalogue re-streamed (sha256 matches) and deleted; F200W SCI read once by range stream
  (≈ 430 MB, memory only; reason in the plan).
- **Handoff:** next is a frozen second-band or bCG-subtracted check of 78.3 and 4.2 under the same rules.

## 2026-10-23: Abell 2744 UNCOVER-reference stage 2a: DR3 SUPER reference pinned; its `theta_J2000` is SEP's convention (radians, ccw from +x), not the README's
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN_2a.md`, frozen with its rule functions
  (`a2744_uncoverref.theta_sample`, `segment_angle`, `theta_check`, unit-tested) before the run.
- **Inputs pinned** (SOURCES.md): SUPER catalogue, segmap and README by sha256; streamed to the session scratchpad and
  deleted after the run (cloud disk rule).
- **Result** (`summary.json` `stage2a_theta_convention`, RESULT.md § Stage 2a): of 2,188 rows passing rule 1, the 500
  largest with segments ≥ 50 px: H_a (SEP) median residual 2.7°, 98.4 % within 20° → adopted; H_b (README) 46.6°,
  23.2 % → fails; post hoc, clockwise from +x also fails (43.4°). Grid north-up at 0.040″. Contact sheet of six
segments looked at (image not stored; ids in RESULT): H_a follows the axes.
- **Handoff:** next is the frozen stage 2b (predicted / control tables with the WLS source; the field spans several
  GO 2561 tiles, so `m0417_extra.run_field`'s single-tile footprint must be extended or run per tile; gate C2 with the
  shared-pair rule; local noise from GO 2561 cutouts, check the pipeline pixel scale against `m1423_canucsref.PIX`).

## 2026-10-23: Abell 2744 UNCOVER-reference stage 1b: gate K with the WLS source passes (rms 0.835″, 172 / 172 within 3″; deviation after stage 1)
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN_1b.md`, frozen before the run, labelled a deviation
  chosen after stage 1's failure; rule 1 committed as the tested function `a2744_uncoverref.gate_k_wls` first.
- **Result** (`RESULT.md` § Stage 1b, `summary.json` `stage1b_gate_K_wls`): only the family source changed (mean →
  WLS, D-041). Gate K passes: rms 0.835″ (≤ 1.0″), 100 % within 3″ (≥ 80 %); no family with fewer predicted images, so
  stage 1's single-image families (34.1, 80.1, 74) come back. 31 families have one more predicted image than
  catalogued: inputs of stage 2, not read here. Own-constraint validation only (D-034 addendum k).
- **Handoff:** next is a frozen stage 2 with the WLS source: pin the UNCOVER DR3 SUPER catalogue (83.7 MB) by sha256,
  freeze its column mapping, predicted / control tables, gate C2 with the shared-pair rule (addendum i). The bCG
  mosaic has no byte ranges (1.84 GB gzip), so the noise rule needs catalogue errors or a stated download reason.

## 2026-10-23: Abell 2744 UNCOVER-reference extra-image test, stage 1: the UNCOVER v2.0 maps fail gate K (rms 4.90″); route stopped with this estimator
- **Plan:** `results/lens_consistency/abell2744_uncoverref/PLAN.md`, frozen before the run (the prior own-list rms
  0.84″ of D-041 was disclosed there). Script `scripts/a2744_uncoverref.py`, tests `tests/test_a2744_uncoverref.py`.
- **Result** (`RESULT.md`, `summary.json`): gate K on the 172 spectroscopic images: rms 4.90″ (≤ 1.0″), 94.2 % within
  3″ (≥ 80 %) → fails; no extra-image stage with this model.
- **Post hoc:** families 34.1, 80.1 and 74 get one predicted image (offsets 19–32″); median offset 0.66″; rms 0.93″
  over the images within 3″. Consistent with the mean back-traced source (vs D-041's WLS source) falling outside the
  caustic; not tested.
- **Reference:** UNCOVER DR3 SUPER catalogue (83.7 MB; F200W flux, error, ellipse columns), segmentation map and the
  bCG-subtracted F200W mosaic (1.84 GB gzip, no byte ranges) are reachable; not pinned.
- **Handoff:** next is a new frozen gate K, either with the WLS source (a deviation chosen after this failure, like
  BUFFALO K2) or with Bergamini+23 on its spectroscopic list.

## 2026-10-23: W2 J2244−0550 HST test: this lenstronomy two-point-source + Sérsic implementation fails validation in both bands (v2 and, after review fixes, v3); target not measured
- **Plan:** `results/w2_j2244_hst/PLAN.md`, frozen before the runs it governs: v1 before any control run, v2
  (development settings and T) before validation, v3 (implementation fixes from the review) before any rerun.
- **Data:**
  - target: GO 17455 F160W `if8a5k030` and GO 17308 F814W `jf56c1010` (S3 byte-range cutouts);
  - star libraries from programme fields.
- **Tool:** lenstronomy 1.14.2 PSO → PSF iteration → PSO, with a photutils ePSF, in an isolated environment.
- **v3 validation** (`gate.json`; T F160W 27202.9, F814W 10930.8 from development star pairs):
  - F814W: 2 / 6 close known lenses detected (≥ 80 % needed); 0 / 6 star-pair false detections.
  - F160W: only 2 positives fall in the 0.7–1.8″ geometry (3 needed), 1 detected; 0 / 6 false detections.
  - Injections: F814W recovers r_eff 0.2–0.5″ Sérsic light only at 20 mag; F160W recovers none at 19–23 mag. The
    fitted Sérsic flux is 2.0–3.9 × the injected flux at the brightest injection, so it is not a galaxy measurement.
- **Failed approach:** real-star pairs at the target's Gaia brightness give Δχ² up to 13601.5 (F160W) and 6468.4
  (F814W). 4 of 8 fitted F814W lenses at 0.93–1.60″ fall below 6468.4. Consistent with the D-060 failure mode.
- **Before / after:** the v2 run (`*_v2run*`) had two implementation errors (PSF error term zero; F814W saturation cut
  at 674 s instead of 337 s). It also failed both bands, with the same two F814W lenses detected.
- **Deviations:**
  - traffic ≈ 28.5 GB estimated against a 3 GB budget (fsspec 5 MB read-ahead; four F814W library builds; fixed to
    64 kB);
  - Sérsic flux-unit fix after the v2 runs (before / after kept);
  - a worker restart (v2 validation rerun identically);
  - F814W star G range and pair separations differ from the plan text (RESULT §9).
## 2026-10-23: MACS0416 D115b σ(8515) scan with every source fitted: finished (555 / 555); gates G1–G3 pass; the flag image vanishes first at σ × 0.75 at Δχ² +12.3 > 6, so D115b stays `inconclusive`
- **Result** (`results/lens_consistency/macs0416_canucsref/sigma_scan/result.json`, frozen rule `verdict`; `model_prediction`):
  111 families matched one-to-one at every f (none lost). Δχ² vs f 1.00 (χ²_all 244.58): +5.96 (f 0.85), +0.70 (0.80),
  +12.28 (0.75), +15.85 (0.70). Flag image present at f ≥ 0.80, absent at 0.75 / 0.70; f* = 0.75; Δχ²(f*) > 6
  (ASSUMPTION) → `inconclusive` (H1 of the plan). Largest contributions at f*: D70 +2.81, D69 +2.71, D72b +2.46, D15
  +1.72, D115a +1.50.
- **Post hoc (not used by the rule):** the f 0.80 dip is D24 alone (2.276 at f 0.80 vs ≈ 10.5 at every other f, the
  start-point gap noted below); without D24 the Δχ² rises monotonically (+5.93 / +8.88 / +12.23 / +15.79), so the
  start-point limit does not change f* or the verdict.
- **06:10Z run:** 479 → 555 (D73 f 0.70 to D99); model files pre-fetched via the MAST download API (sha256 verified);
  first new row ≈ 10 min after start, then 76 tasks in ≈ 41 min.
- **Handoff:** per the plan, the only next step for D115b is a Lenstool re-fit with 8515's σ (and the rest of the
  model) free, on the owner machine. MACS0416's CANUCS-reference flag list holds one `inconclusive` row.
- **/code-review on the final diff (08:14Z run):** fixed without changing any stored number (`result.json` recomputed
  from `fits.jsonl`: scan, gates and verdict identical): `verdict` now returns `gates_failed` when a gate fails (the
  plan's "a failure stops the interpretation"); results are written as each task finishes (`as_completed`), and a
  cut-off last `fits.jsonl` line is dropped on resume; `OMP_NUM_THREADS` is set before numpy loads; G3 and the G1 flag
  condition are tested. **Recorded, not changed:** (1) the plan names 90.5 km/s for f 0.75; the run used 0.75 × 120.6
  formatted as 90.4 km/s (90.45 rounded down), the same f. (2) G2 compares the one-to-one χ² with `validate`'s
  nearest-match χ², so it is not true by construction where validate's matches are shared; it passed for all 111
  families here. (3) The per-family fit can be start-point-limited (D24, gap ≈ 8 > 6); without D24 the verdict is
  unchanged (post hoc above). A multi-start amendment would be a new frozen plan, the owner's call.

### Earlier runs of this scan (2026-10-22 to 2026-10-23 05:42Z)
- **Plan** (`results/lens_consistency/macs0416_canucsref/sigma_scan/PLAN.md`, frozen and pushed before any run):
  σ = f × 120.6 km/s, f ∈ {1.00, 0.85, 0.80, 0.75, 0.70}, every family's source fitted (not only D115a / D115b,
  whose post hoc +10.6 of the #458 Δχ² +12.6 sat in unrefitted families); rule as a tested function (`verdict`).
- **Amendment before any run (cost):** one 0.1″ image solve takes 1.5 s, so the plan as written is ≈ 90 CPU-h (not
  stored); the search now runs on the 0.25″ grid, final χ² on 0.1″; gate G3 added (f = 1 reproduces #458).
- **Progress:** 14 / 555 (f, family) tasks in `sigma_scan/fits.jsonl` (11:14Z run added 8). D115a fitted χ² 0.919 /
  1.744 / 2.069 / 2.415 / 2.765 at f 1.00 / 0.85 / 0.80 / 0.75 / 0.70; D115b 0.386 / 0.465 / 0.490 / 0.515 / 0.538,
  flag image present at f ≥ 0.80, absent at 0.75 and 0.70 (nearest predicted image 0.90″ / 7.08″); D115a / D115b
  matched one-to-one at every f. Gates G1 and G3 reproduce `../d115_refit` for both families (G2 needs all f = 1
  tasks). D34 (f 1.00–0.75): 0.678 / 0.596 / 0.578 / 0.564. No Δχ², no verdict yet (needs every family).
- **14:19Z run:** 28 / 555 (added D34 f 0.70, D70, D69, D15 f 1.00–0.80). Fitted χ² at f 1.00 → 0.75: D70 4.366 →
  7.171, D69 4.766 → 7.475; D15 2.696 / 3.628 / 4.006 at f 1.00 / 0.85 / 0.80; all matched one-to-one. Partial sums
  only; no Δχ², no verdict (needs every family). archive.stsci.edu reset every connection again; the three pinned
  CANUCS model files were fetched through `mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/...` (sha256 verified).
- **15:15Z run:** 38 / 555 (added D15 f 0.75 / 0.70, D72b, D74 f 1.00–0.80). Fitted χ² D15 4.415 / 4.837 at f 0.75 /
  0.70; D72b 7.128 → 10.121 (f 1.00 → 0.70); D74 1.016 / 0.107 / 0.046 at f 1.00 / 0.85 / 0.80 (2 observed, 3 predicted
  images). Partial sums only; no Δχ², no verdict. Setup took 18 min of the 34-min run; model files via the MAST download
  API again (sha256 verified).
- **16:16Z run:** 68 / 555 (added D74 f 0.75 / 0.70, D7, D72a, C1, C2, C3, D10 f 1.00–0.80). Fitted χ² at
  f 1.00 → 0.70: D7 1.118 → 2.125, D72a 5.178 → 5.796, C1 1.439 → 1.498, C2 0.318 → 0.331, C3 0.312 → 0.385; D74 0.088 /
  0.218 at f 0.75 / 0.70; D10 1.114 / 1.124 / 1.127 at f 1.00 / 0.85 / 0.80; all matched one-to-one. Partial sums only;
  no Δχ², no verdict. Setup took ≈ 10 min with the three model files pre-fetched through the MAST download API (sha256
  verified) before the script started; then 30 tasks in ≈ 21 min (≈ 1.4 per minute on 4 workers; not stored).
- **17:09Z run:** 79 / 555 (added D10 f 0.75 / 0.70, D100, D106 f 1.00–0.75). Fitted χ² D10 1.130 / 1.134 at f 0.75 /
  0.70; D100 5.968 → 5.729 and D106 0.114 → 0.126 (f 1.00 → 0.75); all matched one-to-one (3 observed, 3 predicted).
  Partial sums only; no Δχ², no verdict. Model files pre-fetched via the MAST download API (sha256 verified), but the
  first task finished only ≈ 20 min after start, so 11 tasks in ≈ 31 min.
- **18:12Z run:** 98 / 555 (added D106 f 0.70, D109, D11, D12a, D12b f 1.00–0.80). Fitted χ² at f 1.00 → 0.70: D109
  0.041 → 0.042, D11 0.394 → 0.267, D12a 2.084 → 2.097; D106 0.129 at f 0.70; D12b 2.150 / 2.156 / 2.158 at f 1.00 /
  0.85 / 0.80. Partial sums only; no Δχ², no verdict. Model files pre-fetched via the MAST download API (sha256
  verified); first task finished ≈ 17 min after start, then 19 tasks in ≈ 15 min (not stored).
- **19:11Z run:** 109 / 555 (added D12b f 0.75 / 0.70, D13, D14a f 1.00–0.75). Fitted χ² D12b 2.160 / 2.162 at f
  0.75 / 0.70; D13 0.767 → 0.699 (f 1.00 → 0.70); D14a 0.761 / 0.812 / 0.827 / 0.842 at f 1.00 / 0.85 / 0.80 / 0.75; all
  matched one-to-one. Partial sums only; no Δχ², no verdict. Model files pre-fetched via the MAST download API (sha256
  verified); first task finished ≈ 18 min after start, then 11 tasks in ≈ 13 min (not stored).
- **21:10Z run:** 169 / 555 (added D14a f 0.70, D14b, D16, D17, D18, D19, D1a–D1f, D2 f 1.00–0.75). Fitted χ² at f
  1.00 → 0.70: D14b 0.188 → 0.182, D16 6.369 → 6.291, D17 1.189 → 1.155, D18 0.756 → 0.783, D19 0.047 → 0.065, D1a–D1f
  each ≤ 0.145 and within 0.005; D2 11.659 → 11.877 (f 0.75); all matched one-to-one. Partial sums only; no Δχ², no
  verdict. **Setup speed-up (no output change):** every worker re-ran `validate`'s image-plane solve for all families
  (≈ 1.75 min, measured) for each (f, grid) it touched, though a task uses only its own family's residuals; the solve now
  runs per family inside the task. `chi2_validate_source` is bit-identical to the stored rows for 6 families at f = 1
  (not stored). First task 5.6 min after start (was 17–20 min), then ≈ 2.4 tasks per minute on 4 workers (was 1.3–1.4);
  ≈ 386 tasks (≈ 2.7 h of 4-core fitting) remain.
- **22:27Z run:** 187 / 555 (added D2 f 0.70, D20, D21, D22a, D22b f 1.00 / 0.85). Fitted χ² at f 1.00 → 0.70: D20
  3.613 → 3.677 (3 observed, 4 predicted), D21 0.164 → 0.211, D22a 1.871 → 1.867; D2 11.913 at f 0.70; D22b 1.949 /
  1.950 at f 1.00 / 0.85; all matched one-to-one. Partial sums only; no Δχ², no verdict. Model files pre-fetched via
  the MAST download API (sha256 verified). Setup (single-process `setup(1.0)` plus the workers' first grids) took
  ≈ 14 min before the first new row, then 18 tasks in ≈ 11 min (not stored); ≈ 10 min of the run were also lost to a
  wait loop whose `pgrep -f` matched itself. ≈ 368 tasks remain.
- **23:10Z run:** 257 / 555 (added D22b f 0.80–0.70, D23–D26, D28, D29, D3, D30, D31a–D31e, D31f f 1.00 / 0.85).
  Fitted χ² at f 1.00 → 0.70: D23 0.840 → 0.868, D26 2.249 → 2.292, D28 13.067 → 13.116, D31a 1.139 → 1.108; the
  rest ≤ 0.95 and within 0.03. **Fit-reliability clue (post hoc, not a rule):** D24's fit stays at the validate source
  (χ² 10.454–10.517) at f 1.00 / 0.85 / 0.75 / 0.70 but finds a source 0.06″ away at f 0.80 with χ² 2.276 and 4
  predicted images for 3 observed (`fits.jsonl`). A gap of ≈ 8 in one family exceeds the Δχ² 6 threshold, so the
  frozen per-family fit may be start-point-limited; the verdict should be read with that in mind (owner's call
  whether to amend, e.g. multi-start for every family, before reading Δχ²). **Setup:** `main()` now takes the family
  list from an analytic back-trace (1.3 s, same order as the stored rows, not stored) instead of a single-process
  0.1″ grid build; first new row ≈ 7 min after start (was ≈ 14), then 70 tasks in ≈ 30 min. ≈ 298 tasks remain.
- **00:10Z run (2026-10-23):** 283 / 555 (added D31f f 0.80–0.70, D32, D33, D35, D36, D37 f 1.00–0.80). Fitted χ² at
  f 1.00 → 0.70: D32 5.684 → 5.587, D33 1.729 → 1.762 (6 observed, 7 predicted), D35 3.274 → 3.328, D36 1.112 → 1.110
  (2 observed, 3 predicted); D31f 0.536 / 0.535 / 0.535 at f 0.80 / 0.75 / 0.70; D37 1.261 / 1.259 / 1.259 at f 1.00 /
  0.85 / 0.80. D35's fit moves χ² from the validate source's 5.474 to 3.274 at f 1.00 (a smaller start-point gap than
  D24's, same direction at every f). Partial sums only; no Δχ², no verdict. Model files pre-fetched via the MAST
  download API (sha256 verified); 26 tasks in ≈ 22 min including setup (not stored). ≈ 272 tasks remain.
- **01:09Z run:** 337 / 555 (added D37 f 0.75 / 0.70, D38–D46, D4, D47 f 1.00 / 0.85). Fitted χ² at f 1.00 → 0.70:
  D38 1.254 → 0.994, D39 4.000 → 3.977, D4 1.889 → 1.948, D40 1.235 → 1.241 (2 observed, 3 predicted), D41 1.849 →
  1.986, D42 6.958 → 6.879, D43 3.290 → 3.320, D44 0.258 → 0.456, D45 1.982 → 1.990 (2 observed, 3 predicted), D46
  7.656 → 7.446; D37 1.259 / 1.260 at f 0.75 / 0.70; D47 0.279 / 0.281 at f 1.00 / 0.85. D38's fit moves χ² from the
  validate source's 2.405 to 1.254 at f 1.00 (a start-point gap of 1.15, smaller than D24's). Partial sums only; no
  Δχ², no verdict. Model files pre-fetched via the MAST download API (sha256 verified); 54 tasks in ≈ 33 min
  including setup (not stored). ≈ 218 tasks remain.
- **02:10Z run:** 365 / 555 (added D47 f 0.80–0.70, D49a, D49b, D5, D50, D52a). Fitted χ² at f 1.00 → 0.70: D49a
  3.008 → 2.891, D49b 2.937 → 2.810, D5 2.958 → 2.980, D50 1.118 → 1.260, D52a 5.405 → 5.277 (3 observed, 6 predicted);
  D47 0.282 / 0.282 / 0.283 at f 0.80 / 0.75 / 0.70; all matched one-to-one. Start-point gaps (fit vs validate source,
  f 1.00): D5 1.36, D52a 2.07, both smaller than D24's ≈ 8. Partial sums only; no Δχ², no verdict. Model files
  pre-fetched via the MAST download API (sha256 verified); first new row ≈ 11 min after start, then 28 tasks in ≈ 21 min
  (not stored). ≈ 190 tasks remain.
- **03:10Z run:** 397 / 555 (added D52b, D52c, D53, D54, D55a, D55b, D57 f 1.00 / 0.85). Fitted χ² at f 1.00 → 0.70:
  D52b 5.639 → 5.505, D52c 5.046 → 4.911 (both 3 observed, 6 predicted), D53 0.478 → 0.372, D54 0.393 → 1.026, D55a
  4.729 → 4.728, D55b 5.035 → 5.030; D57 4.154 / 4.063 at f 1.00 / 0.85 (2 observed, 3 predicted). Start-point gaps (fit
  vs validate source, f 1.00): D52b 2.06, D52c 1.99, both smaller than D24's ≈ 8. Partial sums only; no Δχ², no
  verdict. Model files pre-fetched via the MAST download API (sha256 verified); first new row ≈ 10 min after start,
  then 32 tasks in ≈ 20 min (not stored). ≈ 158 tasks remain.
- **04:10Z run:** 429 / 555 (added D57 f 0.80–0.70, D62a, D62b, D63, D64a, D64b, D65 f 1.00–0.75). Fitted χ² at
  f 1.00 → 0.70: D62a 0.485 → 0.493, D62b 2.905 → 2.985, D63 7.939 → 7.752, D64a 1.170 → 1.167, D64b 1.184 → 1.181;
  D57 4.036 / 4.010 / 3.987 at f 0.80 / 0.75 / 0.70; D65 1.006 → 1.008 (f 1.00 → 0.75). D57 and D62a: 2 observed, 3
  predicted. Start-point gap (fit vs validate source, f 1.00): D62b 2.50, smaller than D24's ≈ 8. Partial sums only;
  no Δχ², no verdict. Model files pre-fetched via the MAST download API (sha256 verified); first new row ≈ 9 min
  after start, then 32 tasks in ≈ 19 min (not stored). ≈ 126 tasks remain.
- **05:12Z run:** 479 / 555 (added D65 f 0.70, D66, D67, D68, D6a–D6e, D71, D73 f 1.00–0.75). Fitted χ² at
  f 1.00 → 0.70: D66 1.100 → 1.089, D67 1.529 → 1.637, D68 3.293 → 3.617, D6a 0.541 → 0.993, D6b 0.550 → 0.906, D6c
  0.907 → 1.156, D6d 1.445 → 1.687, D6e 2.282 → 2.608, D71 1.249 → 1.197; D65 1.009 at f 0.70; D73 4.878 → 4.662 (f 1.00
  → 0.75). D66, D67 and D73: 2 observed, 3 predicted. Start-point gaps (fit vs validate source, f 1.00): D73 3.89,
  D68 1.38, both smaller than D24's ≈ 8. Partial sums only; no Δχ², no verdict. Model files pre-fetched via the MAST
  download API (sha256 verified); first new row ≈ 7 min after start, then 50 tasks in ≈ 27 min (not stored). ≈ 76
  tasks remain.
- **Cost (measured 11:14Z run, 4 workers):** ≈ 14 min of grid/back-trace setup per container (grids are not kept
  between cloud sessions), then ≈ 2.3 min per task per worker, so ≈ 5 h of 4-core time remain (≈ 12+ hourly cloud
  runs, most of each spent on setup).
- **Environment:** archive.stsci.edu now chains to emSign Root CA - G1, absent from the session proxy CA bundle
  (`CERTIFICATE_VERIFY_FAILED` in urllib and curl). Workaround with verification on: `cat /root/.ccr/ca-bundle.crt
  "$(python -c 'import certifi; print(certifi.where())')" > ca.pem; export SSL_CERT_FILE=ca.pem`.
- **Handoff:** resume with `python scripts/m0416_d115_sigma_scan.py` (skips finished tasks); better on the owner
  machine (setup paid once). Alternatively freeze a reduced family set before reading more results.
## 2026-10-23: Gate C2 shared-pair counting frozen as a rule for the next field (D-034 addendum i); no flag read
- **Code:** `m0417_arcref.merge_shared_pairs` (moved from `a370_c2_posthoc.py`) and `gate_c2_shared`: arc-referenced
  controls of different systems sharing one (reference, counterpart) pair count once; merged class by precedence absent
  > recovered / confused > ambiguous > other (the #469 version took the first member's class when none was absent, so
  an untestable member could hide a testable one; no stored table has such a group).
- **Check:** `scripts/a370_c2_posthoc.py` now calls the frozen function; `posthoc.json` is byte-identical (Abell 370
  arc 19 / 25 → 19 / 23; MACS0416 58 / 59 → 49 / 50; MACS0417, MACS1149, MACS1423 unchanged). Tests cover precedence,
  non-arc rows and same-system pairs.
- **Not done:** no new field run; Abell 370's flags stay unread (owner's call, #469). The five CANUCS-reference
  fields are all used, so the next field needs another reference catalogue (e.g. UNCOVER photometry with Abell 2744;
  not checked yet) and its own frozen plan with gate K first.

## 2026-10-23: W2 DESI pairs evidence audit: J2351+1343 is misidentified; of the other 12 rejected pairs 2 have stronger ordinary explanations, 3 are disputed, 7 stay open; J2244−0550 (likely lens in its source paper) has public HST imaging with no published use found; the DESI classifier line stops
- **Plan:** `results/w2_desi_pairs/evidence/PLAN.md`. Metadata and literature only: no spectrum read, and #472's
  statistic, T and verdict unchanged.
- **Outputs** (`EVIDENCE.md`, `evidence.json` from `scripts/w2_desi_evidence.py`):
  - identity: DESI zpix, Gaia DR3 and LS DR10 matches;
  - literature, with the quoted basis of each class;
  - archives: MAST, ESO and KOA metadata for 3 open pairs.
- **Identity:**
  - J2351+1343's DESI pair is not the SQLS pair. The SQLS system is QUASAR+STAR per SLED, and the companion has no
    DESI row; DESI's second fibre is on a faint third source.
  - 6 pairs are closer than the 1.5″ fibres (0.82–1.31″).
- **Labels:**
  - J2244−0550 is in Lemon et al. §4.2 "Likely Lensed Quasars" but has table class UQP (NIQ in arXiv v1). 13 of the
    17 §4.2 systems are UQP in VizieR and therefore "rejected" in D-064.
  - Jing et al. class it QPC from the same DESI spectra: a chromatic flux ratio "suggesting two distinct sources",
    from overlapping fibres. It is disputed.
  - The "binary" labels of J0740 and J1035 (Hennawi, low-S/N spectra) and of J1511 and J1552 (SQLS, similar Subaru
    spectra) rest on not seeing a lens galaxy.
  - J1035 is an LQC in Jing et al. (same DESI data); J0740 is a "lensing candidate" in Ji et al., citing Lemon et al.
    2018.
  - J0130's DESI-based analysis (Chen et al.) keeps lensing open.
  - For J0728 the published evidence favours a binary (strongly different NOT spectra).
- **Public data not yet used** (RESULT §4):
  - J2244−0550: HST F814W (GO 17308) and F160W / F475W / F625W (GO 17455), PUBLIC in MAST; Keck OSIRIS Kp and LRIS
    (KOA, access not tried). No published result was found.
  - J1511+3357: none found.
  - J1202+0703: Keck LRIS spectra only.
- **Corrections:**
  - #472 wording: D ≤ T is "no difference above threshold"; 9 / 9 is a pass count, not a same-source accuracy;
    J2351 is noted.
  - Without the two disputed Hennawi controls the gate still fails (1 / 5).
  - D-064 addendum: UQP mapping, non-detection-based binaries.
- **Failed approach / stop:** the DESI spectral-classifier line stops. The same DESI pairs are already classified by
  Jing et al. (all 13) and Chen et al. (J0130), so a new statistic on them adds no observation.

## 2026-10-23: W2 DESI pairs: spectra of both components exist for 13 rejected lensed-quasar pairs, but the frozen spectral test flags only 1 of 7 catalogued binaries (gate needs ≥ 70 %); no pair classified
- **Route choice** (`results/w2_desi_pairs/PLAN.md` §0; 23:47–00:08 UTC) between three options:
  - W2 HST lens-light refit: rejected, most targets are STRIDES quads with modelled lens galaxies;
  - Sunrise n0153 new epoch: rejected, no public epoch after VENUS 2025-07, and its open question (AGN flare vs SN)
    is ordinary-transient vetting;
  - DESI DR1 spectra of both images: chosen.
- **Data:** DESI DR1 (Data Lab TAP, SPARCL; anonymous) has QSO spectra of both components for 13 rejected pairs
  (incl. J0130+0725, J0728+2607), 9 lenses and 7 Hennawi binaries (θ ≤ 10″).
- **Result** (`gate.json`, `controls_sheet.png`): the frozen per-pixel profile χ²_ν test (free scale, T = 3).
  - 9 / 9 lenses with D ≤ T, i.e. no difference above threshold (8 of them at ≤ 2″, where fibre crosstalk may help;
    not an accuracy for "one source", wording corrected by the 2026-10-23 evidence audit); 1 / 7 binaries "two
    spectra", against ≥ 70 % required.
  - The gate fails, so 11 of the 13 rejected pairs were not retrieved or read.
  - The other 2 share their DESI TARGETIDs with Hennawi controls and were read only in that role, with D ≤ T.
- **Failed approach:** a mean per-pixel χ² of broad-line profiles flagged 1 of 7 catalogued binaries (catalogued
  |dV| 10–350 km/s).
  - Post hoc (not used): profile Δv is 0–86 km/s for the 9 lenses and 170–579 km/s for 6 of 7 binaries.
  - DESI pipeline Δz does not separate them: one lens has −0.0054.
- **Next:** only a new pre-registered statistic with fresh controls; D-064 addendum.

## 2026-10-22: W3 ZTF × ATLAS dip check, post-review G2 check: one common-mode exposure, two undetermined rows in exposures whose comparison stars scatter > 5 σ both ways; no variability supported by independent exposures; check line closed
- **Plan:** `results/w3_ztf/atlas_dips/PLAN.md` §3. A post-review supplementary check, not blind. #470's selection,
  checks and deviation record are kept.
- **Selection:** with PLAN §2's wording G2 totals 12 (rank 3, above G4), so it is the group that should have been
  checked.
- **Coverage:** G2's 3 simulated mis-decisions are 3 raw rows of 2 stars in 3 exposures on one night.
- **Result** (`check_g2.json`, with a per-star per-exposure table):
  - `…0694o`: common low shift (class 2).
  - `…0749o`, `…0722o`: undetermined under the rule. Their comparison stars are mostly > 5 σ high, so the night
    looks photometrically unstable (clue, not proven).
  - No individual variability is supported by independent exposures.
- **Status:** all 4 groups are now checked (RESULT §8). No reliable evidence of real variability among these 8 low
  rows, and no source worth follow-up from them. Line closed; #462 unchanged.

## 2026-10-22: W3 ZTF × ATLAS dip check (post hoc, #462): 7 of the 8 simulated mis-decisions trace to 8 low rows in 6 exposures (the 8th to a normal row); the largest is one exposure with all 10 stored area-4991 stars 32–34 % low (clue, not proven); no reliable evidence of real variability in the 3 checked groups
- **Plan** (`results/w3_ztf/atlas_dips/PLAN.md`): stored tables only. Selection and check rules were committed before
  any comparison flux was read. 0 MB downloaded. #462's verdict is unchanged; its wording was narrowed (27 / 63 is a
  best-case bound under the fixed method; 0 / 79 is with ATLAS on 17 stars).
- **De-duplication** (`dedupe.json`): 9 trigger rows on 7 stars from 7 exposures, none reused; one row is normal (the
  model itself was intermediate). Reading checks all pass.
- **Checks** (`check.json`, 3 of 4 groups):
  - G1: in one exposure, all 10 stored stars are low (3 mis-decisions; exposure-level clue).
  - G4: one night with several stars low (night-level clue).
  - G3: a single exposure of a development star (rel 0.21). 8 of 9 other stars are normal in it (one is high, rel
    1.84), and its exposures 5–30 min later are normal. Undetermined; the exposure image needs an ATLAS account.
  - G2: not checked. A selection-count deviation found at review would have checked it instead of G4; checking it is
    the owner's call.
- **Result:** no confirmed reading error. In the 3 checked groups, no variability is supported by independent
  observations and no source is worth follow-up. Archived; no further gap filling, threshold change or same-kind
  photometry attempt.

## 2026-10-22: Abell 370 gate C2 failure, post hoc diagnosis: 3 of the 6 absent arc-referenced controls are one CANUCS segment pair counted three times
- **Plan** (`results/lens_consistency/abell370_buffalo_extra/posthoc_c2/PLAN.md`, committed first); everything is post
  hoc and the frozen outcome of #468 stands (C2 fails, no flag read). Table diagnosis only; no image looked at.
- **Result** (`posthoc_c2/posthoc.json`, `RESULT.md`): `gate_c2` reproduces the frozen counts on all five
  CANUCS-reference fields. BUFFALO systems 2, 102 and 202 share reference 2101809 and counterpart 2101806 (ratios
  0.135–0.173); 3.1, 15.3, 42.2 are three unrelated pairs. Counting a shared pair once: Abell 370 19 / 23 = 0.826
  (would pass at 0.80, by one control); MACS0416 49 / 50; the other three fields unchanged (MACS1423 still 2 / 4).
- **Handoff:** proposal, not applied: freeze "one control per shared (reference, counterpart) pair" before the next
  field on this route. Reading Abell 370's flags under a post hoc pass is the owner's call.
## 2026-10-22: Abell 370 BUFFALO model A extra-image test: gate K passes (rms 0.910″); gate C2 fails on arc-referenced controls (19 / 25 = 0.76); no flag read
- **Plan** (`results/lens_consistency/abell370_buffalo_extra/PLAN.md`, frozen and pushed first): stages of
  `../macs0416_canucsref/PLAN.md` with `abell370-buffalo-a-maps`, the BUFFALO gold list and CANUCS DR1 `a370` files
  (sha256 pinned before the run). `m0416_canucsref.stage3` now takes `field` / `frame`.
- **Result** (`RESULT.md`, `summary.json`): gate K 104 images, rms 0.910″, 99.0 % within 3″. Gate C2 all 35 / 42, arc
  referenced 19 / 25 → fails; no flag read. Pipeline gate C (reported) 26 / 27.
- **Environment:** archive.stsci.edu reset every connection from the cloud session; the MAST download API
  (`mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/...`) served the same bytes (sha256 verified). CANUCS DR1 names
  Abell 370 `a370`, not `abell370`.
- **Handoff:** the CANUCS-reference route now passes C2 on MACS1149 and MACS0416 and fails on MACS1423 and Abell 370.
  Next: the owner's call whether to diagnose the arc-referenced control failures (7 absent controls, all "sources too
  faint", post hoc) or move the extra-image route to another cluster.
## 2026-10-22: S1 CHIME `bounded_map`: an interrupt inside `submit()` lost a running worker and left its file; fixed
- **Cause:** `test_bounded_map_cleans_the_head_future_on_interrupt_while_waiting` failed once on #462's CI (py3.11,
  leftover `f0.h5`). The SIGINT can be handled while the main thread is still in `ex.submit()`, inside
  `Thread.start()` after the worker started but before `ThreadPoolExecutor` records the thread. `shutdown(wait=True)`
  then does not join that worker, the cleanup ran before it registered its result, and its file stayed. A real Ctrl-C
  there does the same, so this was a gap in `bounded_map`, not only a test race.
- **Fix** (`scripts/s1_chime.py`): workers count their own running calls; on any exception no new call starts and the
  cleanup waits for that count to reach zero, so it does not depend on the executor's thread list.
- **Tests:** a new deterministic test raises the interrupt at that point (fails on the old code, passes now); the
  signal test is kept, only its comment changed.
- **Repeats (all not stored):** the signal scenario left a file in 6 / 600 runs idle and 163 / 600 with 8 CPU-bound
  processes on 4 cores before the fix, 0 / 600 in both after; `tests/test_s1_chime.py` passed 50 / 50 runs idle and
  50 / 50 loaded on py3.11, 20 / 20 on py3.12.

## 2026-10-22: Abell 370 BUFFALO model A maps: gate L passes; K1 (Lagattuta+2019) fails, rms 7.70″; K2 (model's own gold list, deviation) passes, rms 0.910″
- **Plan** (`results/lens_consistency/abell370_buffalo/PLAN.md`): pinned `main` deflection + κ maps; gate L (κ loading)
  and gate K1 on Lagattuta+2019 gold z_spec images were frozen first. After K1 failed, the model's own released gold list
  was found on MAST (issue #465 had missed it) and gate K2 was frozen on it before any K2 evaluation (labelled deviation).
- **Result** (`summary.json`): gate L 3.4e-5. K1: 102 images, rms 7.70″, 92.2 % within 3″ → fails. K2: 104 images,
  rms 0.910″ (published 0.90″), 99.0 % within 3″ → passes; 28.1 at 3.36″ is the only image outside 3″ (not vetted).
- **Post hoc:** K1's rms is carried by 21.1 / 21.2 (≈ 53″; cause not decided) and three single-image families (no prediction); 0.91″
  without the 8 dropped images.
- **Failed approach:** selecting K1 images by per-image class left single-image families; select by family next time.
- **Handoff:** Abell 370 has a map model validated on its own constraints (D-034 addendum h). Next: pin the CANUCS
  DR1 Abell 370 catalogue and mosaic and run the extra-image stages on the BUFFALO gold systems.
## 2026-10-22: W3 ZTF × ATLAS paired injections on the 40 calibration stars: not completed (17 / 40 stars by the deadline); fails regardless of the missing stars (6 / 63 restored, best case 27 / 63; 0 / 79 fade passes; 4 recovered W3 lost)
- **Plan:** `results/w3_ztf/atlas40/PLAN.md`. Method, denominators and bounds were committed before any ATLAS flux;
  review fixes came before any outcome. 4 #461 stars are development data. Feasibility trial, not validation.
- **Acquisition:**
  - Shared Data Lab token; ≤ 2 tasks in flight; 19 submitted, none resubmitted, 0 HTTP 429 on submission.
  - The queue ran one task at a time: 17 done, 2 unfinished at 11:49 (deleted unused), 21 not submitted.
  - 6.96 MB downloaded. Compact tables were kept in `phot/` and the raw files deleted.
- **Measurements:** 88.7–97.0 % of rows pass the FAQ cuts. Error scale k is 1.48–8.68 (median 2.19) over 108
  (filter, unit) groups. 2 rows reach 9999 (excluded by rule).
- **Result** (`result.json`; simulated injections):
  - A = v24 for every event.
  - B restores 6 / 63 (6 / 42 on the 17 stars with data) and loses 4 recovered W3 to "slow". It moves 4 insufficient
    W3 to "slow" and 3 fades from insufficient to slow.
  - Fade passes 0 / 79.
  - Quoted σ and keeping 9999 rows: identical for every event. Without the development stars: 5 / 50.
- **Post hoc diagnostic** (`diag_<npix>.json`):
  - The restorations come from added ATLAS baseline epochs.
  - 7 of the 8 W3 → "slow" moves come from single observed ATLAS dips (rel 0.21–0.68, 5.7–43 σ) where the injected
    model is at baseline. These are not vetted.
- **Failed approach:** ATLAS as added edge points for the bounds rule (D-104 addendum). No validation, no retry.
- **Handoff:** the tested options (ZTF g edge points, the g + r joint worth check, ATLAS edge points) did not meet the
  requirement on this sample under this criterion (scope narrowed in #470). The next step is the owner's call.

## 2026-10-22: Abell 370 CANUCS DR1 reference route: gate K fails (rms 2.34″); no prediction read; line stopped
- **Plan** (`results/lens_consistency/abell370_canucsref/PLAN.md`, frozen and pushed first): gate K of
  `m0417_images` on the 115 images of the pinned `abell370-canucs` model (z fixed, ASSUMPTION); stop on a fail.
- **Result** (`RESULT.md`, `summary.json`): rms 2.34″ > 1.0″, 95.7 % within 3″ → fails, as expected from D-044
  (2.32″, source-plane fit). No counter-image prediction, CANUCS flux or pixel was read; no flag.
- **Post hoc, not used:** five images (7.1 at 18.1″, 5.3, 3a.2, 14a.3, 5.2) carry the rms; 0.60″ without them.
- **Handoff:** the CANUCS-reference route now covers MACS1149, MACS0416 (D115b inconclusive, #463 in flight),
  MACS0417 and MACS1423 (C2 fails). Abell 370 reopens only with an image-plane-fitted model (D-034 addendum g): BUFFALO Niemiec+2023 model A
  (Lenstool image-plane, rms 0.90″) has maps and an input.par on MAST (`RESULT.md`); pin it and run gate K next.

## 2026-10-22: W3 ZTF × ATLAS forced photometry (4 stars): shared Data Lab token works; ATLAS has good visits in 11 / 19 decisive windows of the ZTF r / g common-gap sides
- **Plan** (`results/w3_ztf/atlas/PLAN.md`): the selection was fixed before any query (`selection.json`): 2 stars per
  area with the most #460 joint-insufficient W3 sides, 19 gaps in all. Reduced mode (total flux). The FAQ quality cuts,
  per-gap counts in the common gap and the decisive window, and the token kept in memory only.
- **Access:**
  - Documentation: NOIRLab's ANTARES notebook allows the Astro Data Lab token (shared queue).
  - Queries: 4 / 4 accepted (HTTP 201, no 429); 2.5–10 min each; our tasks deleted after download.
- **Data** (`analysis.json`): 91–94 % of 970–2,105 rows per star pass. Baselines are c 14.68–15.36 and o 14.45–14.67
  AB. Quoted errors are 0.5–0.8 %, robust scatter 1.0–2.3 %.
- **Coverage:**
  - 11 / 19 gap sides decisive, 2 gap only, 6 none (17 distinct gaps; the 6 empty sides are 5 gaps).
  - The empty ones are solar-conjunction seasons (RA ≈ 11°, February–May) that ATLAS also misses.
  - All 6 gaps of the two 2344 stars are decisive.
  - Outliers are recorded, not vetted.
- **Not measured:** whether ATLAS changes the simulated-event decisions. That needs a paired injection with a ZTF
  replay, which the brief excluded.
- **Also:** #460's "64 / 64 truly dim" reworded as injected-model dims (simulated-injection measurements), not real
  events.
- **Handoff:** a 40-star ATLAS run plus a paired injection (ZTF replay, about 1.25 GB) is the owner's decision. Search
  scale needs a personal ATLAS account, not the shared queue. D-104 addendum.

## 2026-10-22: MACS0416 CANUCS DR1 reference extra-image test: gates K and C2 pass; flag D115b vetted inconclusive (Δχ² +12.6 to remove it)
- **Plan** (`results/lens_consistency/macs0416_canucsref/PLAN.md`, frozen and pushed first): the MACS1149 rules
  (CANUCS DR1 reference, local-noise and containing-source rules) on MACS0416 with the pinned `macs0416-canucs`
  Lenstool model (deviation: a parameter-file model, not DR1 maps) and its 303 images as fixed-z constraints.
  Abell 370 was skipped: its CANUCS model is a source-plane fit (image-plane rms 2.32″, D-044).
- **Result** (`RESULT.md`, `summary.json`): gate K rms 0.512″ (303 / 303); gate C2 160 / 172, arc 58 / 59, passes;
  one flag, D115b (|μ| 26.6, F / F_pred ≤ 0.049), next to BCG-subtraction residuals by a cluster galaxy (cutout looked
  at). Not vetted.
- **Vetting** (`docs/candidates/macs0416-canucsref-D115b.md`, 06:20Z run): `inconclusive`. Member 8515 (z_spec
  0.3907, σ 120.6 km/s) makes the extra D115a / D115b images; at σ × 0.7 they vanish and a 0.1″ solve keeps the
  catalogued images matched (≤ 0.59″), but 0.25″ `validate` then loses D115a's match (χ² 330.8 → 5261); not isolated.
- **Vetting follow-up** (07:20Z run, frozen `d115_refit/PLAN.md`): on the 0.1″ grid the break remains (χ² 5262 / 5261
  at z 0.396 / 0.3907), so grid and plane z are ruled out. With the D115 sources fitted to the image plane, σ 84.4
  keeps every D115 image matched (≤ 0.58″) and removes the flagged image, but costs Δχ² +12.6 > 6 (ASSUMPTION):
  still `inconclusive` (post hoc, +10.6 from other families not refitted).
- **Failed approach:** `validate`'s mean back-traced source is not a fitted source; near a galaxy-scale caustic it can
  drop images that a fitted source keeps (D115a: family χ² 4924.8 → 2.77).
- **Handoff:** next, a Lenstool re-fit with 8515's σ free (owner machine) or a σ × 0.75–0.85 scan with every source
  fitted; then Abell 370 (gate K first; expected to fail).
## 2026-10-22: W3 ZTF g + r jointly bounding the event: real but small gain; 7 / 63 restored (oracle 16 / 63); stopped at the worth check
- **Plan** (`results/w3_ztf/joint/PLAN.md`): one candidate, defined in §1 before the run.
  - It extends A's r run through contiguous dim epochs of either band (a deep non-detection counts as an upper limit;
    shallow, missing and flagged epochs are unknown) and stops at the first other detection.
  - Bounds then uses both bands.
  - Stop if the ideal (noise-free) restoration is < 0.50, if the gain comes only from the span, or if extensions are
    not real.
- **Result** (`RESULT.md`, `decision.json`). The v24 and #459 outcomes were reproduced for every event.
  - On the 88 undecided W3 sides, joint decides 14 fast, against #459's 5. Of the 9 new: 2 from the bracket only,
    3 from the span only, 1 from either, 3 need both.
  - 64 / 64 extending g epochs are dim in the injected model (simulated-injection measurements, not real dimmings). Joint makes no W3 side slow and 1 of 18 fade sides fast.
  - **7 / 63 events restored** (noise-free replay and observed alike); a generous post hoc oracle gives 16 / 63. Stop.
    No rule frozen, no development comparison, no validation, no second method.
- **Failed approach:** the g dims sit next to the r edge (median 1.97 d), and both bands share the gap after it. The
  bracket shrinks to 0.97 and the span grows to 1.06 (medians).
- **Handoff:** W3 ZTF edge information is exhausted for these stars. `joint_extent`, `edge_bounds_joint` and the
  `edges` argument are tested but not adopted.

## 2026-10-22: W3 ZTF alternative data for the 40 ASAS-SN-plan stars: ZTF g restores 3 / 63 insufficient W3 events; not continued
- **Plan** (`results/w3_ztf/altdata/PLAN.md`): selection rule committed before the inventory output was read (the
  queries had started at 05:30:34, the commit was at 05:32:14, `cost.json`; labelled deviation); trial, criteria and `edge_bounds_alt` (tested) frozen
  before any flux. Owner brief: 2 h, ≤ 2 GB, ≤ 3 sources compared, ≤ 1 tested. After review, `edge_bounds` calls
  `edge_bounds_alt` (one implementation; the trial rerun gave identical events).
- **Inventory** (`inventory.json`): W3 sides covered in the window, out of 88 bounds-insufficient sides:
  - ZTF g 36 (19 / 63 events fully);
  - NEOWISE-R 3;
  - TESS 0 (no sector overlaps; 21″ pixels).
  - Gaia DR3 and PS1 end before the windows; ATLAS needs an account; ASAS-SN excluded by the brief.
- **Trial** (`RESULT.md`, `result.json`): A (ZTF r only) is the stored v24 outcome, replayed exactly; B adds the g
  detections as edge points.
  - W3: 3 of 63 insufficient events restored (0.048 < 0.50); no W3 recovery lost.
  - Fades: 0 / 79 pass in both A and B; 2 of 12 insufficient fades become slow.
  - Success false. The coverage ceiling (19 / 63 = 0.30) is also below 0.50.
  - Post hoc: 59 of the 66 g epochs in the W3 windows fall inside the injected event.
- **Failed approach:** another band of the same survey sees the same gap mostly while the event is still in progress.
  Under bounds (run from r alone) those epochs cannot bound the edge.
- **Handoff:** the route is stopped. Reopen with a nightly-cadence source reachable without an account, or an owner
  rule letting other-band dim points extend the run (new plan and validation). The ASAS-SN plan stays paused.
  D-104 addendum.

## 2026-10-22: MACS1149 third-field gate: the CANUCS DR1 reference passes C2 with a containing-source rule; no flag
- **Plan** (`results/lens_consistency/macs1149_canucsref/PLAN.md`, frozen with the rule function and tests): CANUCS v1
  MACS1149 maps (new `macs1149-canucs-maps`), Sharon gold list, the MACS1423 rules plus a containing-source rule
  (`m0417_arcref.compared_sources`).
- **Result** (`RESULT.md`, `summary.json`): gate K passes (rms 0.990″, 22 / 23); gate C2 passes (15 / 15, arc 5 / 5);
  targets 3 recovered, 1 confused, 2 inconsistent_reference, 0 flags. The rule changed no MACS1149 class. Post hoc
  (`posthoc_contain.json`): MACS1423 3.2 is recovered, but C2 still fails (arc 3 / 4); on MACS0417, C2 goes to 38 / 40
  and one family-10 `missing` flag becomes `confused`. D-034 addendum f.
- **Handoff:** next are Abell 370 and MACS0416 with this reference + rule. Each needs a gold image list and a check for
  CANUCS v1 maps. In the cloud, archive.stsci.edu needs the certifi (Mozilla) CA bundle (`curl --cacert`, `SSL_CERT_FILE`).

## 2026-10-22: MACS1423 extra-image test with CANUCS DR1 reference: gate C2 fails on arc controls; no flag read
- **Plan** (`results/lens_consistency/macs1423_canucsref/PLAN.md`, frozen first): the MACS0417 CANUCS-reference rules
  on MACS1423 plus a local-noise rule (F_pred ≥ 5 σ_loc; absent ≥ 10 σ_loc). `m0417_arcref.run` now takes `field`,
  `frame` and `offset`.
- **Result** (`RESULT.md`, `summary.json`): C2 all 9 / 11 passes, arc-referenced 2 / 4 fails (3.2, 4.3 `absent`).
  The local-noise rule changed no class. Targets: system 1 `missing` |μ| 17.3 `absent` (not read), `candidate`
  `recovered`. Post hoc (`posthoc.json`, sheet looked at): 3.2's arc centroid 1.02″ away holds 1.31× F_pred; 4.3's
  reference is the central image by the BCG; the system-1 prediction is a model copy of the unreproduced 1.3–1.5
  (rms 1.59″) on empty sky. D-034 addendum e.
- **Handoff:** the CANUCS DR1 reference is not validated beyond MACS0417. Further CANUCS fields need a frozen
  counterpart rule (accept the containing source) gated on a third field (Abell 370 or MACS1149). MACS1423
  extra-image work is done.

## 2026-10-22: MACS0417 family 10 colour test: CANUCS 1115938 matches 10.1 / 10.2; family 10 closed as ordinary
- **Plan** (`results/lens_consistency/macs0417_f10_colour/PLAN.md`; plan, script and tested rules pushed first): pair χ²
  on CANUCS DR1 0.3″ colour fluxes (8 JWST bands, 5 % floor, flux ratio free), gate on other Jauzac+19 families.
- **Result** (`RESULT.md`, `summary.json`): gate passes 8 / 9; 1115938 consistent with 10.1 (χ² 2.80 / 7) and 10.2
  (3.98 / 7): "H1 not excluded". Post hoc (`posthoc.json`): 7.5 % of 2,033 similar-flux sources also pass; fitted
  flux ratios 4.69 / 2.78 vs CANUCS-map |μ| ratios 4.35 / 2.78 at z 2.025. The #453 `candidate` flag reads as a source
  redshift effect (z ≈ 2.0 vs photo-z 1.72–1.88). No candidate. D-034 addendum d.
- **Handoff:** MACS0417 extra-image work is done unless a family-10 z_spec appears. Next: the CANUCS DR1 reference on
  MACS1423 and the other CANUCS fields, with a local-noise `undetectable` rule frozen first.
## 2026-10-22: MACS0417 family 10 z-scan in the CANUCS maps: the third image lands on CANUCS 1115938 only above its photo-z (outcome A′)
- **Plan** (`results/lens_consistency/macs0417_f10_zscan/PLAN.md`, frozen and pushed first; rules as tested functions):
  z 1.00–4.00 (step 0.025), source from 10.1 / 10.2, one-to-one assignment of 10.1, 10.2 and 1115938 within 1.0″.
- **Result** (`RESULT.md`, `summary.json`): known case passes at z 2.15 (0.159″ / 0.285″); all three land at z
  1.975–2.100 (closest 0.464″ at 2.025); inside 1115938's z160–z840 1.72–1.88 the offset is 1.96–3.95″. Frozen outcome
  A′: the `candidate` flag of #453 is explained by redshift only at a z the photometry disfavours; undetermined, no
  candidate, `/vet-candidate` not run. D-034 addendum c.
- **Handoff:** next for MACS0417, a frozen colour test of 1115938 against 10.1 / 10.2 (separates wrong z from an
  unrelated z ≈ 1.8 galaxy); otherwise the CANUCS DR1 reference on MACS1423 with a local-noise rule frozen first.
## 2026-10-22: MACS0417 extra-image test with CANUCS DR1 reference fluxes: gate C2 passes; two family-10 flags, both with post hoc ordinary readings
- **Plan** (`results/lens_consistency/macs0417_canucsref/PLAN.md`, frozen first): the `../macs0417_arcref` rules
  unchanged, the JWST pipeline catalogue replaced by the CANUCS DR1 photometry catalogue (BCG-subtracted detection,
  deblended; F200W Kron totals).
- **Result** (`RESULT.md`, `summary.json`): gate C2 passes, 37 / 40 (arc-referenced 10 / 10). Two family-10 predictions
  are frozen flags (`absent`). Post hoc (`posthoc.json`, contact sheet looked at): the |μ| 4.85 image lies on the BCG
  where the predicted total is 0.73× the local 0.3″ aperture scatter (untestable there); the |μ| 2.85 image has CANUCS
  1115938 1.49″ away at 1.07× the predicted flux with photo-z 1.81, matching 10.1 / 10.2 (outside the 1.0″ radius;
  family 10 has no z_spec, map-fitted z 2.15). No candidate; `/vet-candidate` not run. D-034 addendum b.
- **Handoff:** next for MACS0417, a family-10 z-scan in the CANUCS maps (does the third image land on 1115938?);
  then the CANUCS DR1 reference on the other CANUCS fields, gate C2 per field, with a local-noise `undetectable`
  rule frozen beforehand.
## 2026-10-22: X4 handoff gets the cogwheel minimal failing case and an inquiry draft (not posted); ASAS-SN entry blocked by the environment
- **X4:** `results/x4/handoff/cogwheel_aligned_case.json` holds the parameters, both call sequences and the stored
  outputs of the one failing point from #451, plus the confirmed and unconfirmed scope (folding, time grid,
  amplitude). The handoff review found our own comparison ill-conditioned at that point (d_L 0.0093 Mpc, h×
  near zero edge-on), so whether the waveforms differ there is open. `EXPERT_QUERY_DRAFT.md` is addressed to the cogwheel issue tracker, with the LALSuite service desk as
  backup. It is for the owner's review only; nothing was posted. No new computation. The X4 search, P, R1 and S2
  stay paused.
- **ASAS-SN:** one entry check (`results/w3_ztf/asassn/entry_check_2026-10-22.json`). The official client is plain
  HTTP on port 9006, this session's proxy is HTTPS only, and a direct connect timed out after 60 s. Blocked by the
  environment; upstream status not observed. No shim, so the trial was not run and the work stopped.

## 2026-10-22: MACS0417 arc-aware reference from pipeline segment totals fails its control gate; extra-image test stays untested
- **Plan** (`results/lens_consistency/macs0417_arcref/PLAN.md`, frozen first): reference = isophotal segment total of
  the catalogued sibling over Σ|μ|; leave-one-out gate C2 on the catalogued images, overall and arc-referenced.
- **Result** (`RESULT.md`, `summary.json`): C2 fails, 10 / 27 (arc-referenced 6 / 12) against ≥ 0.8, so no prediction
  is read; 0 flags. Post hoc (looked at): single segments (3σ semi-major 9.2–65.1″) hold several lensed knots or an
  image with other light. Rejected as a reference route in cluster cores (D-034 addendum).
- **Handoff:** MACS0417 extra images wait for CANUCS v2 deblended catalogues or an arc-aperture sum on
  member-subtracted images. Next lensing step otherwise from TASKS Supporting as before.
## 2026-10-22: X4 cogwheel exact score: definitions map, but one exactly aligned point fails the waveform check (decision B); no search
- **Definition check (read in source):** cogwheel's exact `lnlike_fft` has no internal maximisation. With one
  detector, its maximum over time, ψ, distance and sky is ½ρ² FF² with continuous time. This matches our FF when:
  multibanding is off on both sides, ASD drift is 1, relative binning is not used, the window is ±2 s, and the spin
  cap 0.99 is a likelihood constraint.
- **Frozen fixed points** (`results/x4/cog_exact/checks.json`): 36 points (2 truths, 2 S1k solutions, 24 seeded
  box points, 8 near-boundary points). All pass: F1 1.8e-15, F2 7.3e-13, F3 |ΔFF| 1.1e-12. All optima lie inside
  IASPrior's cube.
- **Review re-check (post hoc,** `review_recheck.json`**):**
  - the cap constraint needed a tolerance (it rejected |χ| = 0.99 by rounding);
  - prior-transform path 4.1e-12;
  - our pad-64 grid loss up to 3.2e-6;
  - q = 15, |χ| = 0.99 passes;
  - **one exactly aligned point (cos tilts +1 / −1, |χ| 0.99, inclination π/2, φ_ref π) fails: F2 = 2, F3 up
    to 0.75**; the fold/unfold path is ill-conditioned at θ_jn = π/2.
- **Outcome:** decision B. No further trial; the integration line stays paused, and specialist question 4 is added
  to the X4 handoff.

## 2026-10-21: X4 cogwheel: interface consistency failed (F2, F3); C1/C2 runs were exploratory and stopped unfinished
- **Reading:** cogwheel 1.6.0 `refine_reference_waveform` runs SciPy DE on the relative-binning lnL over all 15
  IASPrior parameters (all 6 spin components, inclination, φ_ref); start from an aligned-spin (2,2) finder.
- **Fixed-point checks** (`results/x4/handoff/cogwheel_checks.json`): F1 parameter round trip passes (1.8e-15).
  F2 fails: cogwheel's waveform is lal XPHM without multibanding, ours multibands (fixed-parameter difference up to
  3.9e-5; not an ε). F3 fails: cogwheel's auto asd_drift (with drift 1: 2.3e-8 and 7.8e-5 at the two truths; the RB
  lnL is off by 3e-3 to 7e-3 even at its own reference, cause open).
- **Exploratory runs (outside the plan):** started by hand despite the failed gate; attempt 1 crashed (q_min 1/15 vs
  an aligned-spin start at q ≈ 17.9), attempt 2 (q_min 0.05, a deviation) was stopped unfinished after 7.7 min on
  the owner's instruction; no point saved, nothing re-scored (`cogwheel_runs.json`). No measured gain.
- **Gate:** `scripts/x4_cogwheel.py` now refuses to search unless F1–F3 pass (tested). X4 search layer stays paused;
  conditions for a valid next comparison in `docs/state/units/X4.md` § cogwheel round.

## 2026-10-21: MACS0417 published image list put on the JWST frame; extra-image test still untestable (arc references)
- **Plan** (`results/lens_consistency/macs0417_frame/PLAN.md`, frozen first): measure the Jauzac+19 list → JWST 1208
  F200W frame offset from the RELICS HST catalogue (gate F1), check that it moves the list onto its F200W peaks (F2),
  then re-run `m0417_extra.run_field` unchanged.
- **Result** (`RESULT.md`, `summary.json`): O = (+0.101″, −0.292″) ± 0.001″ from 471 matches (F1 passes); the 56
  shifted images sit a median 0.038″ from their peaks, against 0.300″ unshifted (F2 passes). Gate C now passes
  (12 / 12 testable controls), 0 flags, but the 6 predicted extra images (families 8, 9, 10, 17) are all
  `no_reference`: their references are thin arcs (contact sheet looked at). The test stays untested there.
- **Handoff:** next for MACS0417 is an arc-aware reference flux, frozen and checked on the 12 controls first, or the
  CANUCS v2 image catalogues. Next lensing step otherwise from TASKS Supporting as before.
## 2026-10-21: X4 handoff: PyCBC reproduces our fitting-factor statistic (3.1e-6); no equivalent 10-D precessing maximiser found in a bounded survey (decision C)
- **Reproduction package** (`results/x4/handoff/`): problem definition, C1 and C2 targets, truths and solutions;
  exact scores reproduce the stored ε.
- **Score layer:** PyCBC 2.11 agrees with our score to 3.1e-6 at 4 fixed points. It used
  `compute_max_snr_over_sky_loc_stat_no_phase`, its own matched filter, and its wrapper around the same
  lalsimulation build. The difference tracks time-lag resolution. Our statistic is numerically equivalent at
  these points (the same statistic as arXiv:1709.09181).
- **Search layer:** `pycbc_optimize_snr` is aligned-spin (4-D), simple-pe uses a reduced χ_p model, Bilby is a
  set of samplers, and ripple has no XPHM. No search test was run. Three questions for a specialist are recorded
  (`docs/state/units/X4.md` § Handoff results).

## 2026-10-21: X4 S1k: graded polish passes B2 (development) and C2, but fails the R1-like U injection C1 (ε 4.2e-3); R1 not polished
- **Diagnosis of the old polish:** its 150-evaluation restarts with a fixed simplex report "converged" on a zero
  gain. Vertices beyond the box or past 2π score as walls.
- **New polish (one frozen procedure):** SciPy Nelder–Mead at steps ×1, 0.1, 0.01, with angles wrapped and
  vertices mirrored inside the box, 10,000 evaluations.
- **Development (saved solutions):** B2 6.9e-4 → 7.5e-5. A same-start, same-budget control with fresh scale-1
  simplices reached 1.8e-5 and did at least as well on V7 and V10, so finer steps are not shown to help.
- **New validation:** C2 (near B2) passes, 9.2e-6. C1 (near R1) fails, 4.2e-3: the search and polishes ended at
  q 4.99 against 2.73, with the polish still gaining at its cap; cause not isolated. R1 not polished; tool/optimization undetermined (`docs/state/units/X4.md` § S1k).
- **Cost:** 2.3 CPU-h.

## 2026-10-21: Image-plane source fit: route validated on MACS1149; Abell S1063 stays map only
- **Plan** (`results/lens_consistency/imageplane_fit/PLAN.md`, frozen first): fit each system's source position in
  the image plane (Nelder–Mead, one-to-one pairing, `scripts/imageplane_fit.py`); gates V1 synthetic, V2 MACS1149,
  then the D-035 rules on S1063.
- **Result** (`RESULT.md`, `summary.json`): V1 10 / 10; V2 145 / 145 images at 0.657″ (quoted 0.63″). S1063 z_spec:
  all 36 images paired (the 18.5″ of the previous entry was the mean-source route), rms 0.978″ > 0.72″, systems
  0.633–1.460″, none ≤ 0.5″: frozen outcome map only (D-035 addendum b). The map now limits; cause not separated.
- **Handoff:** S1063 counter-image tests stay off until another public S1063 model with its own list or parameter
  file appears. Next lensing step from TASKS Supporting as before.

## 2026-10-21: Abell S1063 D-035 revisit: list stays gated off; its redshifts are not the cause
- **Environment fix:** `archive.stsci.edu` loads from cloud sessions with a CA bundle holding Mozilla's roots
  (certifi carries emSign Root CA - G1; verification on; sha256 pins match). This unblocks the CATS v4.1 files.
- **Result** (`results/lens_consistency/abells1063_d035/RESULT.md`, plan frozen first): with the Chan+2020 list, the
  rms is 18.5″ on the 12 z_spec systems and 11.7″ on all; no system passes the 0.5″ per-system rule. Frozen outcome: map
  only. Five z_spec systems (14 images) get a single predicted image from the mean traced source; the other seven have 0.80–1.83″.
- **Post hoc:** for the 33 one-to-one matched z_spec images (11 systems), CATS `arcs.txt` already carries the same z
  (within 0.005) and positions (median 0.061″), so missing redshifts do not explain their residuals (D-035 addendum).
- **Handoff:** next is a route check (image-plane source fit) on MACS1149 and S1063 before any S1063 `images` run.
- Also merged Dependabot #443 (ruff-pre-commit v0.17.0; format and lint clean on main). #442 touches
  `.github/workflows` (guarded) and waits for the owner.

## 2026-10-21: Abell S1063 multiple-image list ready for the D-035 revisit (Chan+2020, VizieR)
- **Correction of the 18:08Z entry:** a published list with MUSE redshifts is on VizieR, `J/ApJ/888/35` (Chan+2020;
  already in SOURCES.md since 2026-10-16). Written as `results/lens_consistency/abells1063_images/chan20_images.ecsv`
  by `scripts/s1063_imagelist.py`: 121 images, 42 systems, 12 with z_spec (36 images), the rest at Chan's model z
  (`summary.json`). Source defect: 27.1–27.3 repeat 26.1's coordinates in the VizieR table; the four rows are flagged
  `dup_position` (leave out until checked against the paper).
- **Still blocked here:** the CATS v4.1 maps (`archive.stsci.edu` TLS fails again at 19:15Z; MAST Download 404), so no
  `validate` / `images` reading. Next is that run in a local session (`RESULT.md` "Next").

## 2026-10-21: Abell S1063 image-list route queued; HFF CATS files unreachable from cloud sessions
- **Why:** D-035's revisit condition for Abell S1063 (fitted or spectroscopic system redshifts) may be met by the
  published MUSE redshifts; opening its image list would add the cluster with the `arcs` anti excess to the
  image-position and counter-image tests.
- **Failed approach / environment:** the pinned CATS v4.1 URLs (`lensmodel.HFF_CATS`) are on `archive.stsci.edu`,
  whose TLS chain ends at emSign Root CA - G1, which the cloud trust store lacks; `mast.stsci.edu` Download returns
  404 for `mast:HLSP/frontier/...`, and MAST `query_criteria(provenance_name="frontier")` returns nothing. The
  multiple-image tables (Caminha+2016, Karman+2017) were not found on VizieR by keyword search (`find_catalogs`, not stored).
- **Handoff:** route queued in TASKS (Supporting 1) for a local session. Other lines unchanged.

## 2026-10-21: MACS0417 / MACS1423 CANUCS extra predicted images: no flag; MACS0417 not testable by forced photometry
- **Plan** (`results/lens_consistency/macs0417_extra/PLAN.md`, frozen first): the D-029 route
  (`predict_counter_images` + `forced_check`, unchanged) on the published lists of `macs0417_images`, F200W 1208
  mosaics by S3 byte range; gate C = catalogued images recovered as forced targets ≥ 0.8.
- **Result** (`RESULT.md`, `summary.json`): MACS1423 gate C 11 / 11, its two non-catalogued system 1 predictions
  have flux (recovered / confused), system 2's extra image is the demagnified central one (μ 0.43, not tested):
  0 flags (2 predictions tested; no injections, so no limit). MACS0417 gate C fails (55 / 55 `no_reference`): no reading.
- **Post hoc** (`offsets_posthoc.json`): the MACS0417 references are thin extended arcs and the F200W peaks sit a
  median 0.30″ (dy −0.27″) from the Jauzac+19 positions (MACS1423: 0.06″); the 7 MACS0417 predictions were looked
  at (empty sky at |μ| 3–4, or beside a bright galaxy / the arc itself); none tested.
- **Failed approach / environment:** `archive.stsci.edu` fails TLS from cloud sessions (curl and urllib, with the
  proxy CA bundle too); the same HLSP files come from `mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/...`
  (sha256 as pinned), pre-placed in the `fetch_catalog` cache.
- **Handoff:** MACS0417 needs a measured list → JWST frame offset and an arc-aware reference (or CANUCS v2
  catalogues) before this test can read it. Other lines unchanged.

## 2026-10-21: SMACS 0723 arc_diff on the remaining arc boxes (ERO → VENUS): no candidate
- **Plan** (`results/transients/smacs_arcdiff_more/PLAN.md`, frozen first; addenda 1–3 before each follow-up):
  7 boxes of 24″ cover the 45 Mahler+22 ICLv2 images outside the system 5 box; pair 1 of `smacs_arcdiff`.
- **Validation:** SN Atalanta A/B recovered as morph passes in b2 (off-centre); injection recovery ≥ 0.50 at
  27.5 AB in both bands in all 7 boxes (28.0 AB in 5 of 7).
- **Result** (`RESULT.md`, `summary.json`): 155 hits, 2 rule hits (morph pass ≤ 2″ of an image). b1 h019
  (17.1): control-calibrated z_cal 2.08 / 1.09, undetermined; post hoc its ratio 1.043 equals the controls'
  1.042 (common flux scale). b2 h032 (0.09″ from 1.1): F444W z_cal 5.65 → registration step: a measured 0.02″
  offset moves its ratio 1.153 → 0.943 (z_cal −2.23), undetermined; counter-images 1.2 / 1.3 scatter ±7 %; the S map
  is a +/− pair across the arc. No candidate.
- **Failed approach:** aperture forced photometry on arc ridges is registration-dominated (≈ 10 × the controls'
  sensitivity); use S maps and morphology there, not aperture z.
- **Handoff:** the SMACS arc line is done for this pair; reopen with a new epoch pair. Other lines unchanged (X4,
  W3 ZTF inventory and the needs-human backlog wait on the owner; #374 on a green weekly run).

## 2026-10-21: S3 hybrid copies on SN Refsdal (D-072 revisit): no flag; sensitivity r95 0.21–1.69, not ~10⁻²
- **Plan** (`results/s3_hybrid/refsdal/PLAN.md`, frozen first): Kelly et al. 2023 HST difference-image fluxes
  (CDS J/ApJ/948/93, streamed), S1 as template, copy term at 30 ≤ |δ| ≤ 400 d in S2–S4 and SX, F125W and F160W.
- **Result** (`results/s3_hybrid/refsdal/RESULT.md`, `summary.json`): G1 (SX − S1 fitted 385 / 370 d vs 376.0 d)
  and G2 (r 0.2 → 0.213 ± 0.057) pass; 0 flagged lags; r95 0.21–1.69 per target–filter, so the slow SN light curve
  does not give the r ~ 10⁻² reach D-072 anticipated. Post hoc: single-band F125W excesses (S2 9.3σ, S3 6.7σ,
  S4 5.1σ) have no F160W counterpart and sit where the main-term χ²/dof is 2.1–3.85 (shape mismatch; not candidates).
- **Handoff:** S3 stays paused (D-072 addendum). Reopen only with a lensed transient with day-scale variability
  (lensed FRB, fast-rising SN) or a joint microlensing model.

## 2026-10-21: MACS1149 system 16: DJA NIRSpec v4.6 still has no grade for 16.2; not decided
- **Why:** the 2026-10-20 spec-z check read DJA v4.4 (2025-09); v4.5 (2026-02) and v4.6 (2026-09) exist. Plan frozen
  first (`results/lens_consistency/macs1149_s16_specz/dja_v46/PLAN.md`; grade 3 = spec-z, ASSUMPTION).
- **Result:** v4.6 (99,478 rows, streamed) carries the 16.2 PRISM row `1208_5114276` unchanged: no grade, `z_best` −1,
  automated `zline` 0.441 at S/N 1.3, EAZY 2.79; no row for 16.1 or CANUCS 5106117. Frozen outcome "not decided";
  D-037 unchanged.
- **CI fix:** `tests/test_x4_s1j.py` failed on every PR (and `main`) once `scripts/x4_s1j.py`'s frozen
  `DEADLINE_UTC` (2026-10-21 14:05Z) passed; an autouse fixture now sets a far-future deadline in the tests. The
  script is unchanged.
- **Handoff:** recheck only when a DJA table newer than v4.6 appears. Other lines unchanged (X4 next step and the
  needs-human backlog are the owner's).

## 2026-10-21: X4 S1j: the S1i U method fails a near-cap anti-aligned, q 9.35 injection (ε 6.9e-4); R1 not refined
- **Change:** an extended Nelder–Mead polish (≤ 10,000 evaluations / 20 min, unchanged convergence rule) and two
  new spin-bound U injections. The plan was frozen first (`docs/state/units/X4.md` § S1j).
- **Validation:**
  - B1 (truth |χ1| = 0.99) passes, ε 6.5e-5, via an interior solution;
  - B2 (|χ1| 0.975, anti-aligned like R1's U fits, q 9.35) fails, ε 6.9e-4 > 5e-4. The polish met its convergence
    rule, but the extended polish was by construction a replay. A post-hoc review check (not stored) points to the
    polish step scale; the cause is not isolated.
- **As frozen:** R1 seeds 31 and 32 were not refined; the 5.6e-4 seed gap stays unattributed;
  tool/optimization stays undetermined. 3.6 CPU-h.

## 2026-10-21: X4 S1i: dynesty nested sampling + the S1e polish finds better unlensed fits on R1 than DE (0.9146 / 0.9151 vs 0.9135); optimum still not established
- **Method:** dynesty 3.1.0 on the unchanged S1d score. The search distribution is ln L = −(ρ²/2)(1 − FF²) with
  ρ = 20, a monotone transform of FF; its evidence is not used. The S1e polish follows. About 120 lines of
  interface.
- **Validation:** U validation passes on V7 (ε 2.7e-4) and the new V10 (ε 4.5e-4).
- **R1:** two prior-only runs reach FF 0.914588 and 0.915149 after the polish (verified ≤ 1e-6). Nested sampling
  alone reached 0.9042 and 0.9032; seed 31's polish did not converge. Both are above the old best
  0.913511, but in a different region, and they disagree by 5.6e-4. R1 stays undetermined (`docs/state/units/X4.md`
  § S1i).
- **Cost:** 1.8 CPU-h per R1 run, 4–5× a DE U fit; 7.4 CPU-h in total.
- **P (not run):** it needs a validated interpolated lens factor (the exact one costs about 1 s per call), an
  estimated 12.5–20 CPU-h plus that check.

## 2026-10-21: W3 ZTF v26: both parent heads fail the fade control, H-sib skips four siblings; v22 inventory exhausted
- **Plan** (`results/w3_ztf/v26/PLAN.md`, frozen first): head-then-siblings queue on the two untested parents left
  in `v22/inventory.json` (703: 2812 / 2813; 719: 2876–2879); 463 and 1263 excluded under H-sib.
- **Result:** 2878 fade 117 / 1,000 and 2813 143 / 1,000, both also below 0.5 in injection cells; calibration fails,
  so 2876, 2879, 2877 and 2812 were not fetched (saves ≈ 2.5 GB). 0 groups searched; cumulative 41,283, no
  confirmed target event. Sibling agreement untested (one verdict per parent).
- **Cost:** ≈ 1.07 GB streamed, caches deleted, queue 3.4 min on 2 workers.
- **Handoff:** no qualifying v22 partition is left. The next W3 ZTF batch needs a new-area inventory; check the
  owner's v22 authorization (4 h, ≤ 6 GB, after #395) covers it before starting.

## 2026-10-21: X4 S1h: three extra seeds per ordinary model reproduce the common optima; R1's ordinary fits stay unreliable (tool/optimization undetermined; simulated)
- **Question (owner, interactive):** with seeds 24–26 per model and unchanged procedures (P: S1g, DE 1,000
  generations, 20 refinement rounds; U: S1f, DE 600 generations, restarts) and the original initialisation (best
  re-scored saved S1c solution), do the two best seeds agree within 2e-4? Plan frozen first (69e2e2a; coordinator
  plan `docs/plans/2026-10-21-x4-s1h-round.md`).
- **Fits (`s1h_r1.json`):** all 6 finished; every DE stopped by its tolerance, every refinement / restart converged.
  P 0.945882, 0.945884, 0.945884; U 0.892292, 0.892291, 0.892292.
- **Decision (`s1h_decision.json`):** pooled seeds 21–26: P best 0.947638 (S1g seed 21) vs 0.945884, gap 1.75e-3;
  U best 0.913511 (S1f seed 23) vs 0.892292, gap 0.0212; both > 2e-4. Five of six seeds share one optimum per model.
  Validation recomputed with the updated FF_case passes (P 6 / 6, U 4 / 4; effective ε limit 5e-4 for both models,
  the FF_case term 5.2e-3 / 8.6e-3 does not bind); best solutions verified; no
  counter-example. **Tool/optimization undetermined;** R1 undetermined. No grounds added for real data; no pilot;
  S2 not started. Not evidence for any special model, and not an exclusion of ordinary models.
- **S1g wording:** the V9 DE cap is a separate limitation; both fits passed the injection validation; no retroactive
  stage-cap rule; passing proves no global optimum.
- **Post-run code review (9f26cab):** 8 code fixes (ε-limit reporting, resume and deadline paths, row-status guard,
  duplicate checks, error counts, verified FF in the outcome); none of the fixed paths ran (one run, 6 / 6 finished).
  No fit re-run; decision recomputed from stored rows, outcome unchanged; previous file kept as
  `s1h_decision_v1.json`. Check of the fixes: archived rows of a resumed run no longer count as a seed's status
  (path not run; `s1h_decision.json` recomputed with no field changed).
- **Handoff:** the extra-seed route is closed. Needed instead: a search with a global-coverage diagnostic (e.g. nested
  sampling on the same score, injection-validated) or GW data-analysis advice on precessing fitting factors (all
  best fits sit at |χ| = 0.99). 2.6 CPU-h, 44 min wall on 4 cores; X4 has about 3.0 h left.
## 2026-10-21: W3 ZTF v25 complete: sibling prediction 6 / 6, H-sib becomes the queue rule; 2347 searched, 0 survivors
- **Carry-over of the frozen v25 queue** (`results/w3_ztf/v25/RESULT.md` "Carry-over run"). The objects tables and the
  2347 and 4990 samples were rebuilt and reproduced exactly; the driver was not changed.
- **Result:** 2347 fade 73 / 1,000 (predicted ≤ 10 %), and it passes calibration: 1,917 groups searched, 8 flagged
  runs in 4 groups, 0 survivors. 4990 fade 124 / 1,000 (predicted > 10 %), so it fails calibration. Tally 6 / 6 ≥ 5 / 6,
  so by the frozen outcome H-sib is usable as a queue rule. The six fade rates split by parent (586: 67–73;
  287 / 1247: 121–132). This tests queue ordering, not physics: shared fields, seasons and crowding are not separated.
- **Cumulative (v13 rule):** 41,283 groups, no confirmed target event. Cost: ≈ 1.8 GB streamed, caches deleted,
  queue 5.7 min on 2 workers.
- **Handoff:** next run builds a v26 queue from `v22/inventory.json` under H-sib (frozen plan first).

## 2026-10-21: W3 ZTF v25: the fade_diag sibling prediction holds in 4 / 4 decided areas (partial); 2346 passes and is searched, 0 survivors
- **Why:** routine search under its T1 share; the testable prediction of `results/w3_ztf/fade_diag/RESULT.md` (siblings
  of a fade-passing parent pass the fade control, siblings of failing parents do not). Plan frozen first
  (`results/w3_ztf/v25/PLAN.md`, edeb5d0); samples committed before any light curve.
- **Result (`results/w3_ztf/v25/RESULT.md`, `summary.json`):** fade passing / 1,000: 2346 72 and 2345 67 (parent 586,
  predicted ≤ 10 %); 1149 121 and 4988 132 (parents 287 / 1247, predicted > 10 %). 4 / 4 as predicted; 2347 and 4990
  not reached (time stop), so the frozen outcome (≥ 5 / 6) is still open. 2346 passes calibration: 2,009 groups
  searched, 0 survivors (cumulative v13: 39,366 groups, no confirmed target event). 2345 fails one injection cell
  (0.475 < 0.5); not retried.
- **Blocked route:** the paused W3 ZTF × ASAS-SN trial needs a CONNECT shim to reach Sky Patrol's plain-HTTP port;
  this session's permission policy refused starting it, so the service status was not probed. Re-probe from a
  session where the shim is allowed.
- **Cost:** ≈ 2.7 GB streamed, caches deleted; queue 19.5 min.
- **Handoff:** next run finishes 2347 and 4990 (rebuild their control caches first: RESULT "Carry-over"), then the
  tally decides whether queues are ordered by parent. Other lines unchanged: #409 and the other needs-human PRs wait on
  the owner, #374 on a green weekly run.

## 2026-10-21: X4 S1g: with only more budget the positive-lens search passes its injection checks; on R1 its seeds disagree, so R1 stays undetermined (simulated)
- **Question (owner, parallel round line A):** does one bounded budget top-up of the S1e P search (DE 400 → 1,000
  generations, refinement cap 10 → 20; nothing else changed) pass the frozen check, new controls included? Plan
  frozen first (`docs/state/units/X4.md`, S1g; afcdf9c).
- **Version check:** re-scores of S1c/S1e/S1f solutions and a DE replay on the rebuilt lens grid match bitwise
  (`s1g_version_check.json`); the development fits replay S1e's first 400 generations exactly.
- **Validation (`s1g_validate.json`):** 6 / 6 pass (ε ≤ 5e-4 and ≤ 0.1 (1 − FF_case)). V9 seed 11, S1e's failure: ε
  8.1e-6. New injections VA1 / VA2 (RNG seed 20261021, not used for tuning): 3.9e-6 / 2.8e-5. Both V9 DEs stopped at
  the 1,000-generation cap; their refinements converged and the frozen rule decides by ε (whether a stage cap should
  count as "undetermined" is recorded in X4.md as an owner reading, not applied).
- **R1 (`s1g_r1.json`):** P seeds 21–23 converge to FF 0.947638, 0.945876, 0.945883; every DE stopped on its tolerance and
  every refinement converged. The two best differ by 1.75e-3 > 2e-4. Best ordinary FF 0.9476 (ρ_req 9.4, intrinsic SNR
  48.6), verified; no counter-example. **Outcome 3, undetermined** (P and U search reliability). Not evidence for or
  against the negative-mass model; no pilot; S2 not started; no real data read.
- **Implementation bug:** SciPy dispatches the DE callback on the parameter name `intermediate_result`; the first
  launch crashed at generation 1 with no output; fixed and relaunched with the plan unchanged (890b9f3).
- **Post-run code review (7dada57, 898212e):** ten code fixes (thread limits before the numpy import, round trip
  enforced at a post hoc 1e-9, feasibility-branch order, accepted-state saving, run IDs, error rows, resume, `ran_all`
  guard). No fit re-run. Run-record checks and re-scores (`s1g_review_checks.json`): VA1 / VA2 round trips 0.0; all 9
  best fits re-score with |ΔFF| 0.0 under 1 and 4 threads; all 9 fits finished. Findings list:
  `docs/plans/2026-10-21-review-findings.md`.
- **Handoff:** the gap is a reliable optimum on R1 for P and U. Owner's call: more seeds of the validated procedures
  (about 1 h wall for 3 + 3 on 3–4 cores) or specialist advice. 6.8 CPU-h; about 3.1 h used; X4 has about 4.1 h left.

## 2026-10-21: W2 at HST resolution for the D-056 blended / too-close lensed quasars: method validation fails
- **Why:** owner authorization 2026-10-21 (parallel round line C); the D-060 revisit condition. Plan frozen first
  (`results/w2_hst_blend/PLAN.md`, 2a44d9b).
- **Selection (v2):** D-056 class rebuilt (same counts: quasar blended 242, too close 65); HST F814W coverage from one
  CAOM TAP query per filter (81 of 307). Depth is counted once per visit, an implementation fix after /code-review: v1
  summed overlapping MVM / SVM / pipeline products, over-counting 1.9–7× (v1 kept as `*_v1`). 7 targets (no catalogued
  lens z) and 10 same-programme controls.
- **Result (`RESULT.md`, `verdict.json`):**
  - [pre-registered] Control gate 9/10 = 0.9 (lower 95 % 0.61), passes (9/10 in v1 too).
  - [pre-registered] The one no-lens empirical-PSF negative control (SDSSJ0806+2006) gives S/N 13.0 ≥ 5σ through the
    Moffat chain (Moffat-made stamp −0.3).
  - [owner decision, after freezing] A negative control at threshold fails the method validation: target residuals are
    stored measurements, "not interpreted"; no candidate list.
- **Post hoc:** DESJ0405-3308 (chain output "not detected") has a published deflector, photometric z_d ∼ 0.3 (Gilman et
  al. 2020a, MNRAS 491, 6077, quoted in Nierenberg et al. 2023, arXiv:2309.10101 §3): the chain missed a known lens.
  Flux-scaled false-positive diagnostics are stored for controls only.
- **Failed approaches:** the Moffat N-image residual is not specific to lens light (PSF mismatch alone gives S/N 13);
  Gaia-star ePSFs need ≥ 3 stars and only 1 of 5 HAP fields (88″) had them; summing CAOM level-3 exposure times counts
  the same exposures several times.
- **New:** `scripts/w2_hst_blend.py`, `scripts/w2_hst_blend_chain.py`, `scripts/w2_hst_blend_run.py`,
  `tests/test_w2_hst_blend.py`. 2.28 GB downloaded (1.98 GB for the 2200-px PSF cutouts), all deleted.
- **Review round 2 (a1a4694):** explicit per-visit depth rule (selection identical); PSF rows reused only after an
  input check (all 5 pass; 3 v1 labels normalised to "not detected"); no number changed.
- **Handoff:** the gap is named and the line stopped. It needs a per-image PSF matched to the HAP-MVM drizzle (STScI
  ACS/WFC3 empirical PSF grids, photutils) or a lens-light + point-source model (lenstronomy); both are new
  dependencies. Success = no-lens negative controls < 5σ with controls ≥ 0.9.

## 2026-10-21: S1 burst twins on CHIME/FRB Catalog 2 (30 events): the S1 criteria do not carry over as frozen
- **Why:** owner authorization 2026-10-21 (parallel round line B; `docs/plans/2026-10-21-parallel-round.md`): the S1
  second half, a validation, not a search. Prior work issue #153 (route, format, 307-burst pilot) not redone; #167 and
  #169 not touched. Plan frozen first (`results/s1_chime/PLAN.md`).
- **Result (`results/s1_chime/RESULT.md`, `summary.json`):** 17 / 30 eligible; ρ\* 0.870; 0 / 133 different-source and
  0 / 3 same-repeater pairs pass. T1 fails: recovery 6.9 % at ratio 1 (G_cal), required ≥ 50 %. Tool not validated for
  CHIME; no limit. The one flag (FRB20221215H / FRB20200207A) fails χ² (p 2.6 × 10⁻⁸³): single-pulse look-alikes. Sheet
  looked at. Scope: this frozen method did not transfer to CHIME; that is not evidence that CHIME holds no same-signal
  replays (at 6.9 % recovery it could not have found them).
- **Post hoc (`posthoc.json`):** exact copies in Gaussian noise 70.5 %; in real host residuals 23.6 %; +1 ms scattering
  at 600 MHz 10.0 %. Fitburst misfit χ²/dof 1.0–135. In this sample, same-source ρ is not above different-source
  (median 0.411 vs 0.513).
- **Failed approaches:** unweighted or 1/(fcf σ)² channel means (a few channels dominate the noise); integer-lag χ² on
  ~1-bin pulses; fitburst models as noise-free templates. FRB20200314A has no calibration group; the Dec-2018 files
  are off the Jy scale by ~10³.
- **Deviation:** re-run after /code-review: `chi2_union` takes the best p among sub-bin δ with detected gains (v1 could
  discard a passing δ). Frozen chain unchanged (no pass changed in 4,680 injections or 136 real pairs); post hoc I3
  +3 passes (≤ 0.2 pp). v1 outputs kept as `results/s1_chime/*_v1.*`. Fetch now keeps ≤ 4 files in flight.
- **New:** `scripts/s1_chime.py`, `scripts/s1_chime_lib.py`, `tests/test_s1_chime.py`,
  `data/manifests/s1_chime_dynspec.ecsv`. 0.90 GB streamed and deleted.
- **Handoff:** S1-CHIME parked. Reopen only with real same-signal pairs to calibrate the χ² systematic, or an
  owner-approved scattering re-convolution in the twin model.
## 2026-10-21: MACS0417 and MACS1423 published images vs the pinned CANUCS v1 maps: gate fails on one central image each
- **Why:** TASKS "MACS0417, MACS1423 cluster pointings (need published image lists)"; two clusters without an
  image-position test. CANUCS v1 releases no image catalogue (readme: with v2), so the lists come from Jauzac+19
  (MACS0417, 56 images, MUSE spectroscopy for systems 1–3) and KALEIDOSCOPE (MACS1423, 17 images), transcribed from
  the arXiv LaTeX. Plan frozen first (`results/lens_consistency/macs0417_images/PLAN.md`; a loading check on the
  MACS0417 spectroscopic images preceded it and is stated there).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome "tool not validated": gate K (spectroscopic images, rms
  ≤ 1.0″ and ≥ 0.8 matched within 3″) fails for CANUCS on both (rms 1.12″ / 1.59″) and for RELICS v1 (9.29″). No
  reading, no flag. Post hoc: each CANUCS failure is one catalogued radial / central image by the BCG: MACS0417 1b.4
  (CANUCS predicts no central image for knot 1b; Jauzac+19 use it to fix the DM-to-BCG offset) and MACS1423 1.5
  (dropping it gives 0.37″; CANUCS's central image, μ 0.43, lies 2.56″ away). Without them 0.38″ / 0.37″; all
  non-spectroscopic images reproduced at fitted z. Central-image offsets are the usual core sensitivity; not candidates.
- RELICS v1 κ and |μ(z = 2)| from its deflection maps match the published maps (median rel. diff. ≤ 3 × 10⁻⁵): its
  K failure is the model, not loading.
- **Access:** archive.stsci.edu still sends an incomplete chain; maps fetched with curl and the AIA intermediate into
  the cache, sha256 verified (CANUCS 4 × ~87 MB, streamed into the session cache only; RELICS 4 × 4 MB). arXiv API
  returned 429 once; the e-print pages worked.
- **New:** `scripts/m0417_images.py`, `tests/test_m0417_images.py`.
- **Handoff:** optional next on this line: forced photometry at CANUCS `extra_predicted` positions (MACS0417 families
  8, 9, 10, 11, 17; MACS1423 system 2's central image); re-run with CANUCS v2 catalogues. Other lines unchanged: #409
  and the other needs-human PRs wait on the owner, #374 on a green weekly run.

## 2026-10-21: MACS0717 D-041 cross-model re-reading with the pinned Keeton / Sharon: gate fails at CATS-fitted z
- **Why:** #420 handoff (replace the scratch Step 6 cross-model readings in `docs/fields/macs0717.md`). Plan frozen first
  (`results/lens_consistency/macs0717_crossmodel/PLAN.md`; per-model known-case gate, frozen Step 6 record).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome "tool not validated": at the CATS `z_sys` Keeton reproduces
  72 / 132 catalogued images, Sharon 63 / 106 (gate 0.8). The pre-declared secondary gate on systems with an
  `arcs.txt` z passes (29 / 31, 24 / 25). Post hoc on those 10 systems: 34 rows, 14 flagged, 0 to vet; the scratch
  "CATS-only" verdicts there are reproduced. One disagreement: the near-critical 68 (−251.9) row has no pinned
  second-model image within 90″ (scratch: 1.3–3.3″); its Step 6 verdict (μ untestable) does not depend on it.
- CATS `images` re-run reproduces Step 4's forced classes exactly; deviation: one more `observed` row (41 vs 40). Its
  table is now tracked (`results/lens_consistency/macs0717-cats/`).
- **Access:** archive.stsci.edu still sends an incomplete chain, and the session bundle lacks the emSign root that the
  SOURCES.md note assumes; `curl --cacert` with the InCommon intermediate appended works (curl accepts the partial
  chain), Python urllib does not. Maps fetched with curl into the cache, sha256 verified.
- **New:** `scripts/m0717_crossmodel.py`, `tests/test_m0717_crossmodel.py`.
- **Handoff:** the MACS0717 lens-consistency line has no open row. Testing the 41 `z_m_limit` systems needs each
  second model's own source redshift (low value). Other lines unchanged: #409 and the other needs-human PRs wait on
  the owner, #374 on a green weekly run (next scheduled Monday).

## 2026-10-21: MACS0717 Sharon v4cor and Keeton v4 pinned: Keeton passes both gates; Sharon fails G2 as written (6.2 off the map)
- **Why:** TASKS "second models as pinned `MapLensModel` entries" (MACS0717); D-041's second models were scratch code.
  Plan frozen first (`results/lens_consistency/macs0717_models/PLAN.md`; known cases: Sharon readme Table 7, 26 images
  of 8 spectroscopic systems).
- **Result (`RESULT.md`, `summary.json`):** Keeton: G1 κ / μ 0.00002 / 0.00002, G2 rms 0.853″, 8 / 8 systems → pinned
  for use. Sharon: G1 0.00025 / 0.024; G2 fails as written, 6.2 is ~101″ west of the map centre (off the 200″ maps);
  post hoc on the 7 in-footprint systems rms 0.662″. CATS v4.1 on the same images: 2.77″. No lensing residual.
- **Access:** archive.stsci.edu again sent an incomplete TLS chain; maps fetched with curl and the SOURCES.md AIA
  bundle into the cache (8 × 64 MB, sha256 verified; 4 already pinned in SOURCES.md on 2026-10-08).
- **New:** `scripts/m0717_models.py`, `tests/test_m0717_models.py`; `MODELS` `macs0717-sharon`, `macs0717-keeton`.
- **Handoff:** next on this line, re-run the D-041 cross-model readings of the MACS0717 forced rows with the pinned
  models (replaces the scratch readings in `docs/fields/macs0717.md` Step 6). Other lines unchanged: #409 and the other
  needs-human PRs wait on the owner, #374 on a green weekly run.

## 2026-10-21: MACS1149 D-041 cross-model rule with the pinned Sharon v4cor: gate passes; D-037 tally unchanged
- **Why:** #417 handoff (use `macs1149-sharon` as the second model for the D-037 rows). Plan frozen first
  (`results/lens_consistency/macs1149_crossmodel/PLAN.md`).
- **Result (`RESULT.md`, `summary.json`):** gate 38 / 39 catalogued images reproduced (rule ≥ 0.8); 16 CATS extra rows:
  `no_flag` 15, `lensing_residual_input` 1. The flag is system 16's `absent` image at the CATS-fitted z 4.419, where
  Sharon reproduces only 16.2; at the adopted z 2.7 (pre-declared secondary) it is CATS-only. D-037's fitted-redshift
  rule explains it (post hoc reading: the frozen function omitted that rule). Not a candidate.
- The 11 `no_reference` readings equal the 2026-10-14 scratch-Sharon ones (0 / 11 differ).
- **Access:** archive.stsci.edu still sends an incomplete TLS chain to urllib; the maps were fetched with curl and the
  SOURCES.md AIA bundle into the cache.
- **New:** `scripts/m1149_crossmodel.py`, `tests/test_m1149_crossmodel.py`.
- **Handoff:** the MACS1149 lens-consistency line has no open row; it reopens only on a system 16 spec-z or a JWST-era
  model (D-037). Other lines unchanged: #409 and the other needs-human PRs wait on the owner, #374 on a green weekly run.

## 2026-10-20: Abell 2744 system 700.1 vetting: colour test not validated; two modelled cluster members at 2.1″ and 4.4″
- **Why:** the #413 handoff (`/vet-candidate` for 700.1: one image or two, perturber). Plan frozen first
  (`results/lens_consistency/a2744_s700_vet/PLAN.md`, computable specification before the run).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome "undetermined (colour test not validated; member perturber
  present)". Known UNCOVER pairs read "consistent" in 10 / 20 (gate 0.8), so the 78 a/b colour χ² (p 0.96 / 0.93 /
  0.68) decides nothing (20 pairs from 10 sources). Spec-z members DJA 45749 (z 0.305, 2.11″) and 45736 (z 0.301, 4.43″) lie near the arc.
  Sheet looked at: one thin straight arc of six knots, with 45749 about 2″ south.
- **Post hoc:** both are Bergamini+23 components: member 20036 (σ 119 km/s), and the northern group halo O4 (σ 839
  km/s) plus O9. A misplaced critical curve near a modelled group core stays a plausible ordinary explanation
  (untested). Not a candidate.
- **Failed approach:** r = 0.15″ high-pass pair colours with random-aperture noise fail on known multiple images; a
  systematic floor calibrated on known pairs is needed first.
- **Deviation:** re-run after two /code-review rounds (pixel scale, unmeasurable pairs and members, ratio search; RESULT
  "Deviations"); the crude magnitudes changed in the first re-run (pixel scale), the outcome in none.
- **New:** `scripts/a2744_s700_vet.py`, `tests/test_a2744_s700_vet.py`.
- **Handoff:** 700.1 needs a local re-fit of the northern group (O4/O9/20036 free, 78 as a constraint) or spectra of
  both arc ends. Neither is cheap, so the line is parked. Other lines are unchanged: #409 and the other needs-human
  PRs wait on the owner, and #374 waits for a green weekly run.
## 2026-10-20: MACS1149 Sharon v4cor pinned as `macs1149-sharon`: maps check passes; gold-image gate fails as written (system 9 off the map)
- **Why:** TASKS "second models as pinned `MapLensModel` entries" (MACS1149); the D-037 second model was scratch code
  only (`docs/fields/macs1149.md`).
- **Result:** G1 passes (κ 0.00025, z = 2 |μ| 0.016 median relative difference). G2 fails as written: system 9's
  images 9.2–9.4 lie outside the 200″ maps. Post hoc, inside the footprint 7 / 7 gold systems are reproduced at rms
  0.226″. CATS v4.1 on the same images: rms 4.35″, all from system 13 at its spec-z 1.24 (CATS fitted 1.301; at
  1.301, rms 0.853″). No lensing residual (`results/lens_consistency/macs1149_sharon/RESULT.md`).
- **Access:** archive.stsci.edu again sent an incomplete TLS chain; the SOURCES.md AIA fix worked for curl, and
  Python's urllib still failed, so the CATS maps were fetched with curl into the cache.
- **Handoff:** next, use `macs1149-sharon` (inside its footprint) as the second model for the D-037 rules in
  `forced_check`.

## 2026-10-20: W3 ZTF × ASAS-SN: Sky Patrol light-curve service down; 40 stars selected and baselined, trial not run
- **Entry:** the official client works for catalogue cones (through a CONNECT shim in the cloud sandbox), but the
  light-curve service had no block servers in 3 probes (22:11–22:31 UTC); it was announced as down for maintenance
  since 13 Oct. No flux was read and no injection ran.
- **Selection:** 40 stars, the brightest calibration stars of 4991 and 2344 (r 14.5–14.8) with a clean 16″
  aperture (`rp_00_1` ≥ 16″). Their ZTF-only targets: 63 bounds-insufficient W3 events and 12 insufficient fades.
- **Status:** paused, not closed. Re-run the same plan once the service is back
  (`results/w3_ztf/asassn/RESULT.md`).

## 2026-10-20: Abell 2744 system 700.1 in UNCOVER v2.0: tool not validated; 700.1 = UNCOVER 78 (z_spec 2.3151), merged in both models
- **Why:** D-036 revisit condition ("if UNCOVER v2.0 is scanned the same way") after #412's outcome B. Plan frozen
  and committed first (`results/lens_consistency/a2744_s700_uncover/PLAN.md`).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome "tool not validated", so no z scan. The one-to-one rule
  reproduces 31 / 60 (1.0″) and 44 / 60 (1.5″) of UNCOVER's own systems, below the 0.8 gate. At 1.5″ the failures
  are 7 shared and 9 offset (1.77–2.31″).
- **Post hoc:** 700.1a/b/c are UNCOVER 78.21–78.23 (0.02″). The UNCOVER table lists system 78 at z 2.3151 (spec,
  "Price+24", NIRSpec). At that z both models merge a and b into one predicted image: UNCOVER (constrained by 78)
  for all three knots, and Bergamini+23 (rms ≈ 10.9″). The three a/b knot pairs are nested (0.50 / 1.21 / 1.74″),
  with midpoints within 0.05″: a fold arc or one symmetric edge-on galaxy. A bright galaxy lies about 2–3″ south
  of the feature (#412 sheet, by eye). Undetermined, not a candidate.
- **Failed approach:** a one-to-one image assignment at ≤ 1.5″ is not a usable reproduction test for a map model
  with a 0.84″ rms: shared predicted images occur in 7 / 60 known systems (1.5″). Do not rerun it on UNCOVER without a
  looser, pre-validated rule.
- **New:** `scripts/a2744_s700.py --model uncover2` (own-list known cases, `gated_match`, `failure_kind`,
  `counterparts`, `pair_geometry`); `a2744_uncover.uncover2_model`.
- **Handoff:** next for 700.1: `/vet-candidate` (identify the galaxy south of the arc as a member or perturber; one image or
  two: colours of the mirrored knots). Other lines are unchanged: #409 and the other needs-human PRs wait on the
  owner, and #374 waits for a green weekly run.
## 2026-10-20: W3 ZTF v24: existing products cannot restore the missing edge information; no psfcat download, trial closed
- **Bookkeeping** (4991 and 2344 v23 events replayed; counts equal the stored ones):
  - every bounds loss is "edge insufficient";
  - the two bounds-definition limits move at most 0–4 W3 per cell and change no verdict.
- **Undecided edge sides** (within one span):
  - W3: 64.5 % have no further covering r-band exposure, 27.2 % only quality-flagged ones, and 8.0 % are DR24
    product gaps (candidate psfcat fills);
  - fades: 64.2 / 23.4 / 12.1 %.
- **Optimistic gain:** 0–5 W3 per cell under bounds; at most 6 fade passes removed per area under v13. No cell
  crosses 100 / 200, and the 4991 fade stays > 100. The 4991 go / no-go
  failed, so no psfcat product was read.
- **Cost:** 1,221 MB of re-reads, about 8 min (`results/w3_ztf/v24/RESULT.md`).
- **Closed:** existing-product restoration for this rule set. Reopening needs new edge information or an owner
  decision.

## 2026-10-20: Abell 2744 system 700.1: no redshift reproduces it in Bergamini+23 (D-036 addendum)
- **Why:** D-036 left "a finer z scan is open" for 700.1, which Bergamini+23 reproduced at none of z = 1, 1.5, 2, 3,
  5. Is the failure a fitted-redshift artefact? Plan frozen first (`results/lens_consistency/a2744_s700_zscan/PLAN.md`).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome B, "not reproduced at any z" (121 z values, 1.000–4.000).
  Known cases: the same rule reproduces 39 / 40 fixed-z systems; the failure is the known 34.1 fold pair. At z
  1.075–1.275 (fitted 1.217) 700.1a/b share one predicted image (μ ≈ −3) and 700.1c is reproduced; best rms 8.28″
  at z 1.10. Sheet looked at: a/b are the two ends of one thin, straight 1.7″ feature, and the model's single
  image (μ −2.8) lies on it; two images or one is untested.
- **Reading:** the residual is a missing critical curve between 700.1a and 700.1b, 160″ out in the infall region,
  not the fitted z. Model-limited system, not a candidate (one model; UNCOVER not re-scanned).
- **New:** `scripts/a2744_s700.py` (z scan with known-case check and `--sheet`), `tests/test_a2744_s700.py`.
- **Failed approach:** stamps drawn north-up misplace markers on the rotated UNCOVER mosaic; plot on the stamper's
  sky offsets (`xx`, `yy`).
- **Handoff:** unchanged elsewhere: the other lines wait on owner decisions (#409 and the other needs-human PRs);
  #374 waits for a green weekly run. Optional next for 700.1: the same scan on the UNCOVER v2.0 maps.

## 2026-10-20: MACS1149 system 16: no published spectroscopic redshift; D-037 unchanged
- **Why:** D-037's revisit condition (a spec-z for 16.1 / 16.2 decides whether the flagged extra image is a
  fitted-redshift artefact); a cheap catalogue check while the other lines wait on owner decisions. Plan frozen first
  (`results/lens_consistency/macs1149_s16_specz/PLAN.md`).
- **Result (`RESULT.md`, `summary.json`):** frozen outcome *not decided*. Treu et al. 2016 (GLASS + MUSE compilation)
  lists 16.1 / 16.2 as 27.1 / 27.2 with no redshift; the DJA NIRSpec v4.4 table has an ungraded CANUCS PRISM spectrum
  on 16.2 (`z_best` −1, automated `zline` 0.44 at S/N 1.3) and nothing on 16.1 or 5106117. Post hoc: DJA's EAZY
  photo-z of 16.2 is 2.79, inside both models' merging ranges, not near the fitted 4.419 (exploratory).
- **Failed approach:** the per-spectrum DJA files (`extractions/macs1149-v4/…spec.fits`) return 403 from the cloud
  session, so the 16.2 spectrum was not looked at.
- **Handoff:** recheck when DJA grades `1208_5114276`. Remaining lines are blocked on owner decisions (ZTF edge
  method, VENUS batches, X-units, #409 and the other needs-human PRs); #374 waits for a green weekly run.

## 2026-10-20: `arcs` null calibrated on weak-shear rows: no excess there; too little leverage to settle #406
- **Why:** #406's handoff: is the σ_ε 0.26 shape-noise null calibrated? Plan frozen before the weak-row orientation
  classes were read (`results/arcs/null-calibration/PLAN.md`). Stored `arcs.ecsv` only; no new data.
- **Result (`results/arcs/null-calibration/RESULT.md`, `summary.json`):** weak-shear background rows show 9 anti vs
  11.06 expected (six fields) and 9 vs 9.14 (without MACS1423). σ̂_ε 0.24 (0.18–0.46) / 0.27 (0.19–0.60); isotropic
  fraction f̂ 0 (0–0.36) / 0.06 (0–0.58). Frozen label "calibration explains the pooled excess", which fires only on
  f̂ 0.06 (pooled B P 0.250). At σ̂_ε, pooled B is at P 0.0438 and S1063 at 0.0029. S1063 stays below 0.05
  except at the f upper bounds and pool B's σ_ε upper bound (P 0.072).
- **Reading:** the label overstates the evidence. The weak rows agree with the null but allow calibrations from "no
  change" to "removes the excess". In substance: no power.
- **Failed approach:** the rule accepted a point estimate whose interval contains the as-run value. Future
  calibration plans need the interval to exclude it.
- **Handoff:** no more `arcs` null calibration from these tables. S1063 waits on 116.28VK.001 spectroscopy (owner
  decision). A sharper calibration needs many more rows at 0.2 ≲ g < 1 (deeper catalogues or more fields).
- **Upkeep:** this run's trial tally line landed separately (#408).

## 2026-10-20: `arcs` pooled over the S1063 replication fields: pooled excess at σ_ε 0.26; S1063 weaker against it
- **Why:** each replication field alone has little power; pooling the six control-passing independent fields asks
  whether the shape-noise null is calibrated. Plan `results/arcs/pooled-tally/PLAN.md`, written after the
  per-field counts had been read, so **exploratory (post hoc)**. Stored `arcs.ecsv` only; no new data.
- **Result (`results/arcs/pooled-tally/RESULT.md`, `summary.json`):** frozen label "pooled excess": 10 anti vs
  3.22 expected (P 0.0019) with MACS1423, 6 vs 2.27 (P 0.029) without. P reaches 0.05 at σ_ε 0.273 (B) / 0.320 (A).
  S1063 stays at P 0.0021–0.029 over σ_ε 0.26–0.40. If one observed / expected ratio holds for all fields
  (ASSUMPTION), its 4 anti give P 0.078–0.121 in a conditional test (post hoc; a plug-in scaled test cannot decide).
- **Reading:** the σ_ε 0.26 shape-noise null under-predicts `anti` across fields (×2.6–3.1; cause untested); under
  a common ratio S1063 is not below 0.05. 1316 / 2184 stay open.
- **Handoff:** next for this line, if any: measure σ_ε (or the anti rate) on weak-shear background rows of the same
  catalogues, which would replace the assumed 0.26 with a calibrated null for every field.

## 2026-10-20: `arcs` on RXC J0018+16: no power to test the S1063 anti excess
- **Why:** one more independent field for the S1063 replication tally; the 2026-10-18 survey missed it (DJA name
  `rj0018p1626`). Plan frozen first (`results/arcs/rxc0018-relics/PLAN.md`).
- **Result (`results/arcs/rxc0018-relics/RESULT.md`):** RELICS Lenstool v1 (only model) passes `validate`; 4
  strong-shear background rows, 3 aligned (control passes), 0 anti vs 0.095 expected (frozen label "does not
  replicate"). Post hoc: "replicates" was unreachable (≤ 1 anti with a passing control, best P 0.091 > 0.05), so the
  field counts as no power; 21 / 30 strong-shear rows have no DJA photo-z within 0.3″. Sheet looked at.
- **Code:** `arcs_rxj2129.decide` runs a repeated model name once and labels the anti rows "no second model" on
  one-model fields.
- **Failed approach:** the plan did not check that "replicates" was reachable; future `arcs` plans should check it
  from the strong-shear background count before freezing.
- **Access:** archive.stsci.edu sent an incomplete TLS chain; completed with the leaf's AIA intermediate (SOURCES.md).
- **Handoff:** tally unchanged in weight: MACS0417, WHL0137, RXC J0600, MACS0308 do not replicate; MACS0647, RXJ2129,
  SPT0615 no result; RXC J0018 no power; MACS1423 explained. A further replication needs a deeper photo-z or a JWST-era model.

## 2026-10-20: W3 macro-shear follow-up review: saddle dimming deeper than the tracks showed; umbra not elliptical
- **Why:** #403 merged before a /code-review of its final diff; this run's review found wording the stored data
  did not support. Re-run of `scripts/w3_macro_shear.py` (simulated; `results/w3_macro_shear/RESULT.md`).
- **Corrections:** saddle images' ρ = 0.1 minimum over the whole window interior is 0.79 / 0.89 at μ_macro −10 /
  −100 (21 % / 11 % dimming), not the 15 % / 4 % of the six tracks; still no umbra. The minimum-image umbra is not
  an ellipse: off axis its half-width along the stretch stays near 2√λ1 (constant 0.195 at μ_macro 100), so
  "shorter by √λ1" held only at u₀ = 0; across-stretch tracks vanish only for |u₀| < 2√λ1. The isolated-lens
  injections are no fair approximation in arcs for either motion. Saddle claims are limited to the sampled
  windows. The plan's 10 % / 50 % rule gave no verdict
  (12–18 %); the doc revision is labelled a judgement.
- **Code:** μ divided by the real bin areas (a 0.125 % bias at μ_macro 10), whole-bin windows, named gate
  thresholds with unit-tested pass rules, G1 / G3′ sharing their maps and a process pool (`seconds` in
  `result.json`: 281.3 → 108.6). Gates unchanged.
- **Handoff:** none new; W3 on caustic-transient stars, if ever run, injects through the map per image.

## 2026-10-20: W3 inside a macro-lensed arc: minimum images keep a narrowed umbra, saddle images have none (simulated)
- **Why:** TASKS focus item 2; docs/exotic_lensing.md's W3 amplitudes assumed an isolated lens. Plan frozen first
  (`results/w3_macro_shear/PLAN.md`).
- **Tool:** `exotic_sim.macro_magnification_map` (numpy inverse ray shooting, D-106). Gates G1 (isolated profile,
  ≤ 0.08 %) and G2 (analytic Chang-Refsdal caustic, 100 %) pass; G3 failed as written (mis-specified: a point lens
  adds a fixed excess, not zero); the frozen replacement G3′ passes (< 0.01 %).
- **Result (`results/w3_macro_shear/RESULT.md`):** minimum images (μ_macro 10, 100): zero-flux umbra, half-width
  along the stretch 0.625 / 0.20 θ_E as predicted by 2√λ1, across 2 θ_E. Saddle images (μ_macro −10, −100): no
  umbra; ρ = 0.1 minima 0.85 / 0.96 (no-lens sampling-noise control within ±0.8 %). Saddle images cannot
  test W3 by vanishing.
- **Failed approach:** G3 (window mean = μ_macro); recorded in PLAN addendum 1.
- **Handoff:** no search changed. W3 on caustic-transient stars, if ever run, injects through this map per image.

## 2026-10-20: W3 ZTF v23: fades pass the v13 edge test mostly through unmeasured edges; the one pre-registered fix fails its gate; no validation, no search
- **Diagnosis** (development analysis; 4991 and 2344 v22 calibration data re-read, the v22 draws reproduced exactly):
  - 129 / 138 and 76 / 81 passing fades have a "zero-day" side: no significant intermediate point within one span,
    and no normal detection within 0.25 × span;
  - the post side lacks measurement through noise-level points, unusable exposures or no exposures;
  - 35–99 recovered W3 per cell rely on the same convention;
  - the same 1,000 fade events pass 142 in 4991 and 75 in 2344, so the area difference is not from event draws.
- **Bounds rule** (fixed before the diagnosis): fades 138 → 0 and 81 → 0, but W3 cells fall to 43–114 / 200 (17 of
  20 below 100). The gate failed, so method changes stopped. No area was validated or searched.
- **Cost:** 1,221 MB and about 18 min of processing (`results/w3_ztf/v23/RESULT.md`).
- **Next:** a method decision on edge information is the owner's.
## 2026-10-20: W3 ZTF fade control: per-area rates are real spread, not predicted by inventory metadata; post hoc they cluster by sky region
- **Why:** v22 failed 7 of 8 areas on the fade control (10 % limit). Plan frozen first
  (`results/w3_ztf/fade_diag/PLAN.md`); offline on the committed v16–v22 `decision.json` and inventories.
- **Frozen tests (`results/w3_ztf/fade_diag/RESULT.md`):** 25 areas × 1,000 trials, pooled 9.08 %, range 3.9–13.9 %;
  homogeneity χ² 233.8 / 24 (p 3 × 10⁻³⁶). No inventory metric (exposures, infobits, product ratio, cell scores,
  ecliptic / Galactic latitude) reaches |ρ| ≥ 0.6 (best −0.35). Outcome C.
- **Post hoc:** by HEALPix order-4 parent, between 207.7 / 11 dof, within 26.1 / 13 (p 0.017): siblings agree.
  5 of v22's 7 fade failures come from parents 287 and 1247; v20's 4 from 622. Mechanism undetermined.
- **Handoff:** next ZTF round: freeze the sibling prediction (2345–2347 predicted ≤ 10 %; 1149, 4988/4990 > 10 %;
  2812/2813, 2876–2879 untested parents) and order the queue by it. No method change; the fade limit is the owner's.

## 2026-10-20: W3 dimming: the 12 measurable held-out NEXUS `inconclusive` pairs all lack an earlier exposure (C1)
- **Why:** handoff item 2 of `undetected_stamps` / `o015_k1`. Plan frozen first; offline on committed tables.
- **Result (`results/dimming/inconclusive_split/RESULT.md`):** 12 / 12 fail D-039 only because `n_prior` = 0
  (S/N 20–538, none suspect); 11 are one first-of-visit dither read in SW + LW. Frozen decision C1: with
  measurability this explains the whole held-out ≤ 4 deficit (33 + 12 = 45 / 45). No limit changes (ε(≤ 4) 0.412).
- **Post hoc:** train 12 / 13 C1. 67 of 176 NEXUS monitored `on_sky` pairs rest on SW + LW at one time; all 32
  target `on_sky` verdicts have ≥ 2 times.
- **Handoff:** (1) optional D-039 method change: a cross-visit prior for first dithers (upper bound 45 / 45, Wilson
  lower 0.921); (2) k = 1 waits for a new NEXUS-Center epoch or JADES.

## 2026-10-20: W3 dimming: NEXUS-Center-Tile-6 (o015) cannot serve as the unseen k = 1 sample (R3)
- **Why:** the `nan_k1` handoff needed a new wide epoch; MAST shows one unused public 5105 observation,
  `jw05105-o015_t005` (Tile-6, 1,245 s F200W, MJD 60878.76), and no Center epoch after o012. Plan frozen first.
- **Result (`results/dimming/o015_k1/RESULT.md`):** the frozen sample (e2 S/N ≥ 50) is empty (monitored e2 S/N peaks
  at 33.2): R3, k = 0 and ε(≤ 4) = 0.412 stay. Post hoc: 0 of the 151 monitored sources fall on any o015 exposure.
- **Failed approach:** o015 as the unseen ≤ 4 sample; an S/N cut set without checking the e2 S/N distribution.
- **Handoff:** (1) k = 1 waits for a new NEXUS-Center wide epoch or JADES; (2) split the held-out `inconclusive`
  pairs by cause.

## 2026-10-20: W3 dimming: k = 1 NaN-tolerant aperture on unseen NEXUS e2 controls: not tested; ε(> 4) = 0.961 holds
- **Why:** handoff 1 of the `nan_aperture` entry. Plan frozen first (`results/dimming/nan_k1/PLAN.md`).
- **Result (`results/dimming/nan_k1/RESULT.md`):** G0 passes on e0 (1,006 / 1,006 finite fluxes identical) and
  e2 (1,453 / 1,453). The first NEXUS e2 controls (151 monitored pairs, 2,000 `_cal` files streamed): ≤ 4 class
  8 / 8 `on_sky` at k = 0 and k = 1, so decision R3 (n < 10): k = 1 not tested, ε(≤ 4) stays 0.412. > 4 class
  143 / 143 (Wilson 0.974–1.000): ε(> 4) = 0.961 holds on held-out NEXUS (D-052 addendum l). `persistence` 0 / 151.
- **Failed approach:** NEXUS e0 / e2 as the unseen ≤ 4 sample (10 and 8 pairs, near 1 already); no unseen ≤ 4 sample
  exists in the three fields.
- **Handoff:** (1) k = 1 adoption waits for a new wide epoch (NEXUS or JADES) as the held-out sample; (2) split the
  held-out `inconclusive` pairs by cause; (3) d30295 turns `inconclusive` at k = 1 (note for its vetting).

## 2026-10-20: W3 dimming: NaN-tolerant aperture fails its fill-accuracy gate at 2 pixels; D-039 keeps k = 0
- **Why:** handoff 1 of the `undetected_stamps` entry. Plan frozen first (`results/dimming/nan_aperture/PLAN.md`).
- **Code:** `persistence_check.fill_nan_aperture` / `measure_pixel(max_nan=k)` (point-reflection fill of ≤ k NaN
  aperture pixels; default 0 unchanged); `persistence_run/run.py ... max_nan=K` (epochs run in the given order).
- **Result (`results/dimming/nan_aperture/RESULT.md`):** G0 passes (266 / 266 finite fluxes identical, e1, e3–e7).
  G1 on 42 known apertures: 1 pixel median 3.7 % (pass), 2 pixels 7.9 % > 5 % (fail; scatter, not bias; S/N
  call unchanged 42 / 42). Decision D2: k stays 0, ε = 0.412 unchanged, no limit changes. Post hoc: held-out ≤ 4
  `on_sky` 33 / 89 → 58 / 89 (k = 1, approx.) and 62 / 89 (k = 2), 0 `persistence`.
- **Failed approach:** k = 2 reflection fill (undersampled PSF about the rounded centre; centre pixel unfillable).
- **Handoff:** (1) new frozen plan for k = 1 with its efficiency checked on unseen NEXUS e0 / e2 controls, then
  the 37 targets and `inject`; (2) split the held-out `inconclusive` pairs by cause; (3) NEXUS e2 controls.

## 2026-10-20: W3 dimming: the NEXUS `undetected` control pairs are visible sources lost to no-data aperture pixels
- **Why:** handoff 1 of the swap_inject entry. Plan frozen first (`results/dimming/undetected_stamps/PLAN.md`).
- **Result (`results/dimming/undetected_stamps/RESULT.md`):** all 13 monitored `undetected` pairs have NaN flux
  in all 24 covering exposures: 22 have DO_NOT_USE pixels in the aperture (21 of them only 1–2 pixels), and 2
  are at the array edge. Every stamp shows the source. Over measurable pairs (≥ 2 finite exposures), held-out
  ≤ 4 `on_sky` is 33 / 45 (Wilson 0.59–0.84; all pairs 0.28–0.48). Frozen decision R2: measurability explains
  about half of the ≤ 4 deficit, not all of it. Limits unchanged (these pairs already count as misses).
- **Handoff:** (1) frozen plan + NaN-tolerant aperture in `persistence_check`, re-run NEXUS e1–e7 controls,
  re-score; (2) split the 12 measurable held-out `inconclusive` pairs by cause; (3) NEXUS e2 controls.

## 2026-10-20: W3 dimming: D-039 persistence swap in `inject`: joint exposure ×1.54–2.51 at ρ = 0.1; zero surviving events still holds
- **Why:** handoff 1 of #390. Plan frozen first (`results/dimming/swap_inject/PLAN.md`).
- **Code:** `efficiency_table(persistence_eff=...)` credits an injected copy detected in one epoch k that is a
  `vanish` flag with ε(i, k) (0.412 for ≤ 4 covering exposures, 0.961 above; unknown pairs 0);
  `persistence_eff_by_exposures` reads `n_exposures` from `persistence_run/<field>/verdicts.ecsv`;
  `inject --persistence-verdicts` runs it. Default path unchanged (gate G0 reproduces the headline exactly).
- **Result (`results/dimming/swap_inject/RESULT.md`):** gates G0 / G1 pass in all fields. Joint exposure at ρ = 0.1
  ×1.54 (t_E 0.01 yr) to ×2.51 (0.3 yr) over the veto-on headline; pooled ≤ 4 sensitivity ≤ 1 % lower; Abell 2744
  gains most. All 27 compact single-epoch vanish flags of the production screen were tested; their `on_sky`
  members were all explained, so the limits stay zero-event limits.
- **Handoff:** (1) the 11 NEXUS `undetected` control stamps; (2) NEXUS e2 controls (116 monitored pairs without a
  count, ε = 0 now; crediting them at 0.374 adds 5–8 %); (3) new fields / epochs.

## 2026-10-20: W3 dimming: `forced` + depth / footprint test on the 20 MACS0416 / Abell 2744 `on_sky` targets: 0 survivors
- **Why:** #386 handoff 2 (still open after #388). Plan frozen first (`results/dimming/forced20/PLAN.md`); screens
  rebuilt with the coverage term on.
- **Result (`results/dimming/forced20/RESULT.md`):** both fields calibrated (0 / 300 controls flagged each).
  16 targets measured: all `catalogue_depth_or_deblend`, visibly present in every covering epoch; post hoc flux
  ratio other / detection epoch 0.997 ± 0.044 (MACS0416) and 0.94 ± 0.11 (Abell 2744). 4 targets are weight-map
  edges the committed term removes. With `nexus_o014`, all 32 `on_sky` persistence targets are explained.
- **Handoff:** (1) fold the D-039 swap into `inject` (0.412 / 0.961 by exposure count, pooled 0.374 as
  sensitivity), re-run `combine`; (2) the 11 NEXUS `undetected` control stamps; (3) NEXUS e2 controls.

## 2026-10-20: W3 dimming: D-039 `on_sky` efficiency by exposure count holds on held-out NEXUS e5–e7 (≤ 4 class); > 4 untested
- **Why:** #386 handoff 1. Model and rule frozen first (`results/dimming/expcount_eff/PLAN.md`).
- **Result (`results/dimming/expcount_eff/RESULT.md`):** held-out ≤ 4 exposures 33 / 89 `on_sky` (Wilson
  0.278–0.475) contains the swap value 0.412, so the model holds as written; > 4 has no held-out pairs.
  `persistence` 0 / 89 (0 / 279 over NEXUS). Post hoc: held-out rate 0.37 < 0.412; pooled lower bound 0.374 as
  sensitivity; 11 `undetected` controls at S/N 13–33 not yet looked at.
- **Failed approach:** NEXUS e2 controls (2,000 files) do not fit after e5–e7 in one 40-minute run; stopped.
- **Issue #374:** NED endpoints answer again (200 in 0.8–1.3 s), but `test_live_fallback_backends` still hangs
  past 200 s; no code change.
- **Handoff:** (1) fold the swap into `inject` with 0.412 / 0.961 by covering-exposure count, re-run `combine`;
  (2) stamps of the 11 `undetected` controls; (3) NEXUS e2 controls in a run of their own.
- **Review fixes:** `score.py` evaluates rules 1 (unrounded, with the pooled fallback) and 3; `partial.py` writes
  `controls_missing_epochs`; `persistence_run/summary.json` regenerated (527 pairs, pooled S/N rule 1 now fails,
  superseded by the exposure-count model).

## 2026-10-20: W3 ZTF v22: new inventory (31 partitions, 25 qualify, none sharing fields), queue of 8: 1 passes, 1,882 groups searched, 0 survivors
- **Undetermined W3 ZTF items** (this unit only): 8126 and 8124 are tracked from v20–v21; 1624 and 1625 are archived
  in v19.
- **8124 neighbour:** a distinct source 9.85″ away (634205400002482).
  - It is missing in all 3 of the target's NDs.
  - In those NDs both positions carry official LOW RESPONSIVITY at the centre, each within 0.5 px of a bit-2
    column (column identity not stored).
  - Consistent with a detector problem, not proven. 8124 stays undetermined.
- **Inventory:** 31 partitions under 8 new parents. It took 49.0 min (over the 30-min cap) and 759.7 MB.
  - 25 qualify (44,019 searchable). None shares a field number with v1–v21 samples (200 sampled positions per area).
  - Deviations: the candidate rule was changed once before freezing; the driver ran with 1 worker (3db7a4e).
- **Queue of 8:**
  - **Passed:** only 2344, searched with 1,882 groups and 0 survivors, all in exposures with no earlier sample data.
  - **Failed:** 7 areas over the fade control (10.2–13.8 %); it was the only failing condition in 3, and 4 also
    failed short-event cells. No retries; their search groups were never loaded.
- **Cumulative with the v13 rule:** 37,357 groups (not stored as one number). No confirmed target event.
- **Cost:** 4,127 MB (estimate). Per 1,000 searched groups: about 2.2 GB and 40 min for the whole round (not stored),
  or 247 MB and 140 stage-seconds in the passing area.
- **Remaining in this inventory:** 17 qualifying partitions (29,698 searchable, 10.3 GB).
- **Fade control:** any change to the frozen calibration is a method decision for the owner
  (`results/w3_ztf/v22/RESULT.md`).

## 2026-10-20: W3 ZTF v21: v20 survivor's NDs fail the frozen depth/completeness criteria; 8124 and 8127 pass, 9,978 groups searched, 1 undetermined survivor (on an official low-responsivity column)
- **8126 / 634210200007847 (v20 survivor):** the g baseline (member 634110200003853) is 18.92 ± 0.05.
  - The 4 ND limits are 19.24–19.52, and only 71–89 % of comparable stars are catalogued there. So 0 of 4 NDs meet
    the frozen depth and completeness criteria. The joint miss probability was not evaluated.
  - The NDs' flux is still unknown; the survivor stays undetermined.
  - v20's "g ≈ 19.3" (uncorrected aperture) is superseded.
- **Queue:** 8124 and 8127 both pass (fade 7.4 % and 5.4 %). Searched 5,104 + 4,874 = 9,978 groups (19,944 series).
  - 8127's first injection job was killed by the system (rc −9). Its dev search had finished (0 survivors), and both
    stages were rerun once with the same seed, before any verdict.
- **Survivor:** 8124 / 634205400002525 (r ≈ 14.65).
  - The official LOW RESPONSIVITY mask is at the source in all 3 NDs, with the column 0.27–0.50″ away.
  - The star is visibly present.
  - Automated class 4 is not reliable here. Undetermined: consistent with the column, not proven; not a confirmed
    dimming.
- **Cumulative with the v13 rule:** 35,475 groups (not stored as one number). No confirmed target event.
- **Cost:** 3,558.8 MB (estimate) and 21.8 min. Per 1,000 searched groups: 344.6 MB and 167 stage-seconds.
- **Inventory:** no sampling-qualified v16 partition is left unstarted. Further search needs a new inventory (`results/w3_ztf/v21/RESULT.md`).

## 2026-10-20: W3 ZTF v20: frozen queue of 9 (v16 inventory), 7 started, 2 pass, 7,724 groups searched, 1 survivor (undetermined)
- **Archived** (no new work): 1624 and 1625 are recorded as "no reliable evidence of a real dimming; some exposures
  still cannot be judged" (`results/w3_ztf/v19/RESULT.md`).
- **Queue:** the 9 sampling-qualified, unqueued partitions of the v16 inventory, ordered by unused groups per GB.
  - **Passed:** 8126 and 2900. They were searched with 4,608 and 3,116 groups.
  - **Failed:** 1356, 2490 and 2489 on cells; 2490, 2491, 2488 and 2489 on the fade control (10.6–13.9 %).
  - **Not started:** 8124 and 8127, by the download stop.
- **Survivor:** 8126 / 634210200007847 (ND image limits 19.24–19.52).
  - Automated classes: 2 poor, 2 undetermined. No image-confirmed drop.
  - A source is faintly visible in every ND stamp (visual reading). The aperture fluxes are uncalibrated (no
    reference), so they give no level comparison. A near-limit catalogue miss is the untested leading explanation.
- **Cumulative with the v13 rule:** 25,497 groups (17,773 + 7,724; not stored as one number). No confirmed target
  event yet.
- **Cost:** 4,947.2 MB (an estimate of bytes read). Per 1,000 searched groups: 300.5 MB of light curves and 166
  stage-seconds in passing areas, or about 640 MB and 4.3 min for the whole round (not stored; includes about 4 min
  of deadlock idle).
- **Incident:** the copied v16 driver deadlocked when the budget stop fired. 2900 was resumed with the same seed;
  the driver is fixed.
- **Remaining:** 8124 and 8127, with 9,978 searchable groups in 3.44 GB (`results/w3_ztf/v20/RESULT.md`).

## 2026-10-20: W3 ZTF v19: v18 validation audit and one correction (post hoc): judgeable NDs 1 of 9 (1624) and 2 of 3 (1625), all normal; both undetermined
- **Audit:** v18's V2 (up to 2.0″ seeing apart) and V1a fitted controls with another exposure's PSF, and V1b
  injected an ideal model. They mostly tested cross-exposure mismatch. The reference was unvalidated, and the
  injected noise was missing from σ. v18's tables are now a stress test.
- **Correction:**
  - own-exposure PSF everywhere;
  - phase-matched masking of real controls;
  - real-stamp injections with their noise counted;
  - the reference built from validated detections only;
  - cross-exposure control repeatability (1.4 %, 6.2 %) added to σ (a deviation from PLAN).
  - It ran once (0 MB downloaded).
- **1624:**
  - Validation passes for 1 of 9 NDs (206251369): R 0.985 ± 0.027, normal.
  - Real stamps on the real columns come back 2–17 % low in several NDs, beyond what masking explains.
  - v18's 206251129 claim is suspended. It fails the stored V1b′ criterion, whose injection σ is narrower than the
    measurement's; with the measurement's σ it would pass (post hoc, not adopted).
- **1625:** 2 of 3 NDs pass: 214237995 (R 0.918 ± 0.091) and 214647008 (0.874 ± 0.091), both normal. 214647008 is
  conditional: its dim-level ρ is 0.92 and its neighbour change sits at the limit under PLAN's wording. 214543142 over-recovers by 13–33 % and stays unknown.
- **1-mag drop:** excluded in those three exposures only. The controls may include PSF stars (the list is not
  public), so the PSF systematic is a lower bound.
- **Closed** (`results/w3_ztf/v19/RESULT.md`).

## 2026-10-20: W3 ZTF v18: PSF photometry check of the two v17 sources (post hoc): the validated NDs are normal; both sources stay undetermined
- **Method:** the official per-exposure DAOPHOT PSF, read by an adapter validated against the official centre image
  (≤ 5.24e-4), and photutils 3.1.1 `PSFPhotometry`. Plan committed before any target fit. Download 48.4 MB.
- **Validation** (independent PSF from another exposure):
  - 1624 bad columns: 1 of 9 NDs passes. Elsewhere the masked-core recovery (injected PSF ≠ fitted PSF) is off by
    −17 % to +7 %, or the errors under-cover.
  - 1625 blend: 2 of 7 exposures pass. Where the independent PSF's seeing differs by 0.96–2.0″, recovered/true runs
    from −4.6 to 3.0. No flux degeneracy.
- **Targets:**
  - 1624 ND 206251129: R 0.975 ± 0.057, normal, a 1-mag drop excluded in that exposure.
  - 1625 ND 214647008: R 0.874 ± 0.063, normal, a 1-mag drop excluded there. Caveats: validated with its own PSF
    only (the single field-1748 exposure), and σ has no PSF-mismatch term.
  - The other 8 + 2 NDs are unknown, with unvalidated ratios not used.
  - Both sources remain undetermined, with no dim exposure.
- **Erratum:** v17 D3's 2.01 ± 0.31 is 3.2σ above normal and unvalidated, not merely an error too large to decide; a
  bias is possible but untested.
- **Review fixes:** a registration sign bug (classes unchanged), a position term in σ, and labelled deviations.
- **Closed for this round.** Reopen only with an independent, seeing-matched PSF or with difference-image forced
  photometry (`results/w3_ztf/v18/RESULT.md`).

## 2026-10-20: W3 ZTF v17: evidence check of the two v16 survivors (post hoc): both undetermined, no real-dimming evidence
- **Planned check:** both undetermined. The image-based comparison set failed (0 and 1 stars in the 180″ cutouts),
  so every exposure is unknown. Deviations D1–D3 are labelled.
- **1624 / 708205400009336** (r): no ND is judgeable; all 9 carry LOW RESPONSIVITY pixels in the aperture.
  - **Data problem supported, not proven:** the official mask column lies within 1.70 px of the source in all 9 NDs
    and ≥ 2.11 px away in all 4 detections (split post hoc).
  - psfcat lacks the source in those 9, while 164 comparison stars are present.
  - The column-interpolated ratio is ≥ 0.75 in 8 of 9, but only 6 of 9 exclude a 1-mag drop at 3σ.
- **1625 / 709212400017577** (g): the 3 NDs are not judgeable.
  - Seeing is 4.05–4.64″, with a star 3.85–3.87 mag brighter 6.6″ away. Wing-subtracted ratios are 0.76–2.01 with
    σ 0.31–0.69.
  - Reading: consistent with a blend; not tested to a decision (one comparable pair, n = 1).
- **Missing to close either:** a mask-aware PSF fit or difference-image forced photometry (not built).
- **Cost:** 10.34 MB, 40 cutouts and 20 psfcat files (`results/w3_ztf/v17/RESULT.md`).

## 2026-10-19: W3 ZTF v16: inventory of 25 partitions, frozen queue of 8 (3 pass); 5,995 groups searched, 2 survivors, both read as data problems
- **Inventory** (metadata only, 48.7 min): 54,080 catalogue-eligible unused groups in 25 partitions; 44,354 in the 17
  sampling-qualified ones. The frozen queue of 8 (by unused groups per GB) holds 11,909 searchable.
- **Queue:** 3 of 8 pass the frozen v13 validation (1627, 1624, 1625; inventory sampling worst cell 0.593–0.66). 5 fail on
  short-event cells (worst cell 0.508–0.578). Controls are within limits everywhere (fade ≤ 9.7 %).
- **Search:** 5,995 groups (11,919 series), 2 final survivors.
  - 1624: consistent with a low-response column (official LOW RESPONSIVITY mask, dark column at the source; visual
    reading over 4 automatically undetermined NDs).
  - 1625: consistent with a catalogue miss in poor-seeing images (source visible).
  - Neither is an image-confirmed dimming.
- **Cumulative searched with v13:** 17,773 groups, with no confirmed target event. Groups removed by vetting are not
  image-proven artefacts.
- **Speed:** queue of 8 areas in 14 min, 190 stage-seconds and 239 MB per 1,000 searched groups. Downloads
  3.56 GB (light curves from parquet metadata).
- **Still open:** 4 unqueued partitions with worst cell ≥ 0.59 (2900, 8124, 8126, 8127) hold 17,702 searchable groups
  in 5.76 GB, all sharing fields with earlier samples (`results/w3_ztf/v16/RESULT.md`).

## 2026-10-19: W3 dimming: D-039 persistence-test `on_sky` efficiency on the full control set; NEXUS fails rule 1
- **Why:** #384 handoff. Control-completion addendum frozen first (`results/dimming/persistence_run/PLAN.md`,
  23:12 UTC; NEXUS epochs in a fixed order until the time budget ends).
- **Result (`results/dimming/persistence_run/RESULT.md` "Control completion"):** 438 monitored pairs, `persistence`
  0. MACS0416 and Abell 2744 pass rule 1 (247 / 248 `on_sky`); NEXUS (e0, e1, e3, e4) fails it (129 / 174 at S/N
  20–50). Post hoc: NEXUS pairs with ≤ 4 exposures are `on_sky` 49 / 96, with > 4 94 / 94 (D-052 addendum i).
- **Failed approach:** `pkill -f drive.sh` killed the calling shell again; stop workers by PID (scripts/CLAUDE.md).
- **Handoff:** (1) freeze a per-(source, epoch) efficiency by exposure count and check it on NEXUS e5–e7;
  (2) `forced` + depth / footprint test on the 20 MACS0416 / Abell 2744 `on_sky` targets; (3) the swap in `inject`.

## 2026-10-19: W3 dimming: weight-map coverage term in `screen` / `inject`; corrected headline limits
- **Why:** #382 handoff (decision `over_counts`). Plan and gates R0 / R1 frozen first
  (`results/dimming/wht_coverage/PLAN.md`); `weight_edge` / `mask_weight_edges` / `wht_rel` unit-tested.
- **Result (`results/dimming/wht_coverage/RESULT.md`):** R0 (term off = committed limits) and R1 (term on = the
  validated gate V2 what-if) pass in all three fields. Injection sources 235 → 202; the term removes 10 compact
  unvetoed screen flags and adds none. Corrected headline (`limits_combined.ecsv`, D-052 addendum h): per-source
  limits ×1.07–1.33 weaker at t_E ≥ 0.03 yr, ×0.82–0.92 at 0.01 yr; D-039 swap gain ×1.80–3.52 with the term on.
- **Handoff:** the D-039 swap can now use the corrected chain: measure the persistence test's `on_sky` efficiency
  against mosaic S/N on monitored sources (D-052 addendum f), then fold the swap into `inject`.
## 2026-10-19: W3 ZTF v15: batch with the frozen v13 method; Npix 3837 searched (4,778 groups, 0 vetted survivors); Npix 183 fails validation
- **Choice:** by metadata and cost, Npix 3837 and 183. Npix 8170 has only about 738 unused eligible groups.
  - 3837 shares fields 826 and 1857 with v1–v5, so the sources are new but the exposures are partly shared.
- **Validation** (frozen rule, new seeds, fade × 1,000):
  - **3837 passes:** cells 0.62–0.83, fade 6.6 %, 0 survivors.
  - **183 fails:** 2 short-event cells at 0.48 and 0.455, mainly from sampling (post hoc trace); fade 15.4 %. Its
    1,803 search groups were not searched.
- **Search of 3837:** 4,778 groups (9,519 series), 45 flagged runs in 4 groups, 0 pass vetting, so no image check.
- **Cumulative searched new groups with the v13 rule:** 2,000 (2382) + 5,000 (8170) + 4,778 (3837) = 11,778.
  There is no confirmed dimming. No limit is derived.
- **Fixed:** `configure()` stacked paths on repeated calls (+ test).

## 2026-10-19: W3 dimming edge coverage: gate V2 passed; the coverage proxy over-counts edges (`over_counts`)
- **Why:** #381 handoff 1. Gate V re-frozen (PLAN.md addendum, 21:11 UTC, before any stamp read) on per-epoch
  `forced` stamp cuts of every proxy-covered injection pair (608 pairs, three fields); rules `edge.stamp_edge`,
  `edge.gate_v2` unit-tested first.
- **Result (`results/dimming/edge_coverage/RESULT.md` "Gate V2"):** pooled sensitivity 0.915, false-edge 0.0455 →
  passed; the frozen decision reads `over_counts` (masked veto-off exposure ×0.81–0.87). Post hoc, masking by the stamp
  flags instead gives ×0.84–0.93, still `over_counts`. Disagreement sheet looked at: the grid rule is the conservative one.
- **Deviation:** gate V replaced by V2 after the first gate set was mis-specified (#381); labelled in PLAN and RESULT.
- **Handoff:** add a weight-map coverage term to `build_light_curves` coverage, re-run `inject` for MACS0416,
  Abell 2744 and NEXUS, and quote corrected headline limits (veto-on may drop by up to about 25 % at t_E = 3 yr)
  before using the D-039 swap gain.
## 2026-10-19: W3 ZTF v14: #370 pending checks (official masks), Npix 8170 passes validation, 5,000 groups searched, 1 survivor not a real dimming
- **#370 pending checks:**
  - 26 new cutouts, 17 science and 9 official masks; 656 rebuilt NDs stay pending.
  - The 3 newly checked auto "dimming" NDs sit on mask value 516 (bits 2 LOW RESPONSIVITY + 9 DEAD; names from the
    mask header comments).
  - The 6th group's NDs are undetermined.
  - No item needed priority follow-up.
- **Npix 8170** (fields share nothing with the development data): 500 calibration and 5,000 search groups. The frozen
  v13 rule passes validation:
  - cells 0.57–0.81;
  - fade 50/1,000 = 5.0 % (Wilson 3.8–6.5 %), against 8.5 % (17/200) in v13;
  - 0 calibration flags.
- **Search** of 5,000 groups (9,995 series): 8 flagged runs, **1 vetted survivor** (635216100004733, g band).
  - The image check (7 cutouts) shows the star in all 3 NDs: 2 shallow images and 1 at 0.88 × reference flux.
  - That is a near-limit catalogue drop, **not a real dimming**.
- No limit is derived (`results/w3_ztf/v14/RESULT.md`). W3 / ZTF is paused.
## 2026-10-19: W3 dimming: injection edge-coverage check: gate V failed as written; no decision
- **Why:** #378 handoff 2 (does the injection chain count mosaic-edge positions as covered?). Plan, rule
  (`edge.edge_pair`, F200W `WHT` on a 32-px grid, `wht_rel < 0.5`), gate and decision frozen and unit-tested first
  (`results/dimming/edge_coverage/PLAN.md`).
- **Result (`results/dimming/edge_coverage/RESULT.md`):** gate V needed ≥ 9 of the 11 NEXUS mosaic-edge targets
  called; 5 were, so no decision is read. Post hoc: the gate set was mis-specified (`forced` cut flags are OR'ed
  over epochs the proxy already calls uncovered); all 4 "no other epoch measurable" targets are called. The
  `veto_on` exposures reproduce the committed limits exactly.
- **Post hoc, not a result:** 9–18 % of proxy-covered injection pairs are edge pairs; masking them gives veto-off
  exposure ×0.81–0.87 and veto-on ×0.75–1.22 of the unmasked, the swap gain ×1.80–3.37 (unmasked ×1.99–3.36).
- **Handoff:** re-freeze gate V on per-epoch `forced` stamp flags in proxy-covered epochs (targets and controls,
  both directions), then read the decision; if `over_counts`, add a weight-map coverage term before the swap.
## 2026-10-19: W3 dimming: D-039 persistence test on all 37 targets: 32 `on_sky`, 0 `persistence`
- **Why:** #378 handoff 1, under the frozen `results/dimming/persistence_run/PLAN.md`.
- **Result (`results/dimming/persistence_run/RESULT.md` "Continuation"):** MACS0416 complete and Abell 2744 epoch 1
  done: their 20 targets are all `on_sky`, each only in one epoch per field (MACS0416 `jw01208-o004` CANUCS,
  Abell 2744 `jw02561-o002`), the NEXUS `o014` pattern that `forced` explained as depth / footprint (#378).
  Controls 194 / 194 `on_sky`, 0 `persistence`, all at mosaic S/N 11–33 (fainter unmeasured).
- **Failed approach:** both fields in parallel shared the stream (about 150 MB/s; 1,920 `_cal` × 118 MB); Abell 2744
  epoch 2 (controls only) did not finish. Exposure tables over 1 MB are committed gzipped.
- **Handoff:** (1) `forced` + epoch depth / footprint test on the 20 targets; (2) reconsider the swap, since the
  persistence verdict removed none of the 37 targets.

## 2026-10-19: W3 dimming: NEXUS `o014` targets are mosaic-edge and catalogue-depth effects (0 survivors)
- **Why:** #377 handoff 1. Plan, rule (`summarise.explanation`, unit-tested) and target builder frozen first
  (`results/dimming/nexus_o014/PLAN.md`).
- **Result (`results/dimming/nexus_o014/RESULT.md`):** `forced` on the 12 NEXUS `on_sky` single-epoch vanish flags:
  0 survivors; 5 footprint / image quality, 7 catalogue depth or deblend (forced F200W S/N 4.1–28.2 in covering
  epochs). 11 / 12 lie at or beyond the other epochs' mosaic edges (sheet looked at); `o014` is about 1.5× deeper
  than six of the other seven epochs (control forced errors).
- **Failed requirement:** 8 / 300 controls flagged against the plan's ≤ 1 % (mis-set: the committed NEXUS run had
  10 / 300), so the run is not a calibrated null; the footprint reading uses coverage only.
- **Handoff:** finish MACS0416 e2–3 and Abell 2744 e1–2 persistence; check whether injections count mosaic-edge
  positions as covered before the D-039 swap; set the NEXUS control false-flag requirement.

## 2026-10-19: W3 dimming: D-039 persistence test on the single-epoch vanish flags (partial)
- **Why:** #376 handoff. Plan and rules frozen first (`results/dimming/persistence_run/PLAN.md`, rules as tested
  functions in `summarise.py`).
- **Result (`results/dimming/persistence_run/RESULT.md`):** NEXUS 17 targets (all in epoch `o014`): 12 `on_sky`,
  4 `inconclusive`, 1 `undetected`, 0 `persistence`. Controls (partial): 61 / 61 monitored pairs `on_sky`, 0
  `persistence` (S/N 10–50). No swap decision from the partial set; no flag is interpreted.
- **Deviations / failed approaches:** NEXUS ran without controls (I/O: each `_cal` open streams several MB);
  MACS0416 and Abell 2744 unfinished (their 20 targets untested); `pkill -f` killed the calling shell.
- **Handoff:** (1) `forced` on the 12 NEXUS `on_sky` targets, `o014` depth/footprint test first (its F200W
  catalogue is 65 MB against 12–27 MB); (2) finish MACS0416 e2–3, Abell 2744 e1–2; (3) then the swap.

## 2026-10-19: W3 dimming: the D-039 persistence test in place of `single_epoch` is worth building (scoping)
- **Why:** #375 handoff, D-052 "Revisit if". Plan and decision rule frozen first
  (`results/dimming/persistence_scope/PLAN.md`); screen code and thresholds unchanged.
- **Result (`results/dimming/persistence_scope/RESULT.md`):** with the veto on, the committed limits of all three
  fields are reproduced exactly. Workload: 37 compact single-epoch vanish flags (12 / 8 / 17 in MACS0416 /
  Abell 2744 / NEXUS). Value (simulated what-if, veto off, ρ = 0.1): joint exposure ×2.0–3.4 by t_E
  (Abell 2744 ×17–53); 100 % dimming recovered 240 → 680, 20 → 1,238, 1,140 → 2,779. Rule met: build the swap.
- **Limit of the reading:** an upper bound; it assumes the persistence test calls every real full vanish `on_sky`
  (two clean exposure detections at S/N ≥ 5), which the faint bins will not reach.
- **Failed route:** VizieR timed out; the Gaia mask came from the ESA Gaia TAP (same cone; reproduction exact).
- **Handoff:** (1) persistence `on_sky` efficiency vs mosaic S/N on monitored sources; (2) `persistence_check.py`
  on the 37 flags; (3) then swap the veto in `efficiency_table` and re-run `combine`.

## 2026-10-19: W3 dimming: chromatic veto folded into `forced`; weekly network test failure is upstream
- **Change:** `dimming_screen.py forced` applies the D-052 addendum c chromatic veto (simultaneous F444W below
  F200W / 20 at 3σ in some epoch) before `survives_artefact_tests` (D-052 addendum e, unit-tested). No field
  re-run: injections do not pass through `forced` and an achromatic W3 event cannot meet the veto, so the joint
  headline stands as written.
- **Issue #374 (weekly network tests):** 3 of 1,604 failed, all connection errors (MAST `RemoteDisconnected` twice, NED
  `ConnectTimeout`); the run took 24 min against 5 min on 2026-10-12. MAST API timeouts were also seen in the
  13:12Z run. Treated as upstream; no code change. Re-running the job from the cloud session is refused (403).
- **Handoff:** D-039 persistence test in place of the single-epoch veto for vanish flags; JADES / new NEXUS epochs.

## 2026-10-19: W3 dimming: MACS0416 regenerated (reproduces D-052); joint three-field `combine` gives the per-deg² headline
- **Why:** #371 / #369 handoff. Plan and a computable reproduction gate frozen first
  (`results/dimming/macs0416_regen/PLAN.md`, `scripts/dimming_repro_gate.py` + unit test).
- **Result (`results/dimming/macs0416_regen/RESULT.md`):** screen identical to D-052 (854 / 358 / 10 compact);
  forced calibrated, 1 confirmed (the saturated star d03349, cutout tests remove it), 0 survivors, 0 / 300 controls
  flagged; exposures −3.7 % to +0.7 % of D-052 (gate passed).
- **Joint headline** (`limits_combined.ecsv`, ρ = 0.1): < 0.44 / 0.11 / 0.043 / 0.029 / 0.021 / 0.016 per source per yr
  and < 3.0e3 / 776 / 295 / 201 / 157 / 118 per deg² per yr at t_E = 0.01 / 0.03 / 0.1 / 0.3 / 1 / 3 yr.
- **Failed approach / deviation:** `fetch` via the MAST API timed out (3 tries); catalogues read from S3 `cloud_uri`,
  all 9 sha256-identical to the committed manifest. Forced noise scale differs from D-052's offline re-calibration
  (cause not investigated).
- **Handoff:** fold `chromatic_veto` into `forced` and re-run the three fields' injections; D-039 persistence test
  for vanish flags.

## 2026-10-19: W3 ZTF v13: edge-duration rule passes validation; 2,000 groups searched, 0 vetted survivors, no image-confirmed dimming
- **New rule:** one W3 vetting rule replaced. The intermediate-point count becomes edge duration in days, allowed up to
  0.25 × the run span. The 0.25 comes from the W3 model only (99th percentile at ρ 0.1, blend 0.7). It was frozen
  before any comparison (`results/w3_ztf/v13/`).
- **Development set** (same events and noise; not a validation):
  - recovered 1,355 → 1,517 of 2,000;
  - the failing cell 84 → 148;
  - 166 of 202 sharp-edge losses kept, 4 earlier recoveries lost;
  - fade control 4 → 9 of 200.
- **Validation** on 500 never-read groups with new seeds: **passed**.
  - cells 0.64–0.87;
  - fade 17/200 (8.5 %, limit 10 %), other controls 0;
  - 0 real survivors.
  - Same area and exposures as the development set, so not an independent-area validation.
- **Search of 2,000 groups:** 96 flagged runs in 6 groups, **0 pass vetting**. Image check of 5 groups (50 cutouts):
  all 17 "credible dimming" non-detections have a dark detector column within 2″ of the source, against 0 of 20
  detections (post hoc check). That is consistent with a data problem. One group is pending. **No image-confirmed dimming.**
- **Handoff:** W3 / ZTF is paused. The fade-control margin (8.5 % vs 10 %) is the known weak point of the new rule.
## 2026-10-19: W3 dimming: NEXUS survivors vetted at exposure level; 0 W3 events, three-field headline stands
- **Why:** #369 handoff (its headline was conditional on 5 by-eye survivors). Plan frozen first
  (`results/dimming/nexus_vet/PLAN.md`).
- **New:** `scripts/dimming_exposure_check.py`: fixed-aperture flux, JUMP / DO_NOT_USE counts and stamps on every
  level-2 `_cal` exposure covering a flagged point; `chromatic_veto` (post hoc, unit-tested).
- **Result (`results/dimming/nexus_vet/RESULT.md`, `vetting.json`):**
  - d53823 is in one of two dithers (93.6 µJy, 60 JUMP pixels; 0.0003 in the other).
  - d60156 and d79928 are covered by one exposure each, are JUMP-flagged, and fail the chromatic veto
    (simultaneous F444W < F200W / 20 at 3σ).
  - d73390's F200W variation is not reproduced on `_cal` (min / max 0.865 against 2.03 in the i2d forced
    photometry).
  - d79956 is a brightening in both bands, a real sky source (SIMBAD none; TNS 403, NED timeout).
  - Controls show the same class: 3 covered single-epoch control points are single-exposure, JUMP-flagged events.
- **Consequence:** 0 W3 events; the three-field headline holds: 0.020 per source per yr at t_E = 1 yr and 0.029 at
  0.3 yr (docs/exotic_limits.md, D-052 addendum c).
- **Deviations:** the chromatic veto is post hoc. The nearby-galaxy comparison for d73390 was not run. 6 faint flagged
  controls were not examined at exposure level.
- **Handoff:** MACS0416 `forced --workers` regeneration, then a joint `combine` for the per-deg² headline. Fold
  `chromatic_veto` into `dimming_screen.py forced` and re-run injections before quoting a limit that uses it in
  the chain.

## 2026-10-19: W3 dimming: NEXUS forced stage calibrated; 5 artefact-test survivors, none a W3 dimming by eye; headline ×2.6–6.2 tighter if they hold
- **Why:** handoff of #367 (NEXUS was the one uncalibrated field that could move the headline). Plan frozen first
  (`results/dimming/nexus_calib/PLAN.md`).
- **New:** `dimming_screen.py forced --workers N` reads the (band, epoch) images concurrently. Validated before use:
  Abell 2744 summary identical, 666 → 236 s (`workers_validation.json`).
- **Result (`results/dimming/nexus_calib/RESULT.md`):** screen reproduces D-052 (3,793 / 1,051); `forced` calibrated
  (noise 1.91 / 2.57, inflation 1.00 / 2.06); 32 confirmed, 5 survive the artefact tests, 10 / 300 controls flagged.
  Survivors looked at (`survivors_sheet.png`): three single-band single-epoch F200W points, an extended-nucleus
  F200W-only variation (WISE source), an SN-like brightening in both bands. None is a W3 dimming (by eye, post hoc).
- **Limits:** W3 efficiency 0.026–0.218 (ρ = 0.1). Three-field headline, conditional on the survivors: 0.020 per
  source per yr at t_E = 1 yr (was 0.053), 0.029 at 0.3 yr (was 0.14) (`headline.json`).
- **Deviation:** `/vet-candidate` on the survivors did not run in this cycle (time); flagged controls not examined.
- **Handoff:** vet the 5 survivors (TNS for d79956) and look at the 10 flagged controls; then MACS0416 `forced
  --workers` and `combine`; update docs/exotic_limits.md once the survivors are vetted.

## 2026-10-19: W3 ZTF v12: new-field batch area Npix 2382 fails validation (ρ 0.1, blend 0.7, t_E 30 d at 0.42); search not executed
- **Setup:** plan, dedupe list (4,072 earlier groups) and candidates were fixed before any read
  (`results/w3_ztf/v12/`).
- **Area check (metadata):** of 5 candidates, 4 qualify. 2382 (0.6965) and 8170 (0.6615) share no field with
  earlier samples. Their partitions need 4.4 GB together, so the budget rule kept 2382 only.
- **Npix 2382:** 3,000 new groups, 500 calibration and 2,500 search. 9 of 10 cells reach ≥ 0.5, but
  ρ 0.1 / blend 0.7 / t_E 30 d recovers 84/200.
  - Of the 87 flagged injections lost in that cell, 80 fail first on the frozen sharp-edge test (post hoc trace).
    Sampling is not the limit: 171/200 are flagged.
  - Controls ≤ 2 %; 0 calibration survivors.
- **Not executed:** the 2,500 search groups. 8170 was not read. No threshold changed and no retry.
- **Handoff:** W3 / ZTF is paused again.
  - In the one validated area, the failing cell lost most flagged injections at the sharp-edge test (80 of 87, post
    hoc). A link to cadence is a hypothesis; it was not tested.
  - Another area under the same rules may pass or fail; it would not change the method. Changing the test is a method
    change that needs the owner.
## 2026-10-19: W3 dimming: Abell 2744 forced stage calibrated (300 controls); still null; headline 5–11 % tighter
- **Why:** D-052 "Revisit if" holds (S3 byte-range jobs have worked since 10-08); Abell 2744 and NEXUS were never
  calibrated. Plan frozen first (`results/dimming/abell2744_calib/PLAN.md`); code unchanged.
- **Result (`results/dimming/abell2744_calib/RESULT.md`):** screen reproduces D-052 (530 / 32 flags); `forced`
  calibrated on the o002–o006 pair (247 / 256 controls); 0 of 32 flags confirmed, 0 controls flagged. Noise scale
  4.05 / 7.21 and F444W inflation 3.60 (higher than MACS0416; unexplained).
- **Limits:** calibrated W3 efficiency 0.000–0.013 (the uncalibrated values were 4–7× too high); headline
  per-source rate 0.053 per source per yr at t_E = 1 yr (was 0.056), 5–11 % tighter over t_E.
- **Handoff:** NEXUS `forced` with ≥ 300 controls next (the field that could move the headline), then a joint
  `combine` for the per-deg² headline.

## 2026-10-19: W3 ZTF v11: area chosen by observing conditions (Npix 3839) passes validation; 488 search groups, 0 flags
- **Records fixed first** (`results/w3_ztf/v10/RESULT.md` addendum):
  - v10's 711 vs v6's 703 differs only in the noise realisation (per-expid seeds) on the same events; the re-read inputs have the same
    row counts.
  - +161 compares the same events, code and noise with and without the psfcat fill.
  - The direction of the 261 dropped points is not verified.
- **Area choice:**
  - Metadata only (`results/w3_ztf/v11/obs_conditions.json`): the worst-cell necessary-sampling fraction is 0.687,
    0.6855 and 0.7025 for Npix 3837, 3838 and 3839, with seasonal gaps kept.
  - 3839 was chosen. Its new 1,000-group sample excludes the v1–v4 samples.
  - The series hold a median of 98 % of the official exposures.
- **Validation passed** (frozen v6 rule): cells 0.615–0.855; controls ≤ 4 %; 0 calibration flags.
- **Search:** one search of the 488 groups found **0 flagged runs**, so no image check was needed. This is not an
  independent-area validation (same fields as v1–v5), and no limit is derived.
- **Handoff:** the W3 / ZTF DR24 unit is paused. No follow-on batch without the owner.

## 2026-10-19: TASKS sync: two stale "Next" items were already done
- The halo-phot elongation gate and its `fluxratios --halo-phot --mu-samples 100` run (D-032 addenda 2026-10-13) and
  the no-injection control of the off-arc vetoed positions (`results/transients/veto_control/RESULT.md`, 2026-10-16:
  mixed) still read as open in TASKS.md; now struck through with their results.
- **Handoff:** every open lensing line waits on an owner decision (off-arc efficiency, #199, #237, #279, X4 budget)
  or is optional low-value (VENUS/Bullet `arcs` without photo-z, critical-curve curvature). No new unit started.

## 2026-10-19: Review-list h039 (SMACS) and h005 (Sunrise o052): frozen rule inconclusive; post hoc within control scatter
- **Why:** the two open by-eye artifact calls of `results/transients/review_list/RESULT.md`. Plan and rule frozen
  first (`results/transients/review_list/vet_h039_h005/PLAN.md`).
- **New:** `scripts/review_pair_rule.py` (+ tests; written after the run, implementing the frozen text: deviation).
- **Result (`vet_h039_h005/RESULT.md`, `outcome.json`):** both **inconclusive** (one band ≥ 2σ each): h039 F150W
  +37.2 ± 14.7 nJy (2.53σ), F444W 1.94σ; h005 F444W −46.2 ± 6.6 nJy (−7.01σ), F150W −0.59σ.
- **Post hoc:** 40 matched compact controls per entry: |z_cal| ≤ 1.17, control tail fractions ≥ 0.375, so neither
  changes beyond control scatter. Stamps looked at: no visible change. Closed post hoc; not candidates; no lensing
  prediction tested (both off the arc mask and catalogued images).
- **Handoff:** the review list has no open entries left. The arc-box line still waits on the owner's off-arc
  efficiency choice (TASKS, Two-epoch search).

## 2026-10-19: AT 2024jfz z_s 1.55–1.70: PSF-matched difference untestable (star core residual); post hoc no counter-image beyond 0.35″
- **Why:** handoff of #361 (the z_s 1.55–1.70 rows of #360 were undetermined: a cross-instrument residual of a
  static source). Plan and rule frozen first (`results/transients/smacs_at2024jfz/psfmatch/PLAN.md`);
  `outcome_psfmatch` unit-tested before the run.
- **New:** `scripts/smacs_at2024jfz_psfmatch.py` (+ tests): T resampled to E's grid, `arc_diff.kernel_fit` kernel
  with the predictions and TNS masked, D = E − K * T, injection through the whole chain.
- **Result (`psfmatch/RESULT.md`):** frozen outcome **untestable** in all four rows: control passes (D at TNS
  228.6 nJy), injections pass, but the subtraction gate fails (D −131.9 nJy at the source core; thresholds
  96.9–99.7 nJy).
- **Post hoc:** the source is star-like (spikes in T, by eye); outside 0.35″ of it the disc maxima are 9.9–45.8 nJy,
  "absent" under the same rule in every row. A counter-image within ≈ 0.35″ of the star stays untested.
- **Handoff:** the counter-image line of AT 2024jfz is done to the depth these epochs allow (z_s 1.35–2.50 under the
  best ICLv2 model; z_s 1.55–1.70 only post hoc). Remaining deciders: a spectrum at the position or a new epoch.
  Not a candidate.

## 2026-10-19: AT 2024jfz host redshift: no catalogued host within 1″; frozen outcome untested
- **Why:** handoff of #360 (a host z decides which counter-image window applies). Plan and rule frozen first
  (`results/transients/smacs_at2024jfz/host_z/PLAN.md`); `classify` / `pick_host` unit-tested.
- **Result (`host_z/RESULT.md`):** no DJA v7.4 source within 1.0″ and no Caminha+22 MUSE source within 3″ of the TNS
  position: outcome **untested**, host z unknown.
- **Post hoc:** the nearest DJA source (1.632″, d / r_half 7.79) is image 6.1 of system 6, eazy z 1.597–1.634, inside
  the undetermined window 1.55–1.70. Faint template flux at the position (31 nJy, #360) sits on a bright vertical
  band, so a blended host is not excluded.
- **Handoff:** if pursued, a PSF-matched difference at the z_s 1.55–1.70 track or a spectrum at the position. Not a
  candidate.
## 2026-10-19: W3 ZTF v10: psfcat in the W3 chain raises recovery by 161 of 2,000 same events; 8 of 10 cells stay below 0.5; search not executed
- Plan and fill set fixed before any psfcat read (`results/w3_ztf/v10/PLAN.md`). The fill set has 724 exposures
  where DR24 has no detection of any control star; 32 of 33 field / quadrant / filter combinations pass the v9
  overlap test (672_31_2 has 3 pairs and was not filled). In total, 790 files (183.6 MB) were downloaded once.
- The merge adds 32,643 r-band and 13,103 g-band epochs to the calibration series. DR24 is never overwritten, and a
  missing psfcat row stays unknown.
- Same v6 events (exact replay): recovered 711 → 872 (v6 stored 703). The main gain is at the MIN_BRACKET stage
  (289 → 171). Only 2 of 10 cells reach 0.5 (124 and 102 of 200).
- Controls (fade 16/200) and burden (0 survivors) pass, but the frozen rule fails, so the **539-group search was not
  executed**.
- Of the 1,128 events still lost:
  - 602 have no dim run in the umbra, 527 of them with fewer than 3 official exposures there;
  - 86 lack official exposures for the bracket;
  - 128 fail vetting;
  - 85 have ≥ 20 official r-band exposures on both sides, but fewer than 20 non-dim series epochs on a side.
- **Handoff:** paused. No threshold change, no new sample, no follow-on batch without the owner
  (`results/w3_ztf/v10/RESULT.md`).

## 2026-10-19: AT 2024jfz: no counter-image in NIRISS 4368 F150W at z_s 1.35–1.40; the transient is still visible at +116 d
- **Why:** handoff of #358 (the only archival epoch matching the counter-image timing, if z_s ≈ 1.35–1.40). Plan
  frozen first (`results/transients/smacs_at2024jfz/niriss4368/PLAN.md`); rule `outcome` unit-tested before the run.
- **New:** `scripts/smacs_at2024jfz_niriss.py` (+ tests): NIRISS 4368 epoch vs the ERO NIRCam F150W template, S3
  byte-range boxes, injection control.
- **Result (derived, `RESULT.md`):** frozen outcome **absent**: max Δ 9.5 nJy (1.0σ) over 119 grid points within
  0.5″ of the track, against T_ap 271 nJy; injections 6 / 6 recovered. AT 2024jfz itself is still in E at 254.7 ± 5.6
  nJy (+116.1 d; template 31.3 ± 3.2).
- **Post hoc:** under a single-peaked light curve, nearby counter-images are not seen for z_s 1.35–1.50 and
  1.75–2.50 (21 rows, max Δ ≤ 40.9 vs thresholds ≥ 93.5 nJy; expected counter-images injected and recovered in all
  25 rows). z_s 1.55–1.70 is undetermined (tested rule `classify_flag`): the flags sit on the wing of a static compact
  source (centroids agree to 0.014″; flux change fraction 0.0266 across instruments).
- **Review fixes:** post hoc injection gate, `classify_flag` replaces a by-eye reclassification, off-footprint and
  NaN rows return "untestable", the epoch is a checked constant.
- **Handoff:** the AT 2024jfz counter-image line is closed except z_s 1.55–1.70 (needs a same-instrument epoch or
  a PSF-matched difference) and z_s outside 1.35–2.5. A host redshift would decide which applies. Not a candidate.

## 2026-10-19: AT 2024jfz (SMACS 0723): counter-images not testable in the JWST epochs for z_s ≤ 2.5 under Mahler+22 ICLv2
- **Why:** open TASKS item (SMACS arc `arc_diff`, h000 = AT 2024jfz, 1.81″ from image 6.1): does the cluster model
  predict counter-images that existing epochs could test? Plan frozen first (`results/transients/smacs_at2024jfz/PLAN.md`).
- **New:** `scripts/smacs_at2024jfz.py` (+ tests): images by `lensmodel.find_images`, Fermat delays from line integrals
  of the analytic deflection (SIS and path-independence checks pass; real-model path difference 1.5 × 10⁻¹³), frozen
  rule `testable`.
- **Result (model_prediction, `RESULT.md`):** frozen outcome "not testable" in the four NIRCam epochs for z_s 0.6–2.5;
  "testable" at z_s 4.0 only as the unresolved 0.087″ merging pair at the 2024 epoch itself (source on the critical
  curve; no resolved-pair measurement done). At system 6's model z (1.71) the counter-image 4.5″ away (1.88″ from 6.2)
  trails by +31.0 d (μ ratio −0.89), the far one led by 5,464 d. Best model only (no chain).
- **Review fixes:** next-window formula mirrored in PLAN.md, fixed (deviation); the path gate now withholds the
  outcome; delay factor tested against #308; epoch list and separations written by the script.
- **Post hoc:** NIRISS 4368 F150W (MJD 60558.0) covers the near counter-image's arrival only if z_s ≈ 1.35–1.40; HST
  WFPC2 11103 matches the far image's timing only if z_s ≈ 1.75–1.80 (depth not checked); footprints not checked.
- **Handoff:** optional next step: footprint check plus forced photometry of the NIRISS 4368 epoch at the
  z_s 1.35–1.40 positions (frozen plan first); a host redshift would decide which z_s applies. Not a candidate.

## 2026-10-19: E1 BAT–GBM control deficit: long lags behave as the shared-event displacement predicts; frozen rule undetermined
- **Why:** handoff of #356 (optional: the BAT–GBM deficit, D-074 addendum 6, with the shared-event test of
  addendum 9). Plan frozen first (`results/e1_swift/selfpair/PLAN.md`); rule `outcome` unit-tested before the run.
- **Result (derived, `results/e1_swift/selfpair/RESULT.md`):** frozen outcome "undetermined". Without the 476
  BAT bursts that have a GBM burst within 100 s: all-separation z −0.33 / −0.66 (1 h–1 d, 1–7 d), from
  −4.78 / −5.04; random drop keeps −5.83 / −5.31. The rule fails on 100 s–1 h (z +4.2): 25 same-direction pairs,
  23 within 0.1° (e.g. GRB 221009A at −3,197 s, GRB 130925A), read as joint GRBs with triggers 100 s–1 h apart.
  **Post hoc** 1 h variant reads "explained" but is circular in that cell (deviation, exploratory).
- **Review fixes:** GBM scrambled first so variants are paired; lag-bin windows only; the 1 h pair listing
  stored (`joint_1h_only_pairs`); wording narrowed. Numbers are from the re-run.
- **Handoff:** E1 waits on the CHIME uptime series (owner). Optional: a frozen joint-event rule (position match
  over > 100 s) for EP–GBM (addendum 7) and BAT–GBM.

## 2026-10-19: E1 DR2–ICECAT control deficit explained: the null displaces the 276 shared events
- **Why:** handoff of #354 (DR2–ICECAT wide deficit at 1 h–7 d, z −4.5 / −6.5, cause open). Plan frozen first
  (`results/e1_icetracks/selfpair/PLAN.md`); rule `outcome` unit-tested before the run.
- **Result (derived, `results/e1_icetracks/selfpair/RESULT.md`):** frozen outcome "explained". Without the
  276 DR2 tracks that are ICECAT alerts' own events: wide z −0.09 / −1.24 / +1.01 (100 s–1 h, 1 h–1 d, 1–7 d);
  without 276 random tracks: −1.27 / −4.63 / −6.98. The null mean falls by 122.38 / 450.22 pairs, the data by
  60 / 240; the null-only parts (62.38 / 210.22) are within 22 % / 11 % of the planned displacement estimate
  (≈ 80 / 190). D-074 addendum 9.
- **Consequence:** with shared events removed the jit null matches this same-detector channel (|z| ≤ 1.24);
  tested channels (no shared events) are unchanged; in long-lag wide cells shared events raise the null mean,
  lowering sensitivity to an excess there. The BAT–GBM deficit (addendum 6) is consistent with the same
  mechanism (not recomputed).
- **Review fixes:** z for zero-spread cells via `en.z_score`, scrambles chunked over all cores with an
  initializer; numbers above are from the re-run (first run: same outcome, not stored).
- **Handoff:** E1 waits on the CHIME uptime series (owner). Optional: recompute the BAT–GBM deficit with the
  expected displacement; the EP–GBM joint-event rule (addendum 7).

## 2026-10-18: E1 + IceTracks-DR2 (seventh node set, northern tracks): 35-cell family null; control passes
- **Why:** handoff of #353 (last open E1 node set). Plan frozen first (`results/e1_icetracks/PLAN.md`); data are
  the D-079 pinned DR2 files (fetched in 13 s, reduced cache only), other catalogues from `e1_swift.ecsv`.
- **Result (derived, `results/e1_icetracks/RESULT.md`):** 7,583 tracks (Dec > −5°, log10 E ≥ 4). Control:
  270 DR2–ICECAT same-direction pairs at 0–10 s, one-to-one, vs 0.0013. Family min DR2–CHIME 1–7 d same (35 vs
  26.51, p 0.065, × 35 = 1); pooled global p 0.79: **null**. DR2–GBM same at 0–100 s: 0 vs 0.47.
- **Post hoc:** 6 same-neutrino DR2–ICECAT pairs at 0–10 s fall in "wide" (reconstruction differences). Review
  found a DR2–ICECAT wide deficit at 1 h–7 d (z −4.5, −6.5); six distinct null variants leave it (not downtime, DR2 end,
  or one side's scramble); cause open. Review also fixed seed reproducibility (set order), so all numbers are
  from the re-run.
- **Handoff:** E1 node sets are complete; E1 waits on the CHIME uptime series (owner). Optional: the DR2–ICECAT deficit (e.g. lag
  curve around alert times, alerts split by realtime vs archival); f_astro per cut (D-079 revisit).

## 2026-10-18: E1 + Einstein Probe (sixth node set, from GCN Circulars): 18-cell family null; control passes
- **Why:** handoff of #351 (E1 open node sets: Einstein Probe). No public EP event table exists, so the table is
  parsed from the GCN Circulars JSON archive (`scripts/e1_ep.py build`, rules unit-tested; 5 / 5 random rows read
  against their circulars). Plan frozen first (`results/e1_ep/PLAN.md`). ICECAT-1, CHIME Cat 2 and the pinned GWTC
  end before EP starts, so only GBM and BAT channels run.
- **Result (derived, `results/e1_ep/RESULT.md`):** 231 EP transients; control 27 EP–GRB same-direction pairs at
  0–1 h vs 0.63. Family min EP–GBM 1 h–1 d same (27 vs 14.53, p 2.2 × 10⁻³, × 18 = 0.039), pooled global p 0.017:
  **null**. EP–EP: 95 % limits 1.3 × 10⁻² to 9.7 × 10⁻² dependent wide pairs per EP transient.
- **Post hoc / deviation:** 5 of the 27 min-cell pairs are one source twice (EP250702a = GRB 250702B–E; EP250919a,
  EP261007a). D-074 addendum 6 asks to drop joint detections first; the post hoc re-count does (26 vs 12.85,
  × 18 = 0.015), still above the rule. `jitday` dropped (equals `jit` here). Failed approaches: `control_sum`
  mixed axes on the null ensemble; the parser took observation starts as onsets; both fixed and re-run.
- **Handoff:** E1 open node set: IceTracks-DR2. Optional: a joint-event rule by name/position (not |lag| < 1 h)
  for EP–GBM, and a time-convention check of EP onsets vs GBM for the long-lag same cells.

## 2026-10-18: E1 + Swift BAT GRBs (fifth node set): 35-cell family null; BAT–GBM control passes
- **Why:** TASKS Now 0 (E1) lists Swift as an open node set; every other open line waits on the owner or is
  optional (2026-10-18 15:08Z queue check). Plan frozen first (`results/e1_swift/PLAN.md`); rules
  `control_passes` / `outcome` unit-tested before the run (`scripts/e1_swift.py`, `tests/test_e1_swift.py`).
- **Data:** HEASARC `swiftgrbba` (current to 2026-10-07; `swiftgrb` stops in 2012), 1,635 on-board BAT triggers;
  the four D-074 catalogues re-pinned in `data/manifests/e1_swift.ecsv` (the live `fermigbrst` moved since D-074).
- **Result (derived, `results/e1_swift/RESULT.md`):** control 466 BAT–GBM same-direction pairs at 0–100 s vs 0.10
  expected (passes). Family: min cell BAT–CHIME 10–100 s wide, analytic p 0.047 (× 35 = 1), pooled global p 0.54:
  **null**. 95 % limits per anchor, e.g. ≤ 1.8 × 10⁻³ dependent wide BAT–BAT pairs per burst at ≤ 100 s,
  ≤ 3.3 × 10⁻³ BAT–ICECAT at ≤ 100 s (`limits.ecsv`).
- **Post hoc (control channel only):** 8 same-GRB pairs land in "wide" through the 0.05° σ floor; a BAT–GBM deficit
  at 1 h–4 d (1 h–1 d z −4.9) is in all 19 years, survives a Sun-frame null and vanishes when the 466 joint bursts
  are removed (−0.5σ); its mechanism is not determined (`scripts/e1_swift_diag.py`, four JSONs).
- **Handoff:** E1 open node sets: IceTracks-DR2 (1.6 M events; would need a ghost-pair-style reduction, D-079),
  Einstein Probe (no public event table found yet; not searched this run).

## 2026-10-18: halo-subtracted flux ratios on Abell 370 (CANUCS, per-system rms gate): 2 images testable, no anomaly
- **Why:** fifth cluster for the D-032 flux-ratio line (mission: flux ratios against published models). The four
  usable Lenstool models (SMACS, El Gordo, Abell 2744, MACS0416) were done; `abell370-canucs`' list is gated off
  (D-044). Plan frozen first (`results/halo_phot/abell370/PLAN.md`, with the pre-run deviation).
- **New:** `lens_consistency.systems_passing_rms` / `gated_systems` and `--gate-imageplane` / `--gate-max-rms` on
  `halo_phot.py` and `fluxratios` (+ tests): a gated list opens only for systems with every image solved and
  image-plane rms ≤ 0.5″ (ASSUMPTION). Abell 370: 27 / 45 systems, 64 / 115 images.
- **Result (derived):** 2 images tested (system 9; F150W and F444W), residuals 0.09–0.23 mag, no `flux_outlier`,
  no colour outlier; `flux_tension` untested (too few images). Injections (simulated): a −1 mag change recovered
  in 1 / 2 targets, +1 mag in 0 / 2. Stamps looked at. **No anomaly; almost no power** (D-032 addendum).
- **Handoff:** the halo-flux line now covers five clusters; no further cluster has a usable Lenstool par + list.
  More power needs a gate that keeps resolved images (a surface-brightness test, D-032) or new image-plane models.

## 2026-10-18: `arcs` on MACS J0308.9+2645 (RELICS maps, RELICS BPZ): the S1063 anti excess does not replicate (1 vs 0.31, P 0.27)
- **Why:** next field of the S1063 replication tally (handoff of #346). Plan frozen first
  (`results/arcs/macs0308-relics/PLAN.md`); F200W catalogue from program 5293 o005 (1,578 s; chosen over 6882 o015 by
  coverage only, 705 vs 640 S/N ≥ 10 rows within 50″); photo-z RELICS BPZ through the SPT0615 conversion
  (95 % interval as z160–z840, ASSUMPTION; JWST − BPZ offset +0.34″/−0.10″ removed). z_lens 0.356 (Acebron et al.
  2018, Table 1). Exploratory.
- **New:** models `macs0308-relics-glafic` (v2) / `macs0308-relics-zitrin` (LTM-Gauss v1), both pass `validate`;
  `scripts/arcs_macs0308.py` (+ tests, reuses `arcs_spt0615`), `scripts/arcs_macs0308_sheet.py` (F410M as second
  band; the program has no F444W).
- **Result (derived; `RESULT.md`):** GLAFIC 17 / 21 aligned (control passes), anti 1 vs 0.309, P 0.266 → **frozen
  outcome "does not replicate"**; Zitrin 15 / 18, anti 1 vs 0.39, P 0.32 (same source). The anti (2157, m 20.6,
  z_phot 0.76) lies where the predicted axis flips between z = 1 and 2 (82° vs 8° offset); its class rests on BPZ
  z < 1. Sheets looked at. Not a candidate.
- **Handoff:** S1063 tally: MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no result, WHL0137 no,
  RXC J0600 no, SPT0615 no result, MACS0308 no. Four "no", one explained, three "no result": nothing supports the
  S1063 excess beyond S1063 itself. Remaining routes are optional (VENUS clusters without photo-z; Bullet).

## 2026-10-18: `arcs` on SPT-CL J0615−5746 (RELICS maps, RELICS BPZ photo-z): no result, both controls fail
- **Why:** one more independent field for the S1063 anti-excess tally. Plan frozen first
  (`results/arcs/spt0615-relics/PLAN.md`, which also records the field survey below). F200W catalogue from program
  4212 o001; photo-z from the RELICS BPZ catalogue (no DJA table exists; 95 % interval used as z160–z840,
  ASSUMPTION; JWST − HST offset +0.31″/−0.27″ removed). Exploratory.
- **New:** models `spt0615-relics-glafic` (v2) / `spt0615-relics-lenstool` (v1), both pass `validate`;
  `scripts/arcs_spt0615.py` (+ tests), `scripts/arcs_spt0615_sheet.py`.
- **Result (derived; `RESULT.md`):** strong-shear background rows 7 (GLAFIC: 3 aligned, 2 anti) and 4 (Lenstool:
  1 aligned, 3 anti). Both controls fail (43 %, 25 % < 70 %) → **frozen outcome "no result"**; the P values (0.0065,
  0.00034) decide nothing. Sheets looked at: Lenstool anti 2681 sits at g_min 4.84 (critical-curve flip region; 0.67
  in GLAFIC); 2669 has F200W striping across it; 2773 is faint. No candidate.
- **Field survey (so it is not repeated):** DJA v7 photo-z exists for only two unrun lensing clusters
  (RCS2 J0327, MACS J0138), neither with public maps found. The LAM Strong Lensing Cluster Atlas
  (data.lam.fr/sl-cluster-atlas; ANIS API `server/search/sl-cluster-atlas/{model,map_model}` with cookie
  `Yogsototh_opens_the_door=1`) serves 17 Lenstool model tarballs; of those clusters only the Bullet has deep JWST
  F200W (program 4598, no public photo-z found); VENUS (6882) visits are 1,245 s. SGAS HLSP models give only κ and
  |γ| (no shear direction).
- **Handoff:** S1063 tally: MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no result, WHL0137 no,
  RXC J0600 no, SPT0615 no result. Remaining routes: MACS0308 (RELICS GLAFIC + Zitrin maps, RELICS BPZ, JWST ≤
  1,578 s); Bullet (LAM Lenstool model) needs a photo-z source.

## 2026-10-18: `arcs` on RXC J0600−2007, RELICS maps: the S1063 anti excess does not replicate (1 vs 0.20, P 0.18)
- **Why:** the S1063 replication tally needs fields never used to tune `arcs`. Correction to the 2026-10-17 handoff:
  RXC J0600 does have public maps (RELICS `rxc0600m20`: GLAFIC v3, Lenstool v1). Plan frozen first
  (`results/arcs/rxc0600-relics/PLAN.md`); F200W catalogue from program 6796 o010, DJA v7.2 photo-z.
- **New:** models `rxc0600-relics-glafic` / `rxc0600-relics-lenstool` (sha256-pinned; both pass `validate`);
  `scripts/arcs_rxc0600.py`, `scripts/arcs_rxc0600_sheet.py`.
- **Result (derived; `RESULT.md`):** GLAFIC 11 / 12 aligned (control passes), anti 1 vs 0.203, P 0.184 → **frozen
  outcome "does not replicate"**. Lenstool fails its control (12 / 18, 67 %); its 3 vs 0.499 (P 0.014) decides
  nothing under the rule. The GLAFIC anti (581, m 21.2, z_phot 0.70, offset 63.6°) is a bright edge-on-looking disc
  with the same axis in F200W and F444W (sheets looked at); in Lenstool it sits at g_min 1.19. Not a candidate.
- **Handoff:** S1063 tally: MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no result, WHL0137 no,
  RXC J0600 no. Further fields with public maps and JWST (map survey 2026-10-18): SPT0615, MACS0308 (RELICS), Abell
  383, MACS1206, MACS1931 (CLASH), many VENUS (6882) clusters; none has a DJA photo-z catalogue yet.

## 2026-10-18: S2 with LS DR10 z < 22 galaxies: lensing control not detected (1.1σ); S2 paused (D-070 addendum 2)
- Frozen plan `results/s2_flat_kernel/dr10/PLAN.md`; `scripts/s2_flat_kernel.py --survey dr10 --mag-z-max 22` (new
  `--fit-mag-z-max`, photo-z gate `photoz_gate`). Same DES-SN5YR SNe as the DR9 run, so exploratory.
- 116,190 DR10 galaxies (2.5× DR9 z < 21). Gate Q passed (21–22 mag: σ_NMAD 0.035, outliers 3.1 %, 2,021 z_spec).
- **Gate C failed:** γ_L = −0.0145 ± 0.0129 (1.13σ, scramble p 0.25) vs DR9 −0.0183 ± 0.0110 (1.67σ); post hoc
  DR10 z < 21 gives −0.0098 ± 0.0115. The deeper column raises the error; λ_L 0.60 → 0.65.
- Flat term α = 2: γ_F = −0.0011 ± 0.0031; computed bound 0.0076 not adopted (control failed); the quoted S2 limit
  stays γ < 0.019. α = 1 kernel-degenerate (corr 0.991).
- **Failed approach:** a deeper LS photo-z column as the S2 positive control.
- **Handoff:** S2 paused; reopen only with DES Y3 Gold or a spec-z / deeper column and the full covariance.

## 2026-10-18: Upkeep: `docs/state/pending.md` synced with the open needs-human PRs
- Added rows for #199 (Abell 370 1565, parked), #237 (o052 / SMACS-VENUS grids; SN Atalanta) and #279 (five-field
  clump-pair census); #273 moved to a "merged since" note. Other rows' heads checked: unchanged.
- **Queue check (handoff):** no agent PR awaits merge; 18 await the owner. The recent lines are paused on owner
  calls: W3 ZTF (v4/v5), W1 metacal R (PSF-limited; reopen with a validated drizzled PSF or a star-rich field),
  MOA gb13 (#145), S1063 spectroscopy (116.28VK.001). Remaining TASKS items are optional or low-value (W1 1 × 10¹²
  M☉ grid ≈ 30–45× T&A; G-dependent external spike cap). No new search was started.

## 2026-10-19: W3 ZTF v9: official psfcat catalogues fill the field 672 gap for 3 calibration stars (overlap test passed)
- psfcat (IRSA IBE, per exposure and quadrant) exists and is readable for all 72 files requested. Its `mag` is
  instrumental, so MAGZP is added. Labelled deviation: the first run omitted it.
- Overlap with DR24: 13 pairs, pooled median Δ −0.015 mag. Per-star offsets −0.015, −0.015 and +0.020 (range −0.016
  to +0.030). Passes the frozen test. This shows consistency only: DR24 is built from the same PSF photometry.
- Gap fill (60 of 63 candidate exposures): strict usable gap observations rise from 1 per star to 28, 60 and 31.
  All 55 missing targets lie outside the footprint (52) or inside its 10″ margin (3).
- ZFPS not needed for these stars; difference images exist for 5 of the 6 checked.
- One cell's #350 cases would need ≤ 533 files (≤ 114 MB, about 13 min).
- **Handoff:** paused until the owner authorizes a psfcat data path in the W3 chain and a re-run of the calibration
  (`results/w3_ztf/v9/RESULT.md`).

## 2026-10-18: W3 ZTF v8: field 672 gap exposures absent from DR24 in both HATS and API; image fill fails its control; paused
- Fixed sample of 13 r-band objectids (Npix 7134). HATS and the IRSA light-curve API agree exactly on detections in
  the gap. In field 672, IRSA lists 110 covering exposures in the gap (64 with infobits 0) against 10 DR24
  detections. The release notes say DR24 does not include every field and exposure. No newer release is on IRSA's S3.
  The forced-photometry service needs an account, so it was not used (`results/w3_ztf/v8/`).
- Implementation fix: the exposure mid-time now uses `exptime` (299–300 s private exposures missed the match by
  134.5 s), and single-exposure matching is fixed. Regression test added. No stored result changes: every non-30-s
  exposure has infobits ≠ 0.
- Image trial (3 stars, 36 cutouts, 2.51 MB): the star is present in all 24 gap exposures (0.62–1.16 × its controls).
  The method fails its control: 0.54–0.75 × the DR24 flux at controls, no field stars found.
- Filling the 49 bracket cases of one cell would need about 530 star × exposures (about 30 min, about 37 MB).
- **Handoff:** paused; reopen conditions in `results/w3_ztf/v8/RESULT.md`.

## 2026-10-18: W3 ZTF v7: the v4→v6 recovery drop is mostly missing catalogue epochs (2022-10 to 2023-10), not a bug
- Post hoc stage trace (`results/w3_ztf/v7/`). It reproduces every stored count in both areas.
- Gap 756 of 2,000 injections: about 654–704 from pre-injection sampling eligibility (depending on the rate used),
  about 52–102 from pre-screen and vetting given eligibility (20 common-mode failures in the new area, 0 in the old).
- The 72 unexplained ρ 0.01, t_E 100 d cases all stop at MIN_BRACKET. 49 of them lack a post-event baseline that
  IRSA lists as official good exposures. Most new-area exposures from 2022-10 to 2023-10 have no DR24 catalogue
  detection; an IRSA image is listed for 1 of 2 distinct exposures checked.
- No implementation error changes the outcome; 2,600 unmatched 2023 detections are left open.
- **Handoff:** route paused. Reopen only with a later release covering those epochs, or owner-authorized image
  forced photometry.

## 2026-10-18: W3 ZTF v6: cross-sky validation failed (10 of 10 cells below 0.5); search group not read
- New area Npix 7134 (RA 184, Dec +33), chosen by a metadata rule; no ZTF field shared with v1–v5. Sets were fixed
  before reading: 533 calibration groups, 539 search groups, a control group (5,212 with light curves) (`results/w3_ztf/v6/PLAN.md`).
- The 10 calibrated cells recover 48–90/200 (0.24–0.45; 0.60–0.87 in v4). Controls pass vetting in ≤ 8/200. Real
  calibration light curves give 0 survivors. **Failed**, so the round stopped. The search group was never loaded
  (`source_usage.jsonl`).
- Post hoc (only ρ 0.01, blend 1 diagnosed): at t_E 30 d, 82 of 112 unflagged injections have fewer than 3 umbra
  nights (median 54.8 nights per year here). At t_E 100 d, 72 unflagged injections with ≥ 3 umbra nights are
  unexplained. The v4 cadence was not measured on the same basis.
  Reads: 386.7 MB.
- **Handoff:** the v4 capability did not reproduce in Npix 7134; route paused (`results/w3_ztf/v6/RESULT.md`).

## 2026-10-18: W3 ZTF v5: exploratory holdout search within the calibrated cells, 0 flags in 486 groups
- #339's failed verdict stands. This is a narrower, exploratory search with the #339 code unchanged; the plan was
  frozen first (`results/w3_ztf/v5/PLAN.md`). Capability is stated for the 10 injection cells at ≥ 0.5 only.
- Searched 486 holdout groups: 971 series, 1,438,841 series epochs. Result: 0 flagged runs, so no image check (0 MB).
  The holdout was not strictly blind: its light curves were downloaded in v1–v3 and used in aggregate comparison
  counts (`independence.json`).
- Post hoc functional check: the development half also gives 0 flags (1,520 under the v3 mapping).
- Reads: 1,024.8 MB compressed (`cost.json`).
- **Handoff:** no verified dimming; the route stays paused. No next batch without the owner (`results/w3_ztf/v5/RESULT.md`).

## 2026-10-18: W1 metacal R v3: empirical-PSF gate failed (2 usable Gaia stars); post hoc ePSF lowers R to 0.71 ± 0.17
- Frozen plan `results/w1_r_realmetacal/PLAN_v3.md`: ePSF = median of Gaia DR3 star stamps (17 ≤ G ≤ 21, RUWE < 1.4,
  5/6-parameter) from the same GOODS-N F200W mosaic; gate E needs ≥ 5 stars and FWHM 0.060–0.090″.
- **Gate E failed** (`results/w1_r_realmetacal/v3/RESULT.md`): 6 Gaia sources in the footprint, 2 usable (FWHM
  0.0782″ passes); v3 gives no R. Stamps looked at: clean stars with six-armed spikes, which the analytic PSF lacks.
- Post hoc, two-star ePSF: the simulated gate fails V1 (0.969 vs 1.634, tolerance 0.647); real tiles R = 0.707 ±
  0.169 vs analytic 1.006 ± 0.134 in the same run (19 tiles). The borrowed R = 0.414 stays; limits unchanged.
- **Failed approach:** Gaia-star ePSF in a high-latitude deep field (too few stars). A unit test caught a flat-core
  bug (plateau corner); fixed, outcome unchanged.
- **Handoff:** the metacal R route is PSF-model-limited at about ±0.3 and does not reach the 0.8 bar; pause it.
  Reopen only with a validated PSF (STPSF per exposure, drizzled) or a star-rich field.
## 2026-10-18: W3 ZTF v4: new-source validation failed (one W3 cell); footprint fix removes all flags; 0 dimming in 38 checked non-detections
- `scripts/w3_ztf.py` v4 (`--pix 3838`): non-detections only ≥ 10″ inside each exposure's quadrant footprint
  (IRSA corners, gnomonic after review), ambiguous groups dropped, one entry per expid; plan frozen before reading (`results/w3_ztf/v4/PLAN.md`).
- 1,000 new groups (Npix 3838; same fields and windows as v1–v3): 0 flagged runs (2,565 under the v3 mapping);
  controls pass vetting ≤ 9/200; W3 recovery 0.85/0.865/0.71/0.405 in the pass cells → **failed** (ρ 0.1,
  t_E 100 d; sharp-edge test, post hoc diagnostic). t_E 3 d 0.40–0.45.
- Images of the 5 flags the fix removed (post hoc, 44 cutouts, 3.10 MB): of 38 non-detections, 21 lie in a
  quadrant without the objectid (11 photometrically present), 17 are not covered or at an edge, 0 show dimming.
  Archive reads ≤ 1.42 GB (file sizes, `cost.json`).
- **Handoff:** paused; no expansion without the owner (`results/w3_ztf/v4/RESULT.md`).
## 2026-10-18: W1 real-image metacal R v2: 1.056 ± 0.156 on 18 GOODS-N tiles, still "conservative" (D-105 addendum)
- Frozen plan `results/w1_r_realmetacal/PLAN_v2.md`: noise-filled mask with a 16-px source pad, PSF σ floor
  (0.97 px), unique matching, a tile gate (raw PSF σ below the floor or < ½ median detections), all tiles, tile
  bootstrap. Simulated gate re-run: passes (unchanged from v1).
- **Result (`results/w1_r_realmetacal/v2/RESULT.md`):** 22 tiles, 4 gated out; R = 1.056 ± 0.156 (804 sources),
  R − 2σ = 0.744 < 0.8 → "conservative"; borrowed R = 0.414 and the blank-field limits unchanged. No fixnoise 1.075 ±
  0.052 (not the estimator); PSF_d × 1.15 0.875 ± 0.162. R_11 < R_22 in every variant and in the simulation (a
  chain property, not investigated). Review: the frozen 0.97 px floor is PSF_d's σ, but σ is measured on PSF_r
  (1.37 px) images, so it acts only via the gate; post hoc with 1.37 px, R = 1.114 ± 0.168, R − 2σ 0.778 (same call).
- **Failed / gap:** the noise fill does not stop the ringing; the gated tiles all ring after deconvolution
  (`v2/sheet.png`, looked at), one without any masked pixel, so a sharp data feature drives it.
- **Handoff:** the PSF model is now the limiting term: an empirical drizzled PSF (stars of the mosaic or STPSF on
  the drizzle) as PSF_d, then a second field (CEERS F200W) if the bar is still missed.

## 2026-10-18: W1 R by metacalibration of real GOODS-N F200W images: 0.95 ± 0.24, borrowed R = 0.414 conservative (D-105)
- `scripts/w1_r_realmetacal.py` (plan frozen first, `results/w1_r_realmetacal/PLAN.md`): GalSim metacalibration
  (deconvolve an analytic PSF, shear ±0.01, reconvolve with a 0.10″ Gaussian, white-noise fixnoise) of six 1024²
  tiles of the JADES 1181 o001 F200W i2d streamed from MAST S3; shapes from the `w1_r_sim.measure` emulation.
- **Gate (simulated):** V1 metacal 1.442 ± 0.226 vs direct shearing 1.732 ± 0.064 (tolerance 0.642) and V2 sign
  both pass; weak gate. Post hoc four scenes: metacal reads lower than direct (1.519 vs 1.844), so it tends to
  understate R.
- **Result (`results/w1_r_realmetacal/RESULT.md`):** R = 0.953 ± 0.239 (323 sources), frozen rule "conservative"
  (R − 2σ 0.475; a post hoc bootstrap over tiles gives ±0.184); no-fixnoise 0.979 ± 0.067 (anisotropic: R_11 0.866, R_22 1.093); PSF × 1.15 0.886 ± 0.237. The
  GOODS-N / CEERS / PRIMER limits stand at R = 0.414; the error is too large to adopt R ≈ 1.
- **Failed / gap:** one tile rings after deconvolution (a sharp feature; by eye on `sheet.png`), 94 detections vs
  1,755–2,370, and its PSF σ estimate is 1/√12 px (a one-pixel artefact); post hoc without it R = 1.004 ± 0.270.
  The tool needs a bad-pixel mask, apodised masked pixels, a PSF σ floor and unique matching.
- **Handoff:** to tighten R: empirical drizzled PSF (stars of the mosaic), a mask before deconvolution, more tiles and
  a second field; then a frozen plan to re-run the blank-field limits with the measured R if its 2σ bound clears ~0.8.
## 2026-10-18: W3 ZTF v3: counting fixed; for three survivors the non-detections are coverage gaps and quadrant changes, not dimming
- `scripts/w3_ztf.py` v3: official exposure metadata (IRSA TAP), each star counted once per exposure, target
  excluded, in-play denominator; regression tests. Development half only (not blind); holdout unread.
- Survivors 9 → 8 (same two windows); W3 recovery at ρ = 0.1, t_E = 100 d 0.24 → 0.30; frozen conditions still fail.
- Images (IBE cutouts, 23 exposures of 3 of the 8 survivors, 1.34 MB): of 11 catalogue non-detections, 6 have no
  image, an invalid exposure or an edge, and 5 show the star present in a neighbouring quadrant that has no objectid
  for it; none is a real drop. The other 5 survivors were not imaged (`results/w3_ztf/v3/RESULT.md`).
- **Handoff:** paused. A new independent validation would add footprint containment from metadata corners,
  cross-quadrant merging and image checks of survivors (costs in RESULT); not started.

## 2026-10-18: W3 feasibility trial on ZTF DR24 light curves: failed its frozen validation (v1 and bug-fixed v2); no holdout search
- Plan, sample (1,000 isolated stars, metadata only) and rules committed before any light curve was read
  (`results/w3_ztf/PLAN.md`); data: IRSA ZTF DR24 HATS on S3 (one 953-MB light-curve partition read in 61 s); model:
  W3, negative-mass point lens (n = 1, ε < 0; finite-source spikes), a restricted hypothesis, not wormholes in general.
- **Result (`results/w3_ztf/RESULT.md`):** v1 failed (W3 recovery 0.215 at ρ = 0.1, t_E = 100 d; 6 real survivors).
  A review found code bugs (time bins splitting exposures, night boundary, control models, missing injection noise,
  seeds); v2 fixed them with unchanged thresholds and failed again on the same development half: W3 recovery
  0.56–0.71 for t_E 10–100 d at ρ = 0.01 and 0.565–0.62 for t_E 10–30 d at ρ = 0.1 (blend 1), but 0.24 at ρ = 0.1,
  t_E = 100 d; controls pass vetting at 0–1.5 %; 9 real survivors, all in two sample-wide non-detection windows.
  The holdout half was not searched.
- **Why:** detections-only data (non-detections only by inference), a common-mode test that misses sample-wide
  episodes (its dim fraction can go negative: a known, unfixed v2 bug), and slow large-ρ t_E edges that look like
  ordinary fades. **Handoff:** paused.
## 2026-10-18: W1 lower masses: filter pilot keeps the frozen Schirmer 10″ screen (D-103)
- Frozen plan `results/w1_low_mass/PLAN.md`: three filters (V0 Schirmer 10″, V1 point-mass 10″, V2 Schirmer 5″) ×
  masses 2 × 10¹², 1 × 10¹², 5 × 10¹¹ M☉ × 100 injected lenses at Z = 0.3 on ceers-o001 and goodsn-o004 (no streak masks).
- **Result (`results/w1_low_mass/RESULT.md`):** recoveries at 1e12 + 2e12: V0 15 / 21, V1 5 / 9, V2 14 / 12; no
  variant reaches the frozen ≥ 1.5× V0 in both fields, so V0 stays. V0 at 1 × 10¹² M☉: 4 and 3 / 100; 5 × 10¹¹: ≤ 1.
  V0's real-data S_max reproduces the committed Z = 0.3 summaries in both pointings. V1 / V2 real-data screens (new
  looks): no E/B pass.
- **Handoff:** the plan's next step is a V0 grid at 1 × 10¹² M☉ over the forty fields; expected ≈ 30–45× Takahashi &
  Asada (rough), so low value per cost (T4). Other W1 options: an R measurement on real blank-field images; a
  G-dependent external spike cap (removes false flags only).

## 2026-10-18: W1 PRIMER UDS x3y0 explained (post hoc) as a G 10.07 star's optical artefact in one visit
- `scripts/w1_cal_trail.py` (plan frozen first: `results/w1_shear_primer/vet/x3y0_cal_plan.md`) resamples every
  `_cal` exposure covering a flag onto the mosaic grid and tests the line through it. Four F200W exposures of
  observation 001 cover the x3y0 peak (visit 001 and visit 011, two dithers each).
- **Frozen outcome: undecided.** 2 of 4 exposures are above 5σ, from two different pointings, which matches no
  branch of the plan. The per-exposure calls also disagree with the sheets: the line is clear in both visit-011
  dithers (one scores 4.50 because stray light enters its control band) and absent in visit 001. The band-median contrast is a
  weak per-exposure statistic.
- **Post hoc:** the line is radial from Gaia DR3 2489648647202619264 (G 10.07, 57.6″ from the peak) and passes
  0.17–0.19″ from it. Both visit-011 dithers put it on the same sky row; a detector-fixed line would move about 17
  rows. Visit 001 shows nothing at the same positions (chunk peaks 0.009–0.028 vs 0.40–0.89 MJy/sr). x3y0 is
  explained as bright-star contamination, not a candidate. The forty-field limit is unchanged (flagged tiles were
  already excluded).
- **Method gap found:** the screen's Gaia spike veto caps external stars at 60″ (`EXTERNAL_SPIKE_CAP`). This star's
  uncapped law gives 291″, and its arm is traced to about 71″ (not stored). Bright (G ≲ 11) stars near tile edges can therefore
  still make E/B flags.
- **Handoff:** (1) W1 at lower masses (a new frozen plan); (2) an R measurement on real blank-field images;
  (3) optional: a G-dependent external spike cap tested by injection on the PRIMER tiles (it would only remove
  false flags, not change the limit's tiles).

## 2026-10-18: MACS1423 h000 HST archive light curve: no change before (−181 d) or after (+180 to +409 d); identity still open
- `scripts/hst_forced.py` (HST counterpart of `hit_lightcurve.py`: S3 byte-range drizzled products, 0.2″ aperture,
  local random-aperture errors, field peaks; `--offsets`) on 43 HST visits 2006–2024; visits registered to the
  JWST 1208 F150W frame (labelled deviation: the host gradient made per-visit WCS offsets of up to 0.27″ look like
  variability). Plan, result and light curve: `results/transients/macs1423_h000_hst/`.
- **Result:** four new epochs tested against same-instrument baselines (2022-08 before; 2023-08, 2023-12, 2024-04
  after). No change at the position: −181 d vs −380 d F435W/F606W 3σ < 19–22 nJy (and vs 2013 < 41–63); after, F435W
  < 28 nJy (+180 d), UVIS F606W < 41 (+290 d, vs 2014), F110W < 68 / 97 nJy (+290 / +409 d, vs 2013). Consistent with
  one episode of < ~470 observed days; a source that varied the year before or stayed bright after is weakened;
  supernova types, other one-off transients and magnification of a faint persistent source are not separated (no
  colours over time). No low-cost archive step remains for this question. Review fixes: field zero points matched
  in the registered frame and de-duplicated; single-visit IR errors scaled ×1.5; three baselines added (labelled).
- #332 wording narrowed: the achromaticity test is a band-consistency test under stated assumptions, not a general
  supernova-versus-lensing classifier.

## 2026-10-18: W1 shear in PRIMER: forty-field limit 0.638× Takahashi & Asada at 2 × 10¹³ M☉ (R = 0.414 ASSUMPTION); UDS x3y0 flag unresolved
- Staged: the four DJA PRIMER zouts (tarball names end in `-fix`; the planned names return 403), pinned and stacked
  per survey (`w1_stage_inputs.stack_zouts`, content sha256 pinned). Stacking every tile's survey pair instead of
  only tiles that straddle two DJA mosaics is an implementation choice (deviation from the plan's wording; the
  0.3″ nearest match differs only where DJA mosaics overlap).
- Streak masks: the SCI extensions are 1.9–3.3 GB, not the 31–69 GB file sizes, so `w1_streak_mask.py` streams each
  mosaic once (concurrent range reads, ≈ 40 s each), normalises it whole and cuts each tile (`tile_slices`).
  Contact sheets (`masks/*.png`): wide mask bands on several tiles; visible diagonal satellite trails in UDS x0y2 /
  x3y2 are partly unmasked (the frozen rule, not tuned).
- **Gate P (`gate_p.json`):** all 20 tiles pass (photo-z fraction 0.592–0.873).
- **Screens (`screen_flags.json`, Z = 0.3 summaries):** four tiles pass the E/B rule: COSMOS x0y0 (S 4.44), UDS x0y2
  (4.17), x2y0 (4.85), x3y0 (6.47); all four peaks lie within 20″ of a tile edge (7 of 20 maxima do). Frozen V1 ∪ V2
  vetting (`vet/`): x0y0, x0y2 and x2y0 explained (spike / streak). **UDS x3y0 is not explained by the frozen rule**;
  on `sheet_smax_flags.png` the peak sits on a bright horizontal line lined with catalogue detections (by eye a
  streak; not a frozen test). Removing the row band (V1r, not part of the frozen outcome) drops S to 2.99 (p 0.99);
  5 % of rotated control bands do as much (`vet/vet_primer-uds-x3y0.json`). Not a candidate; unvetted.
- **Run 3 (2026-10-18 08:10–08:52Z, takeover of the released claim):** inputs re-staged and streak masks regenerated;
  every regenerated mask JSON equals the committed one (wall time aside), and every new summary's `screen` block and
  mask `data_sha256` equal the committed Z = 0.3 ones (`assert` before copying), so the restaged chain reproduces run 2.
  Injections at Z ∈ {0.6, 1.0, 1.5} on the sixteen unflagged tiles (flagged tiles not injected, D-098, as CEERS):
  25 of 48 done (the `summaries/z{0.6,1.0,1.5}_*.json` files). ≈ 230 s per tile-Z job with four in parallel (not 6 min per Z); the streak-mask tool
  needs the `streaks` extra (`acstools`). UDS x3y0 (by eye on the sheet): one straight horizontal line crosses the whole
  40″ sheet through the peak, with fainter parallel streaks above it; the tile's mask lists near-horizontal status-2
  trails (θ 0.85°, 178.4°, 178.5°), so the trail family is found, but the line through the peak is not fully vetoed
  (vetoed fraction not measured). Still a flag, not a candidate.
- **Run 4 (2026-10-18 09:12–09:50Z, takeover):** the 23 remaining UDS tile-Z injection jobs, then R = 0.231 at Z = 0.3
  on the sixteen; regenerated masks and every new `screen` block equal the committed ones (checked in the session).
  **Limit (`results/w1_shear_primer/RESULT.md`, `limits_40fields_unflagged.json`):** forty fields, 446.2 arcmin²,
  n₉₅ < 6.38 × 10⁻⁵ h³ Mpc⁻³ at 2 × 10¹³ M☉ (0.638× Takahashi & Asada; 1.50× / 9.32× at 8 × 10¹² / 2 × 10¹²);
  V_eff +71 %. The plan's trigger holds: next is lower masses, not more area. Screened area is 0.937 of the
  covered tile area (`area_check.json`). R = 0.231 keeps 0.15–0.28 of the PRIMER recoveries (`r_sensitivity.json`,
  sixteen-tile totals), so the sub-T&A reading needs R ≳ 0.414 (D-101 supports it for blank fields).
- UDS x3y0 visit check (post hoc, `vet/x3y0_visit_check.json`): at the peak c1002 is effectively visit o001
  (max |diff| 0.053 MJy/sr), so the visit test cannot decide; by eye the line ends ≈ 15″ east of the peak.
- **Handoff:** (1) x3y0: the o001 L2 `_cal` exposures at the peak (a line in one exposure is a trail); (2) W1 at lower
  masses (a new frozen plan: smaller Schirmer aperture or stacking, injections at ≤ 2 × 10¹² M☉); (3) a PRIMER or
  real-image R measurement, since the result depends on R.
## 2026-10-18: Confirmation round 2: SMACS h005 within control scatter; an achromaticity test cannot decide G165 h002
- **SMACS 1 h005 (`results/transients/confirm_r2/RESULT.md`):** the control-photometry stall was one MAST portal
  query per position hanging on an HTTP response; `hit_lightcurve.py --group-arcsec` shares one query. With 22
  controls (entry and duplicates removed) the decisive F150W tail is 0.591: consistent with matched-control scatter.
- **Discriminating test (D-102):** band consistency (achromaticity, under stated assumptions; not a general classifier) of B1-PLCKG165 h002's fade (intrinsic transient vs magnification by a
  point mass, Ellis wormhole or negative-mass lens). Frozen rule: not decided (16″ pick: all bands < 20 usable
  controls; 30″ deviation: F090W 14 < 20). Simulated power against SN templates 0.15–0.62 (≤ 0.29 for type II), so
  the two epochs are weak for this question; paused until a calibrated bright-epoch repeat or a spectrum exists.
- **Prior work (`docs/value_comparison.md`):** JADES (2406.05060) and the Dragon-arc papers already search brightening
  and fading; Stein et al. find look-alikes and lens systems, not the same source (2110.00023 is the lens-mining
  paper, 2110.13151 the similarity search). Our measured added value is per-box calibration; coverage beyond other
  teams' searches is not shown.
- Wording correction to #327: the 26,145 SED-matched pairs minus the 10 published ones are unverified, not disproved.
- **Handoff:** no new search; nothing confirmed or exotic.

## 2026-10-18: W1 shear in PRIMER: plan frozen, mosaics tiled, catalogues pinned (no screen yet)
- `results/w1_shear_primer/PLAN.md` (frozen before any screen). MAST holds two UDS combined mosaics (c1001, c1002;
  129.2 / 127.9 arcmin²) and two COSMOS mosaics (o003, o004; 92.4 / 87.4 arcmin², overlap 38.7) in F200W
  (`footprints_*.json`); the single-visit products (837 s) lie inside them and are not used.
- The mosaics exceed the screen's 200″ radius, so they are cut into non-overlapping 280″ tiles
  (`w1_footprints.tile_grid`, new; rows kept by `inject_radial.in_box` through the spec key `box_half`): 12 UDS and
  8 COSMOS tiles, share-weighted 204.8 + 129.8 arcmin², about 1.7× the current headline area if all pass gate P.
  Tile sky covered only by the other mosaic is dropped (conservative; UDS keeps ≈ 80 % of its union, not stored).
- Four F200W catalogues pinned (`w1_stage_inputs.py`). The `_i2d.fits` are 31–69 GB, so the whole-SCI streak-mask
  stream is not used; a tile-range read is needed.
- **Handoff:** next run: stage the four DJA PRIMER zouts (streamed out of 345–536 MB tarballs; a tile may need two),
  register the 20 tiles in `inject_shear.py`, tile-range streak masks, then gate P, screens, injections and the
  combined limit as the plan says.
## 2026-10-18: W1 blank-field responsivity R from image simulations: borrowed R = 0.414 is conservative
- `scripts/w1_r_sim.py`: GalSim Sérsic galaxies sheared by ±0.02, jwst-like 2 px kernel, 3σ segmentation and
  photutils `SourceCatalog` moments on the smoothed data, then `intrinsic_ellipticity`; plan frozen first
  (`results/w1_r_metacal/PLAN.md`). Checks: noiseless R 0.998; sign and round-source checks pass.
- **Result (`results/w1_r_metacal/RESULT.md`, simulated):** weighted by 2,259 GOODS-N o001 rows, R_sim =
  1.017 ± 0.006 (n = 1) / 0.965 ± 0.007 (n = 4) with the field's PSF σ (post hoc), 1.34–1.37 with the plan's stamp
  PSF σ, 0.940–2.057 over every post hoc variant (resolved-cell weights, jwst-style threshold). All pass the frozen
  rule (≥ 0.414 − 2σ): the GOODS-N / CEERS limits are conservative with respect to R; no limit changed.
- The cluster-fit R (0.41–0.60) is about half the simulated measurement response; the cause (lens model, photo-z
  default, member dilution) is untested.
- D-101. **Handoff:** a real-image metacalibration on F200W i2d cutouts (S3 byte ranges, STPSF), and the simulation on a
  cluster field's rows to locate the factor-two gap. If the real-image R stays ≈ 1, the blank-field limits can be
  re-run with it (a new frozen plan).
## 2026-10-18: Same-source pairing feasibility fails its frozen rule; VENUS batch 4: 13 boxes calibrated, nothing confirmed
- **Inventory and tools (`docs/same_source.md`, D-100):** the repository aligns epochs, finds brightening/fading
  sources and predicts counter-images with published models; it has no model-free step that proposes same-source
  pairs. lenstronomy 1.14.2, PyAutoLens 2026.10.17.1 and Lenstruction (2022, pinned to lenstronomy 1.10.3) were tried
  in an isolated venv: all test or reconstruct a chosen pair/system; none proposes pairs. None adopted.
- **Feasibility test (`results/same_source/a2744_feasibility/`, plan and pass function committed first):** identity-blind
  SED ranking at 2–60″ on Abell 2744 (Bergamini+23 images for scoring only). Holdout recall@10 0.86, but true pairs
  pass the absolute SED rule only 17 % / 32 % (dev / holdout): **fails** (P2). Morphology (affine, either handedness)
  AUC 0.53 vs matched decoys. Post hoc: 26,145 SED-matched pairs field-wide, of which 10 match published same-system pairs (the rest unverified, not shown to be false).
- **Identity check (`results/transients/identity_r2/identity_check.json`):** PLCK G165 h002, MACS1423 h000, Bullet
  h019: no record found in the sources searched; TNS 403 (result unknown). Leads: a Legacy Survey galaxy 0.97″ from
  G165 h002 (possible host, unchecked); JWST GO 9811 (SN-ECHOES) lists a planned Cycle 5 G165 epoch (footprint not checked); HST 17504 (Kelly SNAP)
  imaged MACS1423 in 2023-12 – 2024-04 (not checked).
- **VENUS batch 4 (`results/transients/batch_venus4/RESULT.md`):** 20 boxes, 13 calibrated (2.08 arcmin²), 7
  undeterminable (2 timed out); 204 hits → 70 → 18 review entries, 10 reviewed, 8 pending (calibration-failed AS1063 1).
  Two rule-level real changes (A370 1 h000, SMACS 1 h005), checked against matched compact controls: A370 1 h000 consistent with matched-control scatter in the decisive F150W pair (tail 0.455, 33 controls; flux ratio 0.998); SMACS 1 h005 not decided (control photometry stalled twice); A370 2 h004 and A370 1 h006 undetermined; 8 AS1063 1 entries pending.
- **Handoff:** no next batch without the owner; held undeterminable boxes 33.
## 2026-10-18: W1 shear in CEERS (program 1345, no lens model): twenty-four-field volume limit 1.09× Takahashi & Asada
- Ten F200W pointings (o052 left out for overlap; `scripts/w1_footprints.py`), DJA v7.4 photo-z streamed out of the
  397 MB tarball, R fixed at 0.414 (D-099 addendum); plan frozen first (`results/w1_shear_ceers/PLAN.md`). All ten
  pass gate P (0.695–0.813).
- **Screens:** eight null; o004 (S 4.96) and o069 (S 4.07) pass the E/B rule. On the sheet o004 sits on a detector-gap
  edge lined with detections next to a bright star's spikes, o069 on a horizontal spike-like line; both explained by
  the frozen V1 ∪ V2 rule (S 1.54 / 1.85). Not candidates; out of the headline (D-098).
- **Result (`results/w1_shear_ceers/RESULT.md`):** twenty-four fields, 199.9 arcmin²: n₉₅ < 1.50 × 10⁻³ / 2.53 × 10⁻⁴ /
  1.09 × 10⁻⁴ h³ Mpc⁻³ at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉, i.e. 15.0× / 2.53× / 1.09× weaker than T&A (from 24.6× /
  4.29× / 1.82×). V_eff at 2 × 10¹³ M☉ +68 %.
- **Caveat:** with R = 0.231 the CEERS recoveries fall to 0.19–0.28 of the adopted ones (eight-pointing totals, Z = 0.3).
- **Failed step (process):** deleting the mask FITS files mid-grid made the next runs stop with FileNotFoundError (no
  silent loss); the regenerated masks are byte-identical to the sha256 in the summaries.
- **Handoff:** the borrowed R is now the dominant systematic and the headline is within reach of T&A: calibrate R for
  blank fields (image simulations of the pipeline shapes) before adding PRIMER-UDS / COSMOS area.

## 2026-10-18: W1 shear in GOODS-N (JADES 1181, no lens model): sixteen-field volume limit 1.82× Takahashi & Asada
- Six F200W pointings with small mutual overlap, DJA v7.3 photo-z, R fixed at 0.414 (D-099); plan frozen first
  (`results/w1_shear_goodsn/PLAN.md`). Gate P (photo-z share ≥ 0.5) drops o009 / o010 (0.22 / 0.02).
- **Screens:** o001, o005 null; o003 (S 4.77) and o004 (S 4.35) pass the E/B rule. Both sit on mosaic edges on the
  sheet (a spike line of detections; an edge column of detections), and both are explained by the frozen V1 ∪ V2
  rule (S 3.80 / −0.18). Not candidates.
- **Result (`results/w1_shear_goodsn/RESULT.md`):** sixteen fields (D-098: flagged pointings out), 119.8 arcmin²:
  n₉₅ < 2.46 × 10⁻³ / 4.29 × 10⁻⁴ / 1.82 × 10⁻⁴ h³ Mpc⁻³ at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉. That is 24.6× / 4.29× /
  1.82× weaker than T&A, down from 30× / 5.4× / 2.35×. Eighteen fields (the plan's rule, not adopted) would give 1.54×.
- **Caveat:** with R = 0.231 the GOODS-N recoveries fall to 0.21–0.26 of the adopted ones (four-pointing totals;
  0.13–0.33 per pointing and mass), so the gain depends on the borrowed R.
- **Handoff:** more blank F200W area with photo-z (PRIMER-UDS / COSMOS, CEERS: MAST catalogues plus DJA zout), or
  calibrate R for blank fields first (the dominant systematic now). A photo-z catalogue covering o009 / o010 would add
  ≈ 20 arcmin².

## 2026-10-18: W1 row/column-segment stripe veto for the CANUCS flanking fields: failed on cost, headline unchanged
- `w1_streak_mask.py --seg-len` (`segment_stripes`: field-wide segment medians, 41-row detrend, 5σ; rows and
  columns) OR-ed onto the D-097 trail mask; `w1_row_veto_eval.py` decides K1r and the cost check. Plan frozen first
  (`results/w1_row_veto/PLAN.md`). `w1_stage_inputs.py` now stages the NCF photo-z and pins the F150W catalogues.
- **Result (`results/w1_row_veto/RESULT.md`):** K1r passes for both variants, but the screens keep only 0.68–0.75
  (L = 80) and 0.56–0.67 (L = 40) of the rows the D-097 screens used (rule ≥ 0.75 in all five): not adopted, no
  injections, the W1 headline stays at fourteen fields (2.35× T&A).
- Post hoc: with either union mask macs0417-ncf no longer passes (S 3.15 / 3.21); abell370-ncf passes under L = 80
  only (S 4.62, p 0.0), so S_max moves a lot when a third of the rows go. Sheets: the mask also hits bright-source
  halos, spikes and detector edges.
- **Failed approach:** an unmasked segment-median stripe detector. **Handoff:** mask source footprints before the
  segment medians and require multi-segment stripes (new frozen plan), or move to other blank fields (PRIMER, CEERS).

## 2026-10-18: W1 faint-streak veto (lower findsat_mrt threshold) for the CANUCS flanking fields: failed, headline unchanged
- `w1_streak_mask.py --mrt-threshold` (default 5 unchanged); plan frozen first (`results/w1_streak_rowdiag/PLAN.md`).
- **Result (`results/w1_streak_rowdiag/RESULT.md`):** K1n failed for both pre-declared variants (threshold 3, 2.5):
  more candidates, but the persistence check keeps the same two status-2 trails, masks identical pixel for pixel;
  neither flagged NCF peak is covered. No injection run; the W1 headline stays at fourteen fields (2.35× T&A).
- Sheets looked at: the macs0416-ncf "diagonal streak" lines up with a bright star's diffraction spikes (the V2 case);
  macs0417-ncf sits on detector-wide horizontal row striping. Neither is a single long trail.
- **Failed approach:** lowering the TrailFinder threshold (D-097 "Revisit if"). **Handoff:** a field-wide row-segment
  median veto (V1r made field-wide), frozen and run through the injections, and a check of why the Gaia spike veto
  misses the macs0416-ncf star; or skip to other blank fields (PRIMER, CEERS) under the D-097 mask.
## 2026-10-18: Confirmation round 1: A370 box-2 changes not source-specific / not supported; MACS0417 h002 is SN Athena (#323)
- **A370 h003:** consistent with 54 compact-source controls, which share its F444W drop between 1208 and VENUS
  (median ratio 0.852 vs 0.887): no evidence of a source-specific change. **A370 h010:** within 80 matched arc-pixel controls (tail 0.10): no support
  for a real change. Batch 3 has no change supported beyond matched-control scatter.
- **MACS0417 h002 = SN Athena**, found in October 2025 by another team (JWST DD 12781, GO 4568, HST 18470 follow-up).
- **HST 18470 visits 1–4 (public, to 2026-10-07):** no new point source at the 12781 or our predicted counter-image
  position (+1.4σ at both).
- **Decision:** not worth requesting new observations now; the predicted reappearance is covered by approved
  programmes (`results/transients/confirm_r1/DECISION.md`).

## 2026-10-18: W1 shear in the CANUCS flanking fields (no lens model): fourteen-field volume limit 2.35× from Takahashi & Asada
- `inject_radial.NullLensModel` (κ = g = 0) and five NCF entries in `inject_shear.py` (F150W: the NCF have no
  F200W; CANUCS NCF photo-z; fixed R). Plan frozen first (`results/w1_shear_ncf/PLAN.md`).
- **Gate R passed** (`gate_r.json`): F150W R 0.425 ± 0.035 / 0.618 ± 0.037 on the MACS0417 / MACS1423 cluster
  pointings vs F200W 0.488 / 0.604; adopted 0.425 (D-098; a first run without the Gaia spike veto gave 0.421, re-run).
- **Screens:** three NCF null; macs0416-ncf (S 4.64, p 0.005) and macs0417-ncf (S 6.02, p < 0.005) pass the E/B
  rule. Sheet first: a diagonal streak the trail mask missed and horizontal stripes cross the two apertures.
  macs0416-ncf explained under the frozen V1/V2 rule (S 3.53, p 0.575); macs0417-ncf only post hoc (V1 on rows:
  S 1.35; the same band rotated about the peak reaches that in 9 % of 200 angles: weak). Not candidates.
- **Result (`results/w1_shear_ncf/RESULT.md`):** fourteen fields (both flagged NCF out), 97.5 arcmin²: n₉₅ <
  3.03 × 10⁻³ / 5.35 × 10⁻⁴ / 2.35 × 10⁻⁴ h³ Mpc⁻³, 30× / 5.4× / 2.35× weaker than Takahashi & Asada (from 65× /
  8.5× / 3.6×). Sixteen fields would give 1.9× at 2 × 10¹³ M☉ (rests on the post hoc explanation).
- **Failed approach:** the frozen `w1_peak_vet.py` V1 looks for stripe columns only; it cannot see horizontal or
  diagonal streaks. **Handoff:** freeze a row/diagonal streak veto and run it through the injections, then more blank
  fields (TASKS).

## 2026-10-17: W1 shear null as a volume density over lens redshift: 3.6× weaker than Takahashi & Asada at 2 × 10¹³ M☉
- `inject_shear.py --lens-z` (W1 lens off the cluster redshift; default path unchanged) and `scripts/w1_volume.py`
  (ε integrated over comoving volume); plan frozen first (`results/w1_volume/PLAN.md`, addendum A before the grid).
- Gate Z (Abell 2744 at its cluster z reproduces 0 / 0 / 14 / 72 / 146) passed on the second attempt; inputs equal
  the stored streak-veto run on all eleven fields (`inputs_check.json`).
- **Result (`results/w1_volume/RESULT.md`):** eleven fields, Z 0.1–1.5: n₉₅ < 3.65 × 10⁻⁴ / 8.5 × 10⁻⁴ / 6.5 × 10⁻³
  h³ Mpc⁻³ at 2 × 10¹³ / 8 × 10¹² / 2 × 10¹² M☉, i.e. 3.6× / 8.5× / 65× weaker than Takahashi & Asada (2013).
- **Failed approach:** a three-mass gate run cannot reproduce a five-mass run (seeds spawned per `--mass` entry).
- **Deviations:** RXJ2129 out (its MAST F200W catalogue `jw02767-o002_t001` now 404 on S3 and the MAST API); 100
  lenses per cell. **Handoff:** the W1 shear line does not reach the literature bound; reaching it at 2 × 10¹³ M☉
  needs ~3.6× the area at similar efficiency. Single-plane assumption untested (a multi-plane check is the next
  step only if the line continues). Restore RXJ2129 when MAST serves its catalogue again.

## 2026-10-17: Radial screen on MACS0717 with ASTRODEEP-FF photo-z: no flag
- `scripts/radial_more.py --fields macs0717` (unchanged code), plan frozen first (`results/radial_macs0717/PLAN.md`).
- **Result (`results/radial_macs0717/RESULT.md`):** 411 elongated, 77 dropped as not behind the lens, 37 `anti` not
  model-radial, 4 centres, max 5 lines, p_random_max 0.69: no flag (2026-10-08 run without photo-z: 68 / max 5 /
  p >= 0.70). Top-centre sheet looked at: faint segments between two bright members, no dark centre.
- #319 follow-ups also landed there: zout pinned by a column-value hash and verified before replacing the file.
- **Handoff:** the TASKS item is closed. Photo-z cover ~17 % of MACS0717 rows, so this run is only partly cleaner;
  next `radial` work stays the collinearity streak rule (TASKS JWST focus).

## 2026-10-17: W1 shear on MACS0717 with ASTRODEEP-FF photo-z: D-053 rule not passed, nearly blind; headline unchanged
- **Why:** MACS0717 was the one screened HFF cluster without W1 (no DJA photo-z). HFF-DeepSpace downloads return
  HTTP 401; ASTRODEEP-FF (Di Criscienzo+17, VizieR J/A+A/607/A30) is public: `scripts/astrodeep_zout.py` → zout.
- Plan frozen first (`results/w1_shear_macs0717/PLAN.md`); same code, seeds and streak veto as D-097.
- **Result (`results/w1_shear_macs0717/RESULT.md`):** S_max 3.14, p_rot 0.28, below max |S_×| 3.28: D-053 rule not
  passed. R = 0.23; recoveries 0 / 0 / 0 / 7 / 9 of 200. 83 % of the shape rows lack photo-z (not stored), so MACS0717 stays out
  of the headline (twelve fields, D-097); counted anyway, limits move ≤ 1.5 %. S_max sheet looked at.
- **Failed approach:** HFF-DeepSpace v3.9 tarballs (cosmos.phy.tufts.edu) need credentials (401, 2026-10-17).
- **Handoff:** W1 field additions are at diminishing returns (T4); the low-R fields (MACS0717, MACS0647) would need
  a member-aware responsivity calibration (hypothesis: members without photo-z dilute R; untested). Open
  bookkeeping (none changes the null): `inject_radial.combine` admits any field with a photo-z file, so MACS0717's
  exclusion is prose only; a photo-z coverage threshold there is a frozen-rule change and needs its own plan. The
  62 spectroscopic rows with `relFlag` 0 are kept (possible blends; keep or drop is open). The zout pin is a
  column-value hash (`astrodeep_zout.content_sha256`), so an astropy upgrade does not reject identical content.

## 2026-10-17: W5 counts at the `radial` centres: no deficit; the deficit test has no power at JWST depth
- `scripts/w5_radial_counts.py`; plan frozen first (`results/w5_radial_counts/PLAN.md`, `RESULT.md`). 30 centres,
  four fields, radial arcs removed: Q = N_obs / control 1.91 / 1.76 / 1.70 at 3″ / 6″ / 9″, deficit p ≥ 0.9995 (null).
- **Failed approach:** at m_lim 27.3–28.2 the counts are shallow, so the negative-mass model predicts an *excess*
  (Q_H 1.6–2.9 at 3″ for 1 × 10¹² M☉), not a deficit; power 0–0.0035. The recipe's "~10 % missing" holds for DR10 depth only.
- Post hoc: without the rows within 2″ of the arcs, Q 1.34 / 1.23 / 1.26 (p_high 0.104 / 0.058 / 0.0075), nearly
  flat in R, unlike H's profile; read as a local overdensity at the centres. Not a candidate. **Handoff:** W5 at the
  `radial` centres closed; an excess test needs a density-matched control and a new plan (low priority).

## 2026-10-17: W1 stack injections, mass points 5 × 10¹¹ and 1 × 10¹² M☉: f = 1 limit 1 × 10¹² M☉
- Same code, sample, seed and noise-aware rule (`results/w1_stack_radial/inject/PLAN_mass.md`,
  `mass_points/summary.json`): 1 × 10¹² M☉ at all 19 centres excluded (share above observed 0.997; one MACS0417 centre undefined at that mass); 5 × 10¹¹ not
  excluded at any f (≤ 0.618). **Handoff:** the W1 radial-centre stack line is done.

## 2026-10-17: W1 lenses injected at the `radial` centres through the stack: limit ≥ 2 × 10¹² M☉ (post hoc rule)
- `scripts/w1_stack_inject.py` (`ShearInjector.lensed_sample` split out of `trial`); plan frozen first
  (`results/w1_stack_radial/inject/PLAN.md`). Gates Z (θ_E = 0 reproduces S) and R (stack responds) passed.
- **Failed approach:** the frozen rule adds lenses to the observed shapes only, so any positive shift "excludes"
  (2 × 10¹⁰ M☉ moves the stack 0.51 → 0.53 and is "excluded"); no limit quoted from it.
- **Post hoc noise-aware rule** (ΔS added to rotation-null draws; `RESULT.md`): excluded ≥ 2 × 10¹² M☉ at all 19
  centres, ≥ 8 × 10¹² at half; ≤ 2 × 10¹¹ untestable (share above observed ≤ 0.28). The p 0.025 excess stays an
  exploratory note. **Handoff:** W1 stack line done unless a mass point between 2 × 10¹¹ and 2 × 10¹² is wanted.

## 2026-10-17: W1 stack at `radial` centres, second model for MACS0417: S unchanged where both models cover
- `scripts/w1_stack_radial.py --shear-model` (centres and arc exclusion fixed, only the cluster-shear removal swaps).
- RELICS Lenstool vs CANUCS maps on the 7 MACS0417 centres valid under both: mean S −0.12 vs −0.18, largest change
  0.30 (`results/w1_stack_radial/model2/common_centres.json`). The MACS0417 excess (CANUCS, 14 centres, p 0.061) sits
  in the 7 centres outside the RELICS area. **Handoff:** injections at the centres through the stack for a limit;
  the cluster-model-error explanation stays open only outside the RELICS area.

## 2026-10-17: W1 shear stacked at the `radial` centres: excess mostly circular; residual p 0.027 (exploratory note)
- **Why:** the `radial` centres (arc-orientation signature) had never been checked against the W1 shear statistic of
  other sources (TASKS JWST focus: "stack S around `radial` ... centres").
- **New:** `scripts/w1_stack_radial.py` (S, S_× at the centres via `exotic_screens.ApertureMass`, rotation null,
  `--exclude-radial-arcs`, `--exclude-near-arcsec`); plan frozen first (`results/w1_stack_radial/PLAN.md`).
- **Result (`results/w1_stack_radial/RESULT.md`):** 19 valid centres (S1063 5, MACS0417 14); planned stack mean S 0.72,
  p 0.0035. Post hoc vet: without the 85 arcs that define the centres, 0.51, p 0.027 (exploratory note under the frozen
  rule); without their 2″ neighbours too, 0.48, p 0.071 (diagnostic only). Not a candidate.
- **Failed approach:** the planned sign check (cluster shear kept, off-centre apertures) barely responds (−0.007 to
  −0.15); use a synthetic or injected case. **Handoff:** next is the same stack with a second lens model per field
  (model-error explanation), then injections at the centres for a limit.

## 2026-10-17: Radial (W1) centre-level axial rule for streaks: gate K failed, not adopted
- **Why:** handoff of `results/radial_streak`: an arc-level mask veto thins the null and misses the faint MACS0647
  streak; a centre-level rule applied alike to data and null avoids the thinning.
- **Rule tested (frozen in `results/radial_axial/PLAN.md`):** axial concentration A = |mean exp(2iφ)| of the
  contributing arcs' azimuths about the centre; A ≥ 0.9 → the centre does not count.
- **Result (`results/radial_axial/RESULT.md`):** MACS0647's 6-line centre (reproduced, p 0.075) has A = 0.731, so
  gate K fails and the rule is not adopted (injections not run). Sheet looked at: five of six arcs sit on the faint
  streak, but the grid centre lies up to 1″ off it, so their azimuths spread over ≈ 20°, and one arc is off it.
- **Failed approach:** azimuth-about-the-grid-point as a streak test. Post hoc: 5 of 6 contributors lie within 0.5″
  of one line. **Handoff:** a collinearity rule needs a new frozen plan, a different known streak (or injected
  streaks) as its gate, and W1 injections; `radial` conclusions unchanged.

## 2026-10-17: VENUS batch 3: 20 new boxes, 10 calibrated; two rule-level changes in a failed A370 box, neither confirmed (#311)
- **Coverage:** 20 new 24″ boxes in 10 fields, ranked to prefer extra public epochs at similar depth (owner
  instruction); 10 passed calibration (1.6 arcmin²), 10 failed (2 false hits, 8 vanish recovery); 0 timed out.
- **Screen:** 136 hits → 22 unflagged → 9 review entries, all reviewed: 3 no significant change, 4 undetermined, 2 real
  change by rule, both in calibration-failed A370 box 2 (`docs/candidates/batch_venus3_A370_box2.md`):
  - h003 is a compact z 0.36 galaxy; the F444W drop is not confirmed by an epoch 18 d later (5324);
  - h010 sits on the Dragon arc next to 33 catalogued microlensing detections; no point source is seen.
- **Tools:** `batch_pairs.py --prefer-extra-epochs`; `batch_run.py` per-task timeout and stop time (portable without
  `os.wait4`). Results: `results/transients/batch_venus3/RESULT.md`.
## 2026-10-17: Radial (W1) screen with the W1 streak veto: gate failed, not adopted
- **Why:** handoff of the radial_more run: MACS0647's strongest `radial` centre is built from streak segments.
- **New:** `radial_more.py --streak-masks` (`exotic_screens.drop_streak_arcs`: candidate arcs within 1″ of a
  `findsat_mrt` trail dropped after selection; the null uses the same arcs). Masks regenerated; pixel counts match
  `results/w1_streak_veto` in 12 / 12 fields; the no-veto runs reproduce `results/radial_more`.
- **Result (`results/radial_streak/RESULT.md`):** gate K fails: the mask covers 2 of the 6 arcs; the centre stays
  with 5 lines, three on the faint streak the mask misses (sheet looked at), and the thinner null puts it at p 0.03,
  a veto-made flag in a no-result field (not a candidate). Twelve-field diagnostic: no flag changes in the ten
  control-passing fields; Abell 370 loses 22 of 100 arcs, SMACS max lines 4 → 3.
- **Failed approach:** `findsat_mrt` masks as a `radial` streak veto. **Handoff:** radial conclusions unchanged; a
  radial streak veto needs a faint-streak detector validated on the MACS0647 streak plus injections.

## 2026-10-17: Radial (W1) screen on MACS0417, MACS1423, WHL0137, RXJ2129, MACS0647: no flag
- **Why:** the five W1 shear-only fields had never run the `radial` screen (exotic W1 signature, D-031/D-049).
- **New:** `scripts/radial_more.py` (the shear fields' inputs through `exotic_screens.cmd_radial`, Gaia spike veto;
  `--sheet` draws the strongest centre with its arcs).
- **Known case:** Abell S1063 headline run reproduced exactly (46 not model-radial, 10 centres, max 4, p 0.435).
- **Result (`results/radial_more/RESULT.md`):** 0 centres with p_random < 0.05. MACS0417 max 5 lines (p 0.17), MACS1423
  3 (0.915), WHL0137 3 (0.705, repeats the D-036 run with the Gaia veto). RXJ2129 and MACS0647 give no result (models
  fail the `arcs` control); MACS0647's 6-line centre (p 0.075) is five segments of one linear streak (sheet, by eye).
- **Handoff:** `radial` now covers all twelve W1 fields; its D-049 limits are unchanged (no new injections; the shear
  limits are 9–14× stronger). Next radial item: the low-weight veto, and a streak veto (W1 masks) for MACS0647-like
  streak segments.

## 2026-10-17: MACS0417 h002 delays re-checked with a fixed source position (#309)
- #308 evaluated the Fermat potential with each pixel's own β; fixed β0 plus root-refined images gives 748 d (best fit)
  and 708–778 d (10-realisation sample range) for the 7.6″ counter-image (#308: 650–830 d, partly from a non-image grid
  candidate). Self-delay 0; order-1 vs order-3 interpolation within 3.6 d.
- Conclusion unchanged: not testable with current epochs; next useful epoch 2027-09-14 to 2027-11-22
  (`results/transients/batch_venus2/followup/macs0417_h002/recheck/RESULT.md`).

## 2026-10-17: W1 calibrated streak veto (STScI findsat_mrt masks, through injections): adopted; twelve-field limits 4.4e3 / 7.2e2 / 3.5e2 deg⁻²
- **Why:** handoff of `results/w1_shear_rxj_m0647/RESULT.md`: a streak veto run through injections (S1063, MACS1423,
  MACS0647 peaks on streaks); the post hoc V1 test could not be used for a limit.
- **New:** `scripts/w1_streak_mask.py` (streams the F200W SCI, `acstools.findsat_mrt` persistent trails),
  `inject_shear.py --streak-masks` (`shear_screen` gets a `veto` row flag), `scripts/w1_stage_inputs.py` (stages
  the twelve fields' inputs), extra `streaks` in pyproject.
- **Result (`results/w1_streak_veto/RESULT.md`):** K1 and K2 hold, so the veto is adopted. With it, MACS1423 gives S_max 3.41 and p_rot 0.22
  and no longer passes. No field passes. MACS0647 loses 25 % of its used rows (named). Twelve fields, 70.5 arcmin²:
  Σ(W1) < 4.4 × 10³ / 7.2 × 10² / 3.5 × 10² deg⁻² at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉.
- **Failed approaches:** zeroing > 5σ pixels before the trail finder removes bright streaks (PLAN addendum A).
  Dropping vetoed rows before the screen changed the spike veto too, and S1063 then passed spuriously at p_rot
  0.045. Code review found it; the run was superseded.
- **Second review (final diff):** fixes that change no number (deterministic mask files, veto checks, a
  veto-path test); traced items in RESULT "Second code-review".
- **Handoff:** W1 next: faint parallel streaks (S1063 S_max aperture) are missed: a lower findsat threshold,
  calibrated through injections; fewer false trails on MACS0647; the open review items in RESULT.
## 2026-10-17: Batch-2 follow-up: AS1063 h002 edge, MS0451 h011 detector-fixed, MACS0417 h002 counter-images not testable yet (#308)
- **AS1063 1 h002:** artifact (edge, 12.54″ from the box centre); no significant change in any mosaic either.
- **MS0451 1 h011:** artifact. The signal sits on one NRCALONG pixel in all 18 exposures of visits 1–2 (S/N 9–28),
  absent at the sky position in other dithers; mechanism (persistence or hot pixel) not distinguished.
- **MACS0417 2 h002:** public RELICS glafic/lenstool models reproduce the catalogued images; counter-images lag by
  ≈ 650–830 d (glafic best fit and 10 realisations), so current epochs cannot test them. Next useful epoch ≈ 2027-07 to 2028-01.
- Results: `results/transients/batch_venus2/followup/RESULT.md`.

## 2026-10-17: W1 shear screen on RXJ2129 and MACS0647: null; eleven-field limits 4.5e3 / 7.6e2 / 3.8e2 deg⁻²
- **Why:** TASKS "JWST focus" 1 (W1): the next fields of the previous handoff (DJA v7.0 photo-z).
- **Result (`results/w1_shear_rxj_m0647/RESULT.md`):** neither passes D-053 (S_max 2.91 / 2.97, p_rot 0.375 / 0.325).
  R 0.551 (RXJ2129, in the earlier range) and 0.231 (MACS0647, lowest of all fields; cause not measured). Sheet looked
  at: both MACS0647 top centres sit on two crossing linear streaks (by eye), the third field with this pattern.
- **Injections:** RXJ2129 8 / 53 / 92 of 200 at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉; MACS0647 0 / 1 / 1 (close to blind).
- **Limits:** eleven fields, 64.0 arcmin²: Σ(W1) < 4.5 × 10³ / 7.6 × 10² / 3.8 × 10² deg⁻² (was 4.9e3 / 8.2e2 / 4.1e2);
  without MACS0647 < 0.2 % different. `--combine-only` reproduces the nine-field file exactly.
- **Handoff:** W1 next: the calibrated streak veto (now S1063, MACS1423, MACS0647), run through injections; then MACS1423
  back in; then more photo-z fields (MACS0717 once DJA has photo-z).

## 2026-10-17: W1 shear screen on MACS0417, MACS1423, WHL0137: one hit, carried by sources on an image stripe; nine-field limits 4.9e3 / 8.2e2 / 4.1e2 deg⁻²
- **Why:** TASKS "JWST focus" 1 (W1): more fields with photo-z (MACS0717 still has none in the DJA v7 index).
- **Result (`results/w1_shear_more/RESULT.md`):** R 0.488 / 0.604 / 0.533. MACS0417 and WHL0137 not passed (S_max
  3.56, p_rot 0.065; 2.75, 0.72; both maxima at mosaic edges, sheet looked at). MACS1423 **passed** the D-053 rule
  (S_max 3.88, p_rot 0.01, > B max 3.64); post hoc streak/star test frozen before computing (addendum A, `scripts/w1_peak_vet.py`): the
  15 sources on a vertical image stripe through the aperture carry it (S 3.88 → −0.07 without them; stripe origin
  not determined). Not a candidate.
- **Limits (deviation from the plan):** nine fields (MACS1423 left out: hit plus R 0.60 above the earlier range), 55.1 arcmin²: Σ(W1) < 4.9 × 10³ /
  8.2 × 10² / 4.1 × 10² deg⁻² at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉; ten fields 4.3 × 10³ / 7.0 × 10² / 3.5 × 10² only
  once a streak veto is run through injections.
- **New:** shear-only field entries in `inject_shear.SHEAR_FIELD_OVERRIDES` (`FIELD_NAMES`); `scripts/w1_peak_vet.py`.
- **Handoff:** W1 next: a calibrated stripe/streak veto in the screen (now two fields, S1063 and MACS1423), re-run
  injections, then the ten-field limit; RXJ2129 and MACS0647 (DJA v7.0 photo-z) are the next fields.

## 2026-10-17: W1 shear screen on SMACS 0723 and El Gordo: null; seven-field limits 5.3e3 / 9.6e2 / 5.0e2 deg⁻²
- **Why:** D-053 "Revisit if": the DJA photo-z tarballs (404 on 2026-10-08) answer HTTP 200 again; sha256 match.
- **Result (`results/w1_shear_smacs_elgordo/RESULT.md`):** R 0.438 / 0.486 (cluster shear seen); S_max 2.91 / 2.95,
  p_rot 0.77 / 0.62, below the rotation-null median: null. Injections 11 / 62 / 106 (SMACS) and 0 / 14 / 48 (El
  Gordo) of 200 at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉. Seven fields, 43.7 arcmin²: Σ(W1) < 5.3 × 10³ / 9.6 × 10² /
  5.0 × 10² deg⁻² (was 5.8 × 10³ / 1.1 × 10³ / 5.7 × 10²). S_max cutouts looked at (`sheet_smax.png`).
- **New:** `SHEAR_FIELD_OVERRIDES` for both fields (Gaia veto); `DEFAULT_FIELDS` now seven; `--combine-only` reads screen
  options missing from older summaries as their legacy values (Abell 2744 re-run reproduces exactly);
  `scripts/w1_smax_sheet.py`.
- **Handoff:** W1 next: MACS0717 needs a photo-z; streak veto (S1063, and the SMACS S_max aperture has spike
  streaks); PSF-weighted moments for the floor (reuse-check GalSim HSM first).

## 2026-10-17: W1 STPSF + detection-kernel/jitter/drizzle smoothing vs the star χ: rule S3 fails; PSF-model route stops
- **Why:** `results/w1_stpsf` "Limitations": STPSF over-predicts the stars' area-matched |χ| by 0.05–0.07; the
  jwst catalogue measures morphology on kernel-smoothed data (FWHM 2 px default; ASSUMPTION for this catalogue).
- **New:** `scripts/w1_psf_smooth.py` (five pre-listed variants); STPSF data streamed (not stored).
- **Result (`results/w1_psf_smooth/RESULT.md`):** the unsmoothed variant reproduces #301. Smoothing cuts the real-
  component excess by 0.016–0.023 (stars 623, 7644) and 0.06–0.07 (star 8291), but S3 (all three stars within 0.05
  per component) fails in every variant: star 8291's imaginary component stays 0.10 off in all of them (orientation, which
  isotropic smoothing cannot change); star 7644 passes only with the added 0.010″ jitter (−0.048). W1 limits unchanged.
- **Failed approach:** a smoothed STPSF model as the per-source χ_PSF forward model.
- **Handoff:** next W1 floor step, if any, is PSF-weighted pixel moments (reuse-check GalSim HSM first); otherwise
  accept the 4.21 floor and spend W1 time on new fields.

## 2026-10-17: W1 model PSF (STPSF) vs the star χ_PSF and Abell 2744's B-mode floor: axis close, size level-dependent; not adopted
- **Why:** TASKS "JWST focus" 1 (W1), `results/w1_psf` "Next". Rules S1/S2 frozen in `results/w1_stpsf/PLAN.md`.
- **New:** `scripts/w1_stpsf_floor.py` (`psf`, `stars`, `screen`); STPSF data streamed (88 MB, not stored).
- **Result (`results/w1_stpsf/RESULT.md`):** model χ at sky PA 125.4–128.3° (stars 133°). Pixel-frame
  orientations: 2 of 3 stars within 1.2° of the model, one 16.7° off. The faint isophotes follow the horizontal
  spike pair (figure looked at). S1 (deviation: grid median) is consistent at 2 of 6 isophote levels (|χ| 0.18–0.21);
  model |χ| ranges 0.008–0.209 over the levels and is not monotonic. Area-matched stars (post hoc): model |χ|
  exceeds each star's by 0.05–0.07. S2 with a constant χ per level (deviation): b_max 3.57–3.97; the two passing
  levels cost 11–12 % of the sources, and at 3e-4 the E-mode maximum exceeds the null's 95th percentile. Not
  carried to injections: a constant correction would over-correct fainter sources. W1 limits unchanged.
- **Failed approach:** a constant PSF χ from the model (level-dependent, over-predicts the stars).
- **Handoff:** next W1 floor step is a per-source forward model (source ⊗ drizzled STPSF PSF at the catalogue
  isophote, validated on the three stars first) or PSF-weighted moments.

## 2026-10-17: VENUS batch 2: 20 new boxes, 12 calibrated; three real changes (ordinary-transient hypotheses), identities open (#304)
- **Coverage:** 20 new 24″ boxes (3.2 arcmin²) in 11 fields, metadata-only selection with the batch-1 rule; 12 passed the
  per-box calibration (1.92 arcmin²), 8 undeterminable (`results/transients/batch_venus2/RESULT.md`).
- **Screen:** 203 hits → 56 unflagged → 11 review entries; 10 reviewed, 1 pending. Final classes: 3 real changes
  (MACS1423 fading, MACS0417 brightening on lensed image 1.1, Bullet faint brightening), 3 undetermined, 3 artifacts,
  1 no significant change. TNS not queried (403). Vetting: `docs/candidates/batch_venus2_real_changes.md`.
- **Fix:** `batch_pairs.overlaps()` lets touching boxes through (old test rejected 13 of 40 batch-1 neighbours; `overlap_fix_check.json`).
- **Failed approach / cost:** PLCK G165 2 hit the per-stamp fallback (stamp pixels > `max_pix`): 38 min injection,
  screen stopped at 83 min (post hoc 12:45Z cutoff); undeterminable by calibration anyway.

## 2026-10-17: h002 identity follow-up and h003 limited re-check (#300)
- **h002:** real fade; an ordinary transient is reasonable; identity and type not confirmed. No reported transient
  matched in queried sources; TNS not queried (403). SN H0pe images 24.9–37.9″ away; NS_0481 (3.77″) is a separate
  galaxy. HST 2016 F160W 3σ 28.5 nJy (most likely appeared after 2016; indicative, different instrument and aperture). Only F090W declines significantly over 23.8 d
  (`results/transients/batch_venus/followup/h002_identity_followup.json`).
- **h003:** large differences are same band, position and aperture, also within programme 1176; 31 matched arc-pixel
  controls give tail fraction 0.39 on the decisive F356W pair: consistent with matched arc-pixel scatter (pre-fixed
  rule met); no mechanism isolated, so it stays undetermined; closing it is the owner's call (`followup/h003_recheck.json`).
- **Wording:** dated revisions in `RESULT.md` and the h002 record; review queue empty ≠ all objects explained.
## 2026-10-17: W1 PSF anisotropy from stars vs Abell 2744's B-mode floor: 4.21 → 3.85, misses the rule; not adopted
- **Why:** TASKS "JWST focus" 1 (W1), `results/w1_floor` "Next". Frozen rules R1/R2 in `results/w1_psf/PLAN.md`.
- **New:** `exotic_screens.psf_moments` and `psf_chi` in `intrinsic_ellipticity` / `shear_sources` /
  `shear_screen`, `inject_radial.lensed_cov` / `paint_lens`, `inject_shear.py --psf-chi` (default isotropic,
  unchanged); `scripts/w1_psf_floor.py`.
- **Result (derived; `results/w1_psf/RESULT.md`):** 3 PSF stars (Gaia-matched), median χ_PSF with |χ| 0.157 at
  PA ≈ 133°. R1 (star map at the 10″ scale) fails: median nearest star 92″. Constant correction: b_max 4.21 → 3.85
  at (88, −42) (rule ≤ 3.79: fails), used sources 4,951 → 4,496, field-mean ε₂ −0.026 → −0.006; E-mode still null.
  W1 limits unchanged.
- **Failed approaches:** a star-based PSF map (too few stars); a trace-preserving PSF model and round-PSF
  injection painting (code review; first-run numbers withdrawn).
- **Handoff:** next W1 floor step is a model PSF per detector (STPSF; reuse-check first).

## 2026-10-17: PLCK G165 h002 vetting record corrected: the z = 1.32 galaxy is 3.77″ away, not 0.06″
- **Error:** the #296 record read NED's separation (0.063, in arcmin) as arcsec and wrote that h002 "sits on" the
  z = 1.3236 galaxy `[FPP2024] NS_0481`. The separation is 3.77″ (`results/transients/batch_venus/h002_identity.json`).
- **Checked (literature subagent, 2026-10-17):** NS_0481's z is spectroscopic (Frye et al. 2024 Table 2, NIRSpec
  DDT 4446); Frye et al. report only SN H0pe in G165, whose three images are 25–38″ away (not stored); TNS returned
  HTTP 403. Host and redshift of h002: not determined.
- **Verdict unchanged:** known population, supernova-like transient (hypothesis; the light curve carries it).

## 2026-10-17: W1 B-mode floor diagnostic on Abell 2744: no streak; carried by many sources near bright galaxies
- **Why:** TASKS "JWST focus" 1 (W1): find what sets the highest floor (Abell 2744 max |S_×| 4.21 at (88, −42)).
  Claimed as a streak veto; the sheet showed no streak, so it became a diagnostic (deviation; nothing adopted).
- **Result (derived; `results/w1_floor/RESULT.md`):** no streak in the box (sheet looked at); top 1/3/5 of 44
  sources give 0.12/0.31/0.47 of S_×; aperture mean ε 0.044 (field mean |ε| 0.331); 1 of 200 rotation-null maxima
  reaches 4.21 (indicative). A bright-neighbour veto lowers b_max to 3.86 (k 3) or 3.89 / 3.47 (k 5, Δm 2 / 3)
  only with a 31–74 % source loss and flagged rows are not over-represented at the peak: not adopted.
- **Failed approaches:** collinear-chain streak proxy (21 % of sources flagged by chance at 10°/10°/20″);
  bright-neighbour rule as a floor-specific veto.
- **Handoff:** next W1 floor test is a spatially varying systematic (star-based PSF map or a bright-galaxy
  light-gradient term per source), then injections under a frozen adoption rule.

## 2026-10-17: W1 shear screen aperture-coverage cut (c = 0.5): not adopted; limits move ≤ 1.6 %
- **Why:** TASKS "JWST focus" 1 (W1): "drop edge apertures with < 50 % coverage" to lower the B-mode floor. Plan
  and computable rules first (`results/w1_edge_cut/PLAN.md`, `scripts/w1_edge_cut.py decide`).
- **New:** `exotic_screens.aperture_coverage`, `--min-coverage` on `shear` and `inject_shear.py` (default 0,
  unchanged behaviour); `ApertureMass(valid=)` blanks centres in the map, the rotation null and injection trials.
- **Result (derived; `RESULT.md`):** c = 0 reproduces the committed recoveries in all five fields. At c = 0.5 only
  MACS0416's b_max moves (4.04 → 4.01); Abell 2744's 4.21 floor sits at full coverage. Five-field limits
  5,765 → 5,672 / 1,082 → 1,088 / 567 → 570 deg⁻² (2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉): the frozen adoption rule
  (lower at each mass) fails. Real fields stay null. **Failed approach:** edge apertures do not set the floor.
- **Handoff:** the floor is elsewhere; next W1 gains are a PSF-anisotropy model from stars, blend rejection or a
  streak veto, tested against Abell 2744's 4.21 centre (88, −42) first.

## 2026-10-17: bounded VENUS batch, 20 new boxes with fixed `arc_diff`: one real fade, explained as an ordinary transient (#296)
- **Data:** 20 unsearched 24″ boxes (3.2 arcmin²) in 10 clusters; earlier NIRCam epoch → VENUS, F150W + F444W.
  - Chosen from metadata only: coverage, finite fraction, depth.
  - Depth ties broken alphabetically (post hoc label).
- **Calibration per box (fixed rule):** 12 passed (1.92 arcmin²); 8 undeterminable.
  - Pooled over the passing boxes, vanish recovery is 0.87 / 0.82 / 0.79 at 26.0 / 27.0 / 27.5 AB.
  - Partial (50 %) fades: 0.79 / 0.75 / 0.52.
  - Unchanged-control hits: 8/207.
- **Screen:** 113 hits, 13 unflagged, 5 review entries, all 5 reviewed (capacity 10, 0 pending).
  - Three show no significant change in forced photometry. h003 is undetermined after the full-rule post-review
    check: mixed-sign differences across programmes on a bright arc.
  - **PLCK G165 h002** is a real fade: a point source in all PEARLS bands in March to April 2023, gone in 2025 and
    2026. That light curve is an ordinary transient's (supernova-like).
  - Vetted (`docs/candidates/batch_venus_PLCKG165_h002.md`): known population (hypothesis). Its TNS identity is
    pending. (Corrected 2026-10-17: the z = 1.32 galaxy NS_0481 is 3.77″ away, not under it.)
  - Not an unexplained signal and not wormhole evidence.
- **Time:** 22 min of computation on 4 workers; about 60 min for the whole unit (not stored).
- **#293 report wording corrected:**
  - vanish 51/60, not 51/51;
  - 180 changes + 60 controls;
  - per-source vs totals;
  - throughput vs per-box time.

## 2026-10-17: SFFT vs `arc_diff` (bounded tool comparison): keep `arc_diff` (D-095, #293)
- **The JWST B-spline SFFT** (Hu & Wang 2024) is GPU-only in sfft 1.7.3, so it was not tested. SFFT's automatic
  masking needs SExtractor, so it was not tested either.
- **Ordinary SFFT** (CPU, unmasked) replaced only `kernel_match` on B1 + B2 with the same pre-matching injections.
  - After two rounds of post-review adapter corrections (union NaN mask over the kernel footprint, propagated variance,
    sign accounting), against `arc_diff`:
    - fades on the review list: 83/120 vs 92/120 (partial 32 vs 41; vanish 51/60 each, not the same sources);
    - brightenings: 42/60 vs 45/60;
    - unchanged false hits: 5/60 vs 1/60.
  - About ×1.4 faster (indicative; loads differ), with 1.49–2.51 × the peak memory.
  - **Verdict under the fixed rule:** keep `arc_diff`.
- **Failed first adapter (kept in `runs_v1/`):** its non-union NaN mask and unpropagated variance cost SFFT about a
  third of the fades.
- **Batch denominator:**
  - 56 VENUS targets, 18 with another public NIRCam F150W epoch, about 31 pairs (an upper bound: F444W and overlap
    not checked);
  - about 4 min per box per core; a throughput of about 1 box per minute with 4 boxes in parallel;
  - about 0.3–1 review entries per box.
## 2026-10-17: W1 shear screen on Abell S1063: null; five-field W1 limits 5.8 × 10³ / 1.1 × 10³ / 5.7 × 10² deg⁻²
- **Why:** TASKS "JWST focus" 1 (W1): S1063 has a pinned model and DJA photo-z but had only the radial screen. Plan
  first (`results/w1_shear_s1063/PLAN.md`).
- **Result (derived; `RESULT.md`):** R 0.472 ± 0.034; S_max 3.61 (p_rot 0.07) > max |S_×| 3.33, but fails p < 0.05:
  **null** under D-053. Both top-peak apertures are crossed by long straight streaks in F200W (sheet looked at).
- **Injections:** 0 / 0 / 17 / 69 / 91 of 200. The four earlier fields re-run here reproduce their counts and limits
  exactly (post hoc, `rerun_4fields/`). Five fields (35.8 arcmin²): Σ(W1) < 5.8 × 10³ / 1.1 × 10³ / 5.7 × 10² deg⁻² at 2 × 10¹² / 8 × 10¹² /
  2 × 10¹³ M☉ (was 7.7 × 10³ / 1.3 × 10³ / 6.5 × 10²).
- **Code:** `inject_shear.SHEAR_FIELD_OVERRIDES` (S1063 photo-z and Gaia veto for the shear run only);
  `inject_radial.load_field(spec=)` and `combine(specs=)` so the photo-z check uses the shear inputs. Tests added.
- **Handoff:** next W1 gains: a streak veto (long linear features beyond the Gaia spike veto) to lower the E/B floor;
  MACS0717 when photo-z exists; SMACS/El Gordo photo-z (404).

## 2026-10-17: `arc_diff` per-stamp kernel fits share one design (D-094): B2 run ×14 (screen), same results (#291)
- **Diagnosis:** each of B2's 1,076 F150W stamps rebuilt an ~86,800 × 82 design and ran 3 SVD least-squares on it
  (≈1.4 s per stamp).
- **Change:** `kernel_fit_stamps` builds the design and Gram once per band. Each fit subtracts its own stamp and
  clipped rows, or sums them directly when they dominate, and refines its solution until it converges.
  - Leave-one-out, per-fit clipping, iterations and precision are unchanged.
  - It is the default; `--kernel-stamp-fit refit` keeps the old path.
- **Failed first version (review):** plain Gram downdating lost digits for a bright-star stamp (synthetic: up to
  1.2e-4 relative; review measurement, not stored). Fixed with the guard and refinement, and checked on every
  stamp.
- **Validation (tolerances fixed first):**
  - all B1 and B2 stamp kernels agree to ≤ 1.2e-13, with the same clipping;
  - B2 S ≤ 3e-8;
  - hits, flags, morphology, review list and all 60 injection outcomes identical;
  - no threshold crossings or near-threshold hits.
- **Speed (B2, no cache; similar, not identical load, timed in separate batches):**
  - whole run 1,508 → 106 s (screen, ×14) and 1,341 → 157–176 s (injection run, ×8–9);
  - matching ×16–17; stamp kernels ×28–30;
  - peak memory unchanged.
- **Wording corrected in `fade_calib/RESULT.md` (owner):**
  - the direction of the injection-registration effect is not verified;
  - the 8 looked-at rejections do not show that no fade was missed.
## 2026-10-17: SMACS ERO → VENUS `arc_diff` with tile-median registration: shift 2.4 px off, outcome unchanged
- **Why:** pending item of #288: pair 1's F150W whole-box shift (2.11, −1.82) px was never compared with
  `--reg-tile-arcsec 6`. Plan first (`results/transients/smacs_arcdiff/o001_o057_tile/PLAN.md`).
- **Result:** tile medians F150W (0.20, −0.40), F444W (0.28, −0.09) px: the whole-box peak was pulled (2.4 / 1.0 px),
  as in El Gordo. Re-screen: Atalanta A/B recovered as `known`, 0 `vet`, no new pass within 2″ of an image; the two
  new `off_image` passes are core residuals on the sheet (looked at). Injection recovery at 27.5 AB 0.85 / 0.82
  (was 0.82 / 0.76).
- **Handoff:** item closed; `results/transients/smacs_arcdiff/RESULT.md` pair 1 stands, h061 stays open as recorded.

## 2026-10-17: MOA-II manifest lists every streamed field tar; retrieval dates no longer hard-coded
- **Why:** TASKS follow-up from the gb10 review: `data/manifests/moa_ii.ecsv` had only the metadata tar and gb22,
  and `write_manifest` stamped every row `retrieved_utc` 2026-10-08 (the day of the HTTP HEAD reads, not of the
  streaming).
- **New:** `w3_moa.py` pre-screen chunks record `retrieved_utc` (when their last byte range arrived);
  `field_retrieved_utc` turns them into a day or `first/last` range; the manifest gains `head_utc` (2026-10-08, the
  size and Last-Modified read). Test `test_field_retrieved_utc_from_chunk_stamps`.
- **Result:** manifest regenerated from the tracked chunks: 22 streamed tars with `range_sha256` (gb1–gb22; gb22
  also keeps its whole-file sha256 row). Their `retrieved_utc` is "not recorded": the older chunks carry no stamp,
  and git dates of the chunk files (all 2026-10-15) are not retrieval dates, so none is inferred.
- **Handoff:** no science change. A re-stream of any field fills its dates.

## 2026-10-17: `arc_diff` fading calibration (pre-matching injections), registration fix, El Gordo B1–B3 search (#288)
- **Scope (owner, 2026-10-16):**
  - calibrate fades, then a measured speed-up, then a small batch only if the calibration passes;
  - plan first: `results/transients/fade_calib/PLAN.md` with addenda 3–5.
- **Tools:**
  - `arc_diff.py --inject-pre`: sources go into both raw epochs before registration and matching. Epoch 2 follows
    the chain's injection-free registration.
  - `--inject-pre-psf empirical`: per-epoch PSFs.
  - **The one chain fix:** `--reg-tile-arcsec 6`, the global shift as a tile median. El Gordo's whole-box shift was
    pinned at ±3 px.
  - `--cache-dir`: raw-data products only.
  - `scripts/fade_calib.py`: `make`, `eval`, `boxes`.
- **Failed approach, kept for the record:**
  - The first injection placed epoch-2 sources at their WCS position, so after the chain's registration shift each
    unchanged source became a 0.9 px dipole.
  - Held-out seeds 20 + 21 "failed" (false hits 0.25–0.28) because of that artefact.
  - Found by `/code-review`; corrected in addendum 4. Fresh held-out seeds 30 + 31 were used after it.
- **Calibration (box 1, held-out seeds 30 + 31; n = 12–14 per cell):**
  - vanish 26.0 AB on the review list with the sign: 14 / 14 [0.93, 1.00];
  - unchanged false hits: 1 / 40 (empirical PSF) and 4 / 40 (Gaussian, exactly at the 0.10 limit); passes §4;
  - corrected dev seeds: 6 / 40.
  - Partial fades at 27.5 AB: detected 5 / 14 (empirical) and 8 / 14 (Gaussian); on the review list 4 / 14 and
    6 / 14.
  - Known limitation: injected sources keep a 0.02–0.15 px F150W misregistration
    (`inject_shift_residual.json`); not corrected, no rerun.
  - These are small-sample figures for one box, and an injected-source false-hit fraction is not a real-sky
    false-alarm rate.
- **Batch:**
  - B1 (#286) re-screened: review list 4 → 1 (the vetted h024 position); #286 stands.
  - B2 and B3 were chosen by coverage before any difference. Review lists 0 and 0, and all 8 rejected hits were
    looked at.
  - Local vanish 26.0 AB efficiency: 5 / 7 and 6 / 7.
  - Nothing pending; no exclusion.
- **Speed-up (`speedup.json`):** a warm cache gives ×1.9 (empirical) and ×1.3 (Gaussian) on box 1.
  - The outputs are byte-identical, and the first use is not slower.
  - There is no gain in B2 and B3, where the per-stamp kernel fits take 1,466–1,948 s (1,065–1,199 stamps against
    217); that step is left for a decision.
- **Pending (not done here):**
  - the SMACS ERO → VENUS whole-box shift (2.11, −1.82) px, unchecked;
  - the kernel-stamp cost.
## 2026-10-17: `arcs` on WHL0137 (Sunrise), RELICS maps: the S1063 anti excess does not replicate (1 vs 0.15, P 0.14)
- **Why:** the S1063 replication tally needs fields never used to tune `arcs`; WHL0137 has an F200W catalogue, DJA
  v7.5 photo-z and RELICS maps (the HEAD probe of DJA v7 names found only Sunrise, SMACS, MRG0138 and RXCJ0600 among
  untested clusters; the last two lack public maps). Plan frozen first (`results/arcs/whl0137-relics/PLAN.md`).
- **New:** `whl0137-relics-glafic` model (sha256-pinned RELICS v1 maps); `arcs_rxj2129.decide` factored out of its
  `main` and reused by `scripts/arcs_whl0137.py`; `scripts/arcs_whl0137_sheet.py`.
- **Result (derived; `RESULT.md`):** Lenstool 13 / 18 aligned (control passes, 72 %), anti 1 vs 0.150, P 0.139;
  GLAFIC 14 / 19, anti 1 vs 0.232 → **frozen outcome "does not replicate"**. The anti (2194, m 24.4, g 0.24) is an
  edge-on-looking disc with the same axis in F200W and F444W (sheet looked at): intrinsic shape; not a candidate.
- **Handoff:** S1063 replication tally: MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no result,
  WHL0137 no. No untested public field with maps + F200W + DJA photo-z is left in the probe list (SOURCES.md);
  S1063 stays a single-field exploratory result.

## 2026-10-17: MACS1423 clump-pair census re-run with the fixed #273 code: unchanged (P 0.259); citable (#287)
- **Why:** the 2026-10-16 flag (below): #282 ran the census with the pre-fix `arcs_vet_deblend.fit_models`. Plan
  first: `results/arcs/macs1423-canucs/vetting/PLAN_census_rerun.md` (only the code changes).
- **Result (derived; `RESULT.md` "Step 2 re-run"):** every sample number unchanged (45 / 55 gate-passed, f̂ 0.289,
  expected anti 2.608, P(≥ 4) 0.259, P(≥ 3) 0.494); outcome `explained by clump orientation (exploratory)`. Only
  1818 changes, `single` → `undecided` (old fit pinned at S/N 3 × 10⁻¹¹); its gate still fails, so P does not move.
  No `gate_passed` flips. A second run gave identical output; sheet regenerated and looked at.
- **Handoff:** the MACS1423 census may be cited. #279 (five-field census) has its own re-run, awaiting the owner.

## 2026-10-16: El Gordo arc difference imaging, PEARLS 2022 → VENUS 2026 (one-box pilot): nothing open (#286)
- **Scope (owner):**
  - one box and one epoch pair;
  - the #277 recovery ≥ 0.50 rule is waived for this pilot only (the failure record stands; no wider scan);
  - exploratory, not blind.
- **Plan first** (`results/transients/elgordo_arcdiff/PLAN.md`):
  - 24″ box at (15.7300, −49.2530) with 11 Caminha+2023 images;
  - F150W + F444W, jwst 3.0.0 in both epochs;
  - the #275 / #277 settings, unchanged.
  - `arc_chain.py` gains an `elgordo` image list.
- **Sensitivity:**
  - full-chain brightenings 23 / 27 = 0.85 at 26.0 AB (control gate ≥ 0.80 passed), 0.78 at 27.5, 0.54 at 28.0;
  - fadings not calibrated;
  - bright-core hits (32 / 50) not reviewed.
- **Screen:** 50 hits, 5 morph `pass`, 4 review entries (all fadings, all in the arc mask).
- **Vetting:**
  - All four lie 2.6–3.9″ from one bright point source, and three are on its diffraction spikes; PA_V3 differs by
    0.84°, so the
    spikes move about 0.05″. Tool: `scripts/elgordo_spike_check.py`.
  - h024 and h031: no forced-photometry change ≥ 2σ.
  - h049: on-spike controls 6 / 8 fade alike → spike shift.
  - h043: no significant F150W change. Its F444W −4.6 % is within the program-to-program scatter of 20 bright
    compact controls (control median z −9.8; tail fraction 0.45).
- **Result:** no real change without an ordinary or instrumental explanation; nothing to `/vet-candidate`; no SN or
  variable found. No exclusion or abundance limit.
- **Deviations** (all labelled in PLAN / RESULT):
  - the spike source fix;
  - the control box widened from 16″ to 30″ (17 < 20 controls);
  - the addendum wording corrected before measuring.
- **Flagged, not re-run:** the MACS1423 census (#282) and #279 used the pre-fix `fit_models`. TASKS says not to
  cite them until they are re-run.
## 2026-10-16: `arcs` PA convention: the deblend knot axis `pa_sep` and the catalogue `pa_obs` agree (median 3.0°)
- **Why:** the MACS1423 and RXJ2129 handoffs (below) list the `pa_sep` vs `pa_obs` convention as unchecked. Plan
  frozen first (`results/arcs/pa-convention/PLAN.md`); `scripts/arcs_pa_convention.py` reads the stored S1063 and
  MACS1423 census outputs, no download.
- **Result (derived; `RESULT.md`, `summary.json`):** 18 gate-passed `two-knot` rows: median offset 3.0° (identity)
  vs 35.2° (mirrored) and 87.0° (rotated 90°) → **frozen outcome `convention agrees`**. Secondary set (66 rows,
  ellipticity ≥ 0.2): 2.5° / 46.1° / 87.5°. The S1063 1316 (78.5°) and 1557 (75.2°) knot-axis readings stand.
- **Post hoc:** MACS1423 2197 (screen anti) has its knot pair 6.6° from the prediction but its catalogue axis
  74.7° from it, so its anti class does not come from the fitted pair; #282's census null does not use `pa_sep`.
- **Handoff:** the convention item is closed for S1063 and MACS1423. Not checked on the five fields of #279 (that
  branch's census JSON). The z_phot > 15 grid-edge item (RXJ2129 entry) is still open and needs its own plan.

## 2026-10-16: `arcs` on Abell S1063: 4 background anti vs 0.52 expected; 2004 at κ ≈ 1, 2184 compatible with the tested noise model; 1316, 1557 pending vetting; public spectra cannot settle them (#273)
- **New field for the arc-orientation test** (D-024 defaults; plan committed first): CATS v4.1 maps, GLIMPSE F200W,
  DJA v7.5 photo-z. Strong-shear background: 20 / 24 aligned, **4 anti vs 0.524 (P 0.0021)**.
- **Ordinary tests (new scripts):**
  - `arcs_bands.py` gains S1063: F444W controls 18 / 18; the anti have no F444W match;
  - `arcs_faint.py` (post hoc): all anti at m ≥ 27.4, but other fields' faint ends do not show it;
  - `arcs_bgsub_shapes.py`: ICL-subtracted moments, controls 18 / 20, 3 of 4 stay anti;
  - `arcs_second_models.py`: GLAFIC / Sharon / Keeton v4 κ, γ by byte range, controls 20 / 20, all 4 stay anti.
- **Per item:**
  - 2004 explained (κ ≈ 1);
  - 1557 likely an intrinsic shape or blend in weak shear;
  - **1316 and 2184 open, unvetted, not candidates**.
- **Deviation:** no known-image check (map model; as MACS1149).
- **Data:** the 75 MB DJA photo-z tarball was streamed to the scratchpad; the F200W catalogue sits in the gitignored
  cache; the team maps were read by byte range.
- **Vetting, second run (`vetting/`, plan first):** `scripts/arcs_vet_noise.py` injects aligned Gaussians with each
  row's flux, size and ellipticity at 60 empty positions per row and re-measures them. The gate passed (min 0.9667).
  1316 and 2184 both have **P_anti 0 / 60** → not noise-explicable. Sample: 3 observed vs 0.017 expected.
  - Post hoc: at injected e = 0.2 the targets keep P_anti ≤ 2 / 60 (their own gate 60 / 60), but the all-row gate
    fails on large galaxies. At e = 0 the test cannot exclude a near-round source.
  - Independent HST axes (HFF-DeepSpace SExtractor) are also anti for both, at S/N ≈ 1.
  - Cutouts looked at: 1316 shows two knots along its axis (blend untested); 2184 is a blob 2″ from the giant arc.
  - All-VizieR query within 1.5″: no spectroscopic redshift (not stored).
- **Vetting, step 2 (`vetting/PLAN_deblend.md` + addendum first; `scripts/arcs_vet_deblend.py`):**
  - 1316 (frozen): two knots 0.208″ apart (ΔBIC 134, gate 20 / 20), the separation is the anti axis (78.5°), knot
    colours consistent (p 0.146) → clump pair, stays open. Post hoc: at its fitted flux (⅓ of the catalogue flux)
    the gate gives 0.75 < 0.8, so the two-knot call is not validated there.
  - 2184 (frozen): arc-fragment test invalid (control fails without an error floor). Post hoc 10 % floor: control
    passes, 2184's SED differs from the giant arc (p ≤ 9 × 10⁻⁶).
  - **Failed assumption found:** step 1 injected catalogue fluxes, but the 0.3″ cores are −0.47 to +3.09 mag
    fainter (1316 +1.24, 2184 +2.49). Re-run with each row's core flux (`--flux core`): gate passes; **1316 0 / 60,
    2184 7 / 60 (noise-explicable)**; sample 3 vs 0.333 expected, P 0.00039 (excess remains; 1316 and 1557 at 0).
- **Handoff:** 2184 explained by measurement noise at core flux (post hoc), not a candidate. 1316 open, unvetted,
  not a candidate. Next: 1557 through the same tests; a redshift for 1316 (MUSE or a second photo-z code); use
  `--flux core` on the other `arcs` fields (`vetting/RESULT.md` "Next").
- **Vetting, step 3 (`vetting/PLAN_1557.md` first; `arcs_vet_deblend.py --target 1557`):** 1557 is `two-knot`
  (ΔBIC 227, 0.147″), and this time the gate ran at the source's own flux and separation and passed (0.85 / 0.95);
  separation 75° from the prediction, knot colours consistent (p 0.019) → **clump pair, stays open**.
  - Post hoc (`scripts/arcs_vet_clumps.py`): a PSF-sized third point 0.29″ away on the same axis, inside the same
    catalogue segment, same colour (p ≥ 0.0069).
  - Post hoc model: a randomly oriented point pair is anti with probability 0.144 / 0.137 at g 0.43 / 0.45 and
    0.084–0.113 at g 1.6–1.9; the shape-noise null behind P 0.0021 / 0.00039 does not model clump pairs.
- **Handoff:** both remaining anti rows are clump pairs; the excess is measured against a null without clumps.
  Next: a clump-pair census of the 24 strong-shear rows with the same frozen rule (plan first; exploratory), then
  the expected anti count with clump rows. MUSE redshifts need a download decision (owner).
- **Vetting, step 4 (`vetting/PLAN_census.md` first; `scripts/arcs_vet_census.py`; exploratory):** the step-3
  deblend with an own-flux gate on all 24 strong-shear rows: gate passed 21, `two-knot` 5 (1061, 1316, 1452, 1557,
  2449; f̂ 0.238). Two-knot rows get the clump-orientation anti probability: expected anti 0.52 → 1.24, P(≥ 4)
  0.00082 → **0.026** → frozen outcome **excess remains under the clump-aware null**. P ≥ 0.05 only for k = 3 / 2 or
  f at its 95 % upper end (0.093).
- **Handoff:** 1316 and 1557 open, unvetted, not candidates. Next: z_spec from the ESO MUSE cube (needs the owner's
  download decision), else a second photo-z code or the same census on another field's anti rows.
- **Owner-corrected summary (2026-10-16; records kept):**
  - P 0.026 is exploratory and depends on a simplified ordinary model: the clump fraction is uncertain (0.093 at
    f = 0.472), and 2004's κ ≈ 1 degeneracy is not modelled.
  - Ordinary morphology, noise and model error are not excluded in general; the models' errors are not fully
    independent.
  - 2184 is compatible with the tested noise model.
- **Step 5, spectroscopy feasibility (`vetting/PLAN_spectra.md` first; `scripts/arcs_vet_spectra.py`):**
  - No catalogued redshift within 2.4″ (all-VizieR 6″ cone). Richard+2021 does not cover AS1063.
  - ESO MUSE cubes are 5.7–5.8 GB each, but SODA cutouts are 12–17 MB.
  - Lines, after the review fixes (below):
    - 1557: no usable position reaches the threshold.
    - 1316: one does, at 6000.3 Å, and it is classified as not significant (below).
    - Positions that are not usable: 37–42 % of the range and 59 % of 1557's [O II] window.
  - The median 5σ limits (1.34 × 10⁻¹⁸ for [O II] of 1557, 4.4 h; 3.37 × 10⁻¹⁸ for C III] of 1316, 2.2 h, 1.45″)
    are sensitivity estimates. They depend on the line width, channel noise, continuum and aperture assumptions,
    and they do not exclude a line anywhere in the window. They correspond to rest EW of order 240 Å / 250 Å.
  - At the present resolution (≥ 0.62″) and S/N, MUSE cannot reliably separate the 0.15–0.21″ clumps.
  - The result is undetermined. Implementation deviation: the sky flag was replaced before use.
- **Conclusion:** the spectra examined did not confirm a redshift; ordinary explanations are not excluded; the
  pause is a resource decision.
- **Owner decision 2026-10-16:**
  - Wait for 116.28VK.001.
  - 1316 and 1557 stay as pending-vetting flags with insufficient data.
  - No stacking, no whole-cube download, no new spectroscopy tool unit.
  - Reassess only for a reliable target redshift, a usable 1-D spectrum or materially better data; the arrival of
    data is not an automatic download or re-run.
  - Other authorized searches continue.
- **Final code review → fixes and a limited re-run (owner-approved; `vetting/PLAN_fixes.md` first):**
  - Fixes: usable-channel noise rescale; per-channel validity; deblend flux start and bound from the positive
    pixels; census null drops the rows the count drops. Each has a unit test (`tests/test_arcs_vet_fixes.py`).
  - Re-run used the same two MUSE cutouts and the same JWST stamps. Before-fix outputs are kept as
    `*_before_fixes.*`, with the diff in `fixes_diff.json`.
  - **Changed:**
    - 1316 rescale 2.44 → 1.73; C III] limit 4.75 → 3.37 × 10⁻¹⁸; C IV 5.51 → 3.89 × 10⁻¹⁸;
    - the 6000.3 Å peak S/N 4.77 → 6.72;
    - census P(≥ 2) without 2184 0.359 → 0.354;
    - injection-gate recalls (1316 post hoc 0.75 → 0.95 two-knot, still failing on the single side at 0.75; 1557
      0.90 / 0.95 → 1.00).
  - **Unchanged:** every class, the 21 / 24 census gates (the flux bound did not cause the 1404 / 2004 / 2184 gate
    failures), P(≥ 4) 0.026, P(≥ 3) 0.116, and `clumps_1557.json`.
  - **6000 Å peak (pre-registered checks):** valid and above threshold, but:
    - the narrow-band peak is 2.79″ away (sky PA 224°, at the edge of the valid map);
    - the 1.5″ W offset aperture is stronger (S/N 22.9);
    - the planned chance metric gives 1.83 per window search.
    - → **not significant under the calibration** (frozen class), i.e. not a line of 1316; no redshift.
    - Deviation, reported only: excluding the feature itself, no chance peak this strong elsewhere in the window,
      so the feature is real emission centred off 1316.
    - Decision to wait: unchanged.
## 2026-10-16: `arcs` on RXJ2129 with the DJA v7.0 catalogue: no result again (controls 64 % and 67 %)
- **Why:** the RXJ2129 handoff (below): 12 strong-shear rows were too few. Plan frozen first
  (`results/arcs/rxj2129-dja/PLAN.md`, `ea2feb6`); `scripts/arcs_rxj2129_dja.py` converts the DJA SEP catalogue
  (`ir` detection image) to the pipeline columns and reuses `arcs_rxj2129.main` and its outcome rule unchanged.
  Same field and models, so a re-test, not an independent field.
- **Tool check (derived; `convention.json`):** PA = θ_image + 90° matches the pipeline `sky_orientation` on 68
  matched rows (median |ΔPA| 2.8°, gate ≤ 10°). The contact-sheet axes are now drawn through the WCS.
- **Result (`RESULT.md`, `summary.json`):** 89 strong-shear background rows; aligned 57 (Lenstool) and 60 (GLAFIC),
  both under 70 %: **frozen outcome "no result"**. Post hoc (`posthoc.json`): 17 rows have z_phot > 15 (eazy grid
  edge) and hold 5 of the 10 anti; the F200W sheet (looked at, stored) shows most anti rows without a clear F200W
  counterpart or on linear structures. Deviation: `mag` is `mag_auto` (the planned `flux_iso` formula was in
  detection-image units); it enters no class.
- **Found for later:** `arcs` treats z_phot at the eazy grid edge (> 15) as background. No stored anti row on main
  is affected (all `arcs.ecsv` checked, not stored); a z_phot validity cut would need its own plan.
- **Handoff:** both public RXJ2129 catalogues used so far give "no result". The S1063 tally
  stays: MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no result. Next field options need public
  maps and F200W (MRG0138, RXCJ0600 lack public maps; SOURCES.md).

## 2026-10-16: `arcs` on RXJ2129: no result (both JWST-updated models fail the control, 8 / 12 aligned)
- **Why:** the MACS1423 handoff (below): RXJ2129 as the next independent field for the S1063 anti-excess
  replication question. Plan frozen first (`results/arcs/rxj2129/PLAN.md`, `bbe0306`); script
  `scripts/arcs_rxj2129.py` reads the Lenstool (primary) and GLAFIC (second) maps out of the 4.30 GB Zenodo zip by
  HTTP range requests and reuses `arcs_macs0647.outcome` unchanged.
- **Result (derived; `results/arcs/rxj2129/RESULT.md`, `summary.json`):** both maps pass `validate` (median κ
  relative difference 2.9 × 10⁻⁵ and 1.2 × 10⁻⁵); 12 strong-shear background rows, 8 aligned (67 %) under both
  models, so both controls fail: **frozen outcome "no result"**. Post hoc: Lenstool anti 2 vs 0.22 shape-noise
  expectation, GLAFIC anti 1 vs 0.176; these carry no weight under the rule. Cutouts looked at (not stored).
- **Failed approach:** the MAST download API returned "internal error" for the program 2767 catalogue; the public
  S3 bucket served it. A range read of the Zenodo zip dropped once on a TLS EOF; the script now retries each block.
- **Handoff:** the S1063 replication tally is MACS0417 no, MACS0647 no result, MACS1423 explained, RXJ2129 no
  result (12 strong-shear rows on a 2,061 s catalogue). A deeper RXJ2129 catalogue (DJA `rxj2129-grizli-v7.0-ir.cat`,
  all NIRCam bands) would add rows but changes the shape source, so it needs its own plan. PA conventions of the
  deblend `pa_sep` vs catalogue `pa_obs` stay unchecked.

## 2026-10-16: `arcs` on MACS1423, vetting step 2: the clump-pair census explains the anti count (P 0.259, exploratory)
- **Why:** the step-1 handoff (below): the S1063 clump-pair census on the MACS1423 rows, anti classes at each
  row's photo-z. Plan frozen first: `results/arcs/macs1423-canucs/vetting/PLAN_census.md`; script
  `scripts/arcs_macs1423_census.py` reuses #273's census functions unchanged (`43fbbbd`).
- **Result (derived; `vetting/RESULT.md` step 2, `census.json`):** 45 / 55 rows pass the deblend gate; 13 two-knot
  (f̂ 0.289). 2197 and 2322 are two-knot, 4234 single, 1818 gate-failed. Expected anti 2.608 (clump-aware) vs 0.946
  (shape noise); **P(≥ 4) 0.259 → "anti excess explained by clump orientation (exploratory)"**; k = 3: P 0.494.
  Cutouts looked at (`census_anti.png`).
- **Reading:** two independent fields with JWST-era models (MACS0417, MACS1423) do not replicate the S1063 anti
  excess under their nulls; S1063 stays a single-field exploratory result (P 0.031 clump-aware, #273). Not a candidate.
- **Handoff:** the replication question needs a field where S1063-like anti rows survive the clump-aware null; the
  next independent field is RXJ2129 (six JWST-updated models, Dhanasingham et al. 2026; plan first). PA conventions
  of the deblend `pa_sep` vs catalogue `pa_obs` are unchecked.

## 2026-10-16: `arcs` on MACS1423 (CANUCS DR1 maps): the frozen rule says the S1063 anti excess replicates at screen level; after ICL subtraction it is marginal (post hoc P 0.071)
- **Why:** the MACS0647 handoff said MACS1423 lacked a public model; CANUCS DR1 has a JWST-era Lenstool model for it
  (Desprez, preliminary v1, 5 spectroscopic systems). New entry `macs1423-canucs-maps` (`validate`: κ reproduced to
  3.0 × 10⁻⁵). Plan and `outcome()` committed before the run: `results/arcs/macs1423-canucs/PLAN.md`,
  `scripts/arcs_macs1423.py`.
- **Screen (derived; `results/arcs/macs1423-canucs/RESULT.md`, `summary.json`):** control 44 / 55 aligned (80 %);
  **anti 4 vs 0.949, P 0.016 → frozen outcome "replicates"** (screen level). Cutouts looked at: 1818 on the BCG's
  ICL, 2197 one knot of a clumpy chain, 2322 a tiny faint blob, 4234 a bright galaxy at the g_min threshold.
- **Vetting step 1 (plan first; #273's scripts at `43fbbbd`, unchanged; `vetting/RESULT.md`):** ICL subtraction
  keeps 2197, 2322, 4234 anti and moves 1818 to `mixed` (controls 40 / 43); measurement-noise injections (gate
  100 %) give P_anti ≤ 0.017 per row → frozen outcome "excess remains" vs measurement noise. **Deviation, post hoc
  (`vetting/posthoc.json`):** the scripts classify at z_s = 2 only, so the frozen count includes 1758 (aligned at its
  z_phot 6.38); the 3 screen anti that stay anti vs the shape-noise expectation give P(≥ 3) 0.071.
- **Reading:** not a candidate. Two independent fields with JWST-era models now give one non-replication (MACS0417,
  P 0.195) and one screen-level replication that becomes marginal after ICL subtraction. The `arcs` shape-noise null
  covers intrinsic shapes only; clumpy fragments (2197 by eye) are the next ordinary test.
- **Found for later (`SOURCES.md`):** RXJ2129 has six JWST-updated models (Dhanasingham et al. 2026, Zenodo 4.3 GB
  zip, range-readable); MRG0138 and RXCJ0600 have JWST-era models without public maps.
- **Handoff:** done in the entry above (clump-pair census); then RXJ2129 as a third independent field (plan first; check the
  GLAFIC ZS = 3 header).

## 2026-10-16: `arcs` on MACS0647 as a second independent test of the S1063 anti excess: no result (both controls fail)
- **Why:** after MACS0417 (#280), the next field with JWST F200W, a DJA photo-z catalogue and public lens models.
  Plan and outcome rule frozen and committed before the run: `results/arcs/macs0647-clash/PLAN.md`,
  `scripts/arcs_macs0647.py` (`outcome()`, unit-tested). New model entries `macs0647-clash-nfw` (primary) and
  `macs0647-clash-ltm` (CLASH Zitrin v2 maps; `validate` reproduces κ and z = 2 μ to ≤ 3 × 10⁻⁵).
- **Result (derived; `results/arcs/macs0647-clash/RESULT.md`, `summary.json`):** JWST 1433 epoch 1 F200W: PIEMD + eNFW
  10 / 15 background rows aligned (67 %), LTM-Gauss 7 / 14 (50 %): **both controls fail → no result**. Post hoc:
  the primary failure is one row from the threshold and passes under one of four 0.3″ frame shifts (10 / 14; anti
  stays 2); epoch 2 (deviation, not deciding) gives 13 / 18 aligned, anti 2 vs 0.425 (P 0.068).
- **Reading:** all three HST-era map models tried in the two replication fields failed the alignment control (one
  marginally); the one JWST-era model passed. The S1063 excess stays a single-field exploratory result (one non-replication, one
  field that cannot test it).
- **Data:** CLASH maps (70.6 MB each) cached and deleted after the run; the DJA photo-z tarball was streamed.
- **Handoff:** a further replication needs a JWST-era model on a field with F200W and photo-z. The remaining DJA
  photo-z cluster fields (RXJ2129, MRG0138, RXCJ0600, rj0018p1626) have no JWST-era model pinned here (not searched
  further in this run); MACS1423 (CANUCS photo-z) still lacks a public model.

## 2026-10-16: `arcs` on MACS0417 as an independent test of the S1063 anti excess: does not replicate
- **Why:** the S1063 anti excess (#273, #279) was found post hoc in one field. Plan before any run:
  `results/arcs/macs0417-relics/PLAN.md` (D-024 rules unchanged, control ≥ 70 % aligned, replication if P < 0.05).
- **New model entries:** `macs0417-relics-lenstool` (RELICS v1 maps; reproduce the published κ and z = 2 μ to
  ~2 × 10⁻⁵) and `macs0417-canucs-maps` (CANUCS DR1 preliminary maps; κ from the deflections matches to 3 × 10⁻⁵).
- **Result (derived; `results/arcs/macs0417-relics/RESULT.md`):**
  - run 1, RELICS v1 (HST-era): control fails, 39 / 61 aligned (64 %); its 8 anti are not interpreted;
  - run 2, CANUCS v1 (chosen after run 1 failed, addendum A written before running it): 37 / 49 aligned,
    **anti 3 vs 1.52 expected, P 0.195 → does not replicate**. Cutouts looked at: a low-surface-brightness smudge,
    a compact knot, a source on a detector stripe.
- **Reading:** the S1063 excess stays a single-field, exploratory result. An HST-era model can fail the alignment
  control in a JWST-depth catalogue (most run 1 misalignment at g_min ≥ 1).
- **Data:** three CANUCS maps (85–89 MB each) were cached in the session and deleted after the run.
- **Handoff:** no further `arcs` field is queued for the S1063 question; MACS1423 has CANUCS photo-z but no public
  model was found in this run.

## 2026-10-16: No-injection control at vetoed SMACS injections: mixed; vetoed and passed positions both sit on pre-existing negative structure
- **Why:** handoff of the review-list unit: off the arc mask, morphology vetoes most recovered SMACS injections; was
  that pre-existing residuals (H1) or the injection itself (H2)? Plan before measuring:
  `results/transients/veto_control/PLAN.md`; code `scripts/arc_veto_control.py` (unit-tested). No rule changed.
- **Result (derived; `results/transients/veto_control/RESULT.md`, `compare.json`):** off the mask (where all
  vetoes are), on the re-run no-injection map, 19 / 19 rosette or dipole positions and 15 / 19 passed ones carry a
  negative region (|S| ≥ 3) touching 0.8″. Frozen rule: **mixed** (neither H1 nor H2 as defined). Post hoc: for 11
  of the 19 vetoed (8 of 19 passed) that region is under the position itself. By eye (sheet looked at): vetoed stars
  mostly sit on compact ± core residuals, spike stripes or a bright neighbour's residual field.
- **Deviations:** the whole-box row (H1) is diluted by in-mask passes and not used; the re-run `hits.ecsv` matches
  the stored one to 5 × 10⁻¹² in σ (not stored), not byte for byte.
- **Handoff:** next, if wanted: location-aware lobes (outside the region under the star) on injected and
  no-injection maps. Any morphology-rule change needs the owner's go.

## 2026-10-16: Arc difference imaging with position as a label: known cases kept, review burden small, injection efficiency fails (0.34 < 0.50)
- **Why:** owner decision of 2026-10-16: position becomes a label and review priority, not a veto, and every other
  criterion stays. Plan and acceptance rules were written before any new count:
  `results/transients/review_list/PLAN.md`. Code: `scripts/arc_chain.py review`, `inject-review`.
- **Result (derived; `results/transients/review_list/RESULT.md`):**
  - **R1 (development controls, not independent):** 6 / 6 are on the review list (Atalanta A/B; Yan+2023 D21-W1,
    W2, S1, S2).
  - **B1 (burden):** 4, 1, 0 and 1 added entries on SMACS ERO → VENUS, Sunrise o052, Sunrise o120 and the MACS0416
    Warhol box. Of the 6 added entries, 3 are known real transients, 1 was vetted with no ≥ 2σ change, and 2 are
    artifacts by eye (h039 SMACS, h005 Sunrise o052; not vetted by photometry).
  - **R2 fails:** SMACS whole-box efficiency (hit, unflagged, morph pass) is 0.34 at 27.5 AB (0.50 in the mask, 0.25
    outside it). Off the arcs, morphology vetoes most of the recovered stars (8 rosette, 5 dipole, 3 extended of 29).
- **Decision per plan:** no new box was searched. The review lists and the failing case are saved. The two by-eye
  entries remain open.
- **Handoff:** a cheap check would show whether the off-arc vetoes come from neighbouring sources (the MACS0416 pattern of
  2026-10-15): a no-injection control at the vetoed stars' positions. Any change to the morphology rules needs the
  owner's go (owner, 2026-10-16: no further veto tuning without a decision).

## 2026-10-16: Full-chain known-case check of arc difference imaging: MACS0416 4 / 4 pass, SN Atalanta fails at the position stage
- **Why:** the owner asked that known real signals pass the whole chain (detection, morphology, position, multi-band)
  before more arcs are searched. Plan before any run: `results/transients/arc_chain/PLAN.md`. Post-hoc arc mask
  (image-based, frozen parameters) in new `scripts/arc_chain.py`, unit-tested.
- **Result (derived; `results/transients/arc_chain/RESULT.md`):**
  - **MACS0416 Yan+2023.** The 4 transients detected in o211 → o212 pass every stage; 3 of them are non-trivial
    tests of the mask, since D21-W1 is 0.19″ from a catalogued image. D21-S2 sits 1.43″ from its
    catalogued image, so a 1″ rule would have dropped it.
  - **SMACS Atalanta A/B.** Detected and morph `pass`, but outside the mask (0.76–0.86″) as well as outside 1″. The
    host light at those positions is below the mask threshold (0.30–1.78 σ).
  - **SMACS full-chain injection efficiency inside the mask:** 0.50 at 27.5 AB and 0.31 at 28.0 AB (3 seeds). The
    pre-morphology per-band figures were 0.82 / 0.76 (SMACS) and 1.00 / 0.97 (Sunrise).
- **Failed approach / plan error:** Earendel was listed as an independent mask check, but it is catalogued image 1.1e
  and seeds its own component.
- **Limits:**
  - the mask misses transients on host light outside the dilated, seeded components, by construction;
  - SMACS in-mask samples are small (26 and 29 stars);
  - there is no masked full-chain efficiency for MACS0416 or Sunrise.
- **Handoff:** owner decision before the next new arc data. The frozen rule counts the chain as validated on its
  independent cases, but a known real transient (Atalanta) still fails. Not started; it needs the owner's go:
  - report every morph `pass` regardless of position, with position as a label rather than a veto;
  - a host-segmentation position rule (tool work, so the owner decides).

## 2026-10-16: SMACS 0723 arc difference imaging: Atalanta recovered, no candidate; h061 undetermined (near-star spikes); the 2024 → 2026-07 pair fails its control
- **Why:** the Sunrise handoff names SMACS next; a catalog grid misses transients blended into arcs (D-027 addendum
  2026-10-15j). Plan before the run: `results/transients/smacs_arcdiff/PLAN.md` (24″ box on the system 5 arc, SN
  Atalanta as the known-case control, frozen "on an image" rule = `classify` in new `scripts/smacs_arcdiff_images.py`).
- **ERO o001 → VENUS o057 (F150W + F444W, derived):** Atalanta A, B recovered (S +49.5 to +58.2, both morph passes);
  injections 0.82 / 0.76 at 27.5 AB per band. 73 hits, 0 `vet` under the frozen 1″ rule, **but that radius
  fails the known case** (Atalanta is 1.59–1.69″ from its catalogued images; found in review). Post hoc 2.0″:
  h063 (pass, 1.37″ from 6.1) shows no ≥ 2σ change in multi-epoch forced photometry (F150W −16.0 ± 10.4 nJy).
  **h061 open:** on image 12.1 (box-edge veto; S depends on the box), flat 2022 → 2026-06, but F444W +35.6 ± 3.4 nJy
  in the 2024 GO-4043 mosaic, where a stripe crosses it by eye (spike geometry not computed). No candidate so far.
- **GO-4043 → DD 12774 (F115W + F444W; added, not in the PLAN):** Atalanta not a hit (F115W S ≈ 2.4; forced F115W
  13.7 ± 16.7 nJy; band depth and SN colour not separated), injections 0.26 / 0.34 at 27.5 AB: no null from this pair. Its one pass, h000, is a point
  source only in the 2024 mosaics (F115W 2688 nJy in 2024 vs 49 ± 17 nJy in 2026-07; F090W–F444W 7–49 nJy in every other epoch; `hit_lightcurve.py`), 0.081″
  from TNS AT 2024jfz: known transient, not a candidate.
- **h061 follow-up (PLAN addendum 1, frozen before the run):** new `scripts/stripe_phot.py` subtracts the 2024
  stripe's across-profile (PA 65.5°) in every F444W mosaic; 2024 stays 2.39σ above the other epochs →
  `undetermined` under the frozen rule. Its injection check turned out tautological (the source never enters
  its own profile; stated in RESULT). Post hoc: h061 is 4.70″ from a bright star whose spikes rotate per visit;
  4 / 17 compact controls within 7″ of it reach |z| ≥ h061's 14.2 in the same pair (0 / 42 beyond, but they fade
  where h061 brightens), and 7 / 34 positions along the same 2024 spike reach |Δ| ≥ its 35.6 nJy. **Not
  distinguishable from bright-star spike systematics with these tests; not a candidate.** Reopen on a PSF model
  of the star (spikes) or a counter-image change (RESULT.md).
- **Run time:** each 24″ two-band `arc_diff` run took ≈ 1 min at `--procs 4` with `OMP_NUM_THREADS=1` (not stored).
- **Handoff:** more SMACS boxes (systems 1–4, 6–18); a counter-image check for AT 2024jfz (1.8″ from image 6.1);
  El Gordo arcs (Sunrise o010 → o120 done, #274).
## 2026-10-16: Sunrise arc difference imaging, o010 → o120 (F277W + F356W): 0 candidates on the arc
- **Rules:** fixed before the run in `results/transients/sunrise_arcdiff/PLAN.md` addenda 1–2:
  - settings as for o052;
  - a band counts if its recovery at 27.5 AB is ≥ 0.8;
  - "on the arc" means within 1.0″ of a Scofield+2025 image;
  - a candidate must pass morphology, be on the arc and appear in ≥ 2 bands.
- **Deviation:** the four-band run gave no output in 90 min, so long-wavelength only. Short-wavelength-only changes
  are not covered.
- **Result (derived; `o010_o120/`):**
  - injection recovery at 27.5 AB is 1.00 (F277W) and 0.97 (F356W);
  - 12 hits: 10 rosette, 1 dipole, 1 edge, 0 morphology passes; all ≥ 3.87″ from every catalogued arc image;
  - looked at on the sheet: point-spread-function rotation residuals, a disk and the map edge; the Earendel control
    is clean.
  - **0 candidates.**
- **Also:** the TASKS line for the 7 undecided Abell 2744 orphan pairs now states the owner's scope. A redshift
  difference argues against lensing, equal redshifts would not confirm it, and not pursuing them now is a resource
  decision.

## 2026-10-16: Sunrise arc difference imaging, o010 → VENUS o052: 0 candidates on the arc; o120 pair still to run
- **Why:** the Sunrise catalog grids are null, but a catalog grid misses transients blended into an arc (PLATE-23a,
  D-027 addendum 2026-10-15j); `arc_diff.py` had never run on the Sunrise arc. Plan before the run:
  `results/transients/sunrise_arcdiff/PLAN.md`.
- **Run (derived):** 24″ box on Earendel (holds the arc's catalogued images), `--kernel-px 4 --kernel-stamps --inject 100`, F150W + F444W
  (jwst 2.0.1 vs 3.0.0); injections on bright pixels recovered 0.86 / 0.83 at 27.5 AB, 0.14 / 0.28 at 28.0.
- **Result:** 9 hits; `arc_diff_morph.py` passes 4. On the sheet (`o010_o052/sheet.jpg`, new
  `scripts/arc_diff_sheet.py`) all 4 are off the arc: bright-core residuals (h001, h002), an edge-on disk (h007), a
  compact-core dipole at the box border (h005); all hits ≥ 3.98″ from every Scofield+2025 multiple image (post hoc rule). **0 candidates on the
  arc's images.** Earendel is not a hit (S −5.2 F150W, −1.5 F444W; stamp clean).
- **Failed approach (times not stored):** two `--kernel-stamps` runs without `OMP_NUM_THREADS=1` gave no output in
  ≈ 20 min (known, CHANGELOG 2026-10-15). The o120 run at `--procs 2` did not finish its first two SW bands in
  ≈ 45 min and was stopped.
- **Deviations:** `--inject 100` instead of the PLAN's `--inject-grid`; o120 postponed; "on the arc" defined post hoc
  (RESULT.md).
- **Handoff:** run o010 → o120 alone with `--procs 4` (the next highest-value step on this arc); then the SMACS 0723
  and El Gordo arcs.

## 2026-10-16: Abell 2744 orphans: per-pair vetting of the 11 escalated pairs: 4 ordinary, 7 insufficient data, 0 anomalies
- **Plan and timing:** `results/orphan_pairs/abell2744/vetting/PLAN.md` was written before measuring. Its addendum
  (E2 controls, `classify` / `e2_valid` as unit-tested functions) came after the first orphan measurements, so it is
  post hoc for the orphans.
- **Tool:** `scripts/orphan_vet.py` reads UNCOVER boxes by S3 byte range, and `--classify` runs and stores every
  VizieR query. Nothing large was downloaded.
- **Fixes after review:**
  - the "LW stack" had summed a misaligned band; stacking now requires member pixel positions to agree to ≤ 0.1 px,
    which leaves F277W only, plus F444W for #7 and #10;
  - E4 is now a stored flux + 3σ upper bound;
  - #3's E1 strip excess fell from 3.2σ to 1.2σ.
- **E2 validation** on 11 CATS pairs ≤ 4″ apart: in every control one member reaches 3σ in at most 1 band; 1 of 7 measured
  |sb_z| > 3 (rule ≤ 10 %). So E2 is not valid and supports or excludes nothing.
- **E5/E6:**
  - no public spectroscopic redshift lies within 1.5″ of any member (Price+25, Wang+24 `zsp`);
  - same-z neighbours number 0–3 per pair.
- **#7, member a:** UNCOVER DR3 detects it 0.006″ from our aperture. It is below 3σ only in our conservative
  photometry.
- **Classes** (`classification.json`):
  - ordinary: #1 (visual artifact flag), and #5, #6 and #14 (E1 strip excess 3.3–4.8σ);
  - insufficient: #2, #3, #7, #9, #10, #11 and #13;
  - anomaly: none.
- **Separate from the #269 population null and its ~0.3–1 % per-deflector efficiency:** nothing here is a candidate.
- **Handoff:** the deciding data are spectra of both members. The no-new-data route needs a validated PSF-matched
  morphology tool. Neither is in this unit.

## 2026-10-16: Process: "Before writing results" rules in scripts/CLAUDE.md
- **Why:** reviews of #262, #266 and #269 each found 8–12 problems, mostly of three kinds:
  - frozen rules applied loosely;
  - numbers not traceable to a committed file;
  - overclaiming wording.
- **Change:** `scripts/CLAUDE.md` gains a short section with five rules:
  - computable frozen rules, with functions and tests where possible;
  - every number traceable to a committed JSON/ECSV, or labelled "not stored", and ranges cover only the items
    classified;
  - narrowest wording for null / not affected / consistent with chance / equals / low completeness and for any causal
    reading;
  - deviations labelled;
  - ruff format and fix before ruff check.
- `.claude/skills/research-cycle/SKILL.md` step 8 points to the new section.
- No tool, result or threshold changed.
- **Open:** the Abell 2744 orphan vetting (#271) is paused unfinished; its state is in
  `results/orphan_pairs/abell2744/vetting/STATUS.md` on its branch.

## 2026-10-16: Orphan-pair dark-deflector screen on Abell 2744: null under the frozen rule; 11 top orphans unvetted
- **Plan before the run** (`results/orphan_pairs/abell2744/PLAN.md`, committed first): the D-048/D-055 rules
  unchanged. An excess needs P < 0.05 under both null (e) and null (f). It is the first run of this statistic on this
  field, which is exploratory, not blind.
- **Tool change:** `orphan_pairs.py` gains `FIELDS["abell2744"]` (DJA v7.2-fix phot and zout, already pinned; the zout
  is a plain file). `inject_pairs.py --fields abell2744` is allowed.
- **Checks:**
  - alignment 0.02″ against the published images;
  - **no positive control** (0 `published` pairs at 0.3–3″);
  - injection efficiencies match the deep fields within noise (point 0.30 % / 0.95 % per deflector at θ_E 0.3″ /
    0.7″; W1 15 % at 1.5″), so completeness is low here as everywhere; the cluster magnification of the injected
    images is not modelled, and the pooled `limits.json` is not valid for a cluster field;
  - artifacts in the top 15: a mosaic edge (#12), a star spike (#1), one off-footprint (#8).
- **Result (derived):** 9,385 sources, 174 SED-matched close pairs, 51 orphans against 43.8 / 42.4 expected; P 0.16 /
  0.11. **Null under the frozen rule.** The excess over null (a) persists under the redshift nulls (c) and (d) (P 0.016 /
  0.021) and disappears under the conditioned nulls (e) and (f).
- **Top orphans:** 11 of the top 15 meet the frozen escalation rule. They are unvetted and not candidates until
  vetted; the count test cannot classify individual pairs.
  - The per-pair `/vet-candidate` step is postponed (a deviation from the plan).
  - A first sheet pass with the D-051 categories finds 5 companions or group members, 2 possible knots, 1
    artefact-affected pair and 3 featureless faint pairs.
- **Data:** the 233.5 MB phot file was downloaded to the cloud scratchpad and deleted after use.
- **Code fixes after review:**
  - `inject_pairs.py` refuses to pool cluster fields into `limits.json`;
  - `orphan_pairs.lens_check` no longer falls back to the placeholder DJA `mu` outside the CATS maps.
- **Handoff:** the open ordinary check is `/vet-candidate` on the 3 featureless pairs (#9, #11, #13) and the 2 possible
  knots (#2, #3). MACS0417 and MACS1423 cluster pointings need published image lists.

## 2026-10-16: Abell 2744 `arc_diff` stripe, spike and offset-core vetoes on the annulus cut: they remove what they target, but other artifacts pass; not adopted
- **Hypothesis before measuring (#265 handoff):** the 31 extra real passes of the v2 annulus cut are detector
  stripes, spike fragments, compact-core residuals offset from their peak and faint compact fades; vetoes aimed at
  the first three keep the injected point brightenings on smooth light.
- **Vetoes (written before the run; ASSUMPTIONs), applied only to hits the v2 cut calls extended:**
  - *line coherence* (stripes and spikes are lines in S): for position angles 0–175° in 5° steps, the signed median
    of S along each half-line from 0.25″ to 1.0″ from the hit; the hit is vetoed if, at some angle, **both**
    half-line medians have the hit's sign and the smaller is ≥ 0.25 |S_hit| and ≥ 1;
  - *offset core*: an epoch-1 local maximum 0.15–0.45″ from the hit with contrast ≥ 20 annulus σ sends the hit back
    to the peer cut (as a compact hit).
- **Decision rule (written before the run):** adopt if the 28-mag chain efficiency is ≥ 0.30 with 27.5 mag ≥ 0.60,
  real peer-stage passes on the 4 tiles are ≤ 1.5 × the old 31 (≤ 46), **and** the sheet of newly passing real
  hits shows at most 2 recognisable stripes, spikes or core residuals.
- **Tool (derived):** `scripts/arc_diff_extended.py` (`line_coherence`, `ext_pass_vetoed`, columns `line_frac`,
  `line_theta`, `core_off_contrast`); `arc_diff_inject_chain.py --extended --vetoes` (stages `peers_veto` /
  `confirm_veto`); `arc_diff_extended_eval.py` adds a `veto` column. Unit-tested on a synthetic stripe, an isolated
  point and an offset core.
- **Run:** the 8 injection maps and the 4 real-tile maps re-made with the committed `arc_diff.py` commands (12 runs,
  4 at a time with `OMP_NUM_THREADS=1`, ≈ 6 min; S3 byte ranges, maps in the scratchpad only). Stage counts up to
  `peers` reproduce #264 exactly.
- **Result (simulated stars in real maps; real passes `derived`):**

  | version | 27.5 mag | 28.0 mag | real peer-stage passes (o001-confirmed) |
  |---|---|---|---|
  | peer cut (#261) | 0.637 | 0.188 | 31 (16) |
  | annulus v2 (#265) | 0.675 | 0.375 | 62 (45) |
  | **annulus v2 + vetoes** | **0.650** | **0.338** | **46 (31)** |

  The efficiency and count parts of the rule pass (46 is exactly the 1.5 × limit).
- **Looked at both sheets** (`extended/sheet_vetoes_removed.png`, `sheet_vetoes_newly_passing.png`):
  - the 12 hits the vetoes remove from v2 are all artifacts: 4 detector stripes (h270, h299, h331, h412), a spike
    (h321), 2 bright-star spike fans (h612, h638) and 5 compact-core residuals (h312, h344, h562, h607, h657);
  - the 19 that still pass and the peer cut vetoed include **≥ 4 recognisable artifacts**: residuals in a bright
    star's halo (h292, h317), mosaic-edge structure (h303, h564; h559 next to a vertical stripe) and h183, the edge-on
    galaxy dipole whose offset-core contrast is just under 20. The rest are faint fades (S −5 to −7) on galaxy
    outskirts; no positive point brightening on an arc.
  - **Sheet rule fails → not adopted.** The vetoes stay in the code (off by default) for a later version.
- **Consequence:** #261's "0 lensing candidates" still holds only at ≳ 36 nJy (#264); no new candidate.
- **Handoff:** what is left are bright-residual neighbourhoods (|S| ≫ 5 within ~1.5″) and coverage edges. A third
  version would need both vetoes and a new sheet check; each round has cost ~0.5 h for ×1.8 at 28 mag, so moving
  on from this tiling (the 1176 registration is done, #266) is the better use of time unless a fainter limit
  becomes decisive.
## 2026-10-16: PEARLS 1176 o221 vs UNCOVER registration on Abell 2744: a 0.027″ shift, no 0.3″ offset; h182 stays closed
- **Plan before measuring** (`results/transients/a2744_grid_alt/reg1176/PLAN.md`, committed first):
  - controls from the official level-3 catalogues (compact, isolated, AB 21–25.5), with a held-out half B by crc32 parity;
  - rule 1: M1 (affine) instead of M0 (shift) if it cuts B's RMS by ≥ 20 % with slopes ≥ 3σ;
  - rule 2: a band passes if |B median| ≤ 0.010″ and B RMS ≤ 1.5 × the ALT-vs-UNCOVER baseline.
- **Result (derived; `reg_offsets.py`, `reg1176/RESULT.md`).** In all 7 shared bands, 1176 sits +0.018…+0.027″ in RA
  cosδ and +0.006…−0.014″ in Dec from UNCOVER at h182.
  - Rule 1 picks M1 in F150W, F200W and F277W (slopes ≤ 0.007″/arcmin) and M0 elsewhere.
  - Every band passes rule 2. F115W is weak: 7 calibration sources and 10 held-out.
  - No control is off by > 0.11″. Near h182 the local shifts are within about 0.01″ of the global one.
  - The ALT baseline has its own +0.013″ RA offset; the plan had assumed none.
- **Image check** (`reg_imgcheck.py`, F356W, 80″ box): the FITS-header WCS used by `hit_lightcurve.py` agrees with
  the catalogue centroids to ≤ 0.008″ (median). **#263's by-eye "≈ 0.3″ offset" on c63 is not a 1176 registration
  offset.** The cause is unexplained; that control came from an unsaved first draw.
- **Re-measurement** (`hit_lightcurve.py --offsets`, `--only-program`):
  - **Reproduction:** the uncorrected rerun reproduces #263's 632 1176 fluxes exactly.
  - **Size:** the shift (≈ 0.4 px LW, ≈ 0.9 px SW) moves on-arc fluxes by a median of 1–3σ.
  - **h182:** z_cal in the 1176 pairs is now −0.5…+1.2, so it **stays closed**. This is exploratory: h182 and its
    controls had been seen before.
  - **Control spread:** it falls 27–36 % in F200W and F410M but rises 15 % in F356W, so registration does not explain
    the F356W on-arc spread.
- **Possibly affected at a smaller level:** the UNCOVER→ALT pairs of #261, #263–#265, through ALT's own uncorrected
  0.013″ shift. They were not re-measured.
- **Review fixes (post hoc, labelled in RESULT §5):**
  - rule 1 is now applied per axis as written;
  - a clip floor stops a fit from collapsing to one source (F115W had);
  - the pixel scale is corrected.
  No threshold changed; no new candidate.

## 2026-10-16: X2 S6a archival brief (Markdown + PDF) and README results entry; S6a stays paused
- **Added:** `docs/results/s6a_5d_rotating_wormhole_modes.md` and `.pdf` (3 A4 pages), a short brief of the S6a
  result built only from `X2_s6a_summary.md`, `X2_s6a_repro.md` and `X2_s6a_prior_work.md`; links pinned to a57b824
  (S6a files unchanged on main 3a80e18). No computation re-run, no new physics.
- **PDF route:** pandoc `--mathml --section-divs` to standalone HTML with embedded A4 CSS, printed with the Playwright
  Chromium (`--headless --print-to-pdf --no-pdf-header-footer`); pages checked as images, links checked (HTTP 200).
- **README:** new "Research results" section with the one S6a entry (scope, PDF, brief, reproduction package; no
  human expert review yet).
- **Handoff:** S6a remains paused; the next step is still a human expert review, the owner's call.

## 2026-10-16: Abell 2744 `arc_diff`: a local-annulus cut for hits on extended light doubles 28-mag efficiency but lets artifacts through; not adopted
- **Hypothesis before measuring (#264 handoff):** the peer cut vetoes faint point brightenings on smooth light because
  its brightness-bin spread is set by compact sources; a cut that keeps the peer test only at compact epoch-1 peaks
  and otherwise tests S against the local S scatter recovers them without new false passes. Decision rule
  (ASSUMPTION, written before the run): adopt if the 28-mag chain efficiency rises to ≥ 0.30 with 27.5 mag ≥ 0.60
  **and** real morphology passes surviving the peer stage on the same 4 tiles at most double.
- **Tool (new, derived):** `scripts/arc_diff_extended.py` (compact = epoch-1 local maximum within 0.15″ standing out
  from the 0.3–0.9″ annulus; otherwise z_ann = (S_hit − annulus median S) / annulus robust σ, other hits masked,
  cut |z_ann| ≥ 3); `arc_diff_inject_chain.py --extended` counts it as stages `peers_ext` / `confirm_ext`;
  `scripts/arc_diff_extended_eval.py` applies it to the real passes. Unit-tested on synthetic maps.
- **Run:** the 8 #264 injection runs and the 4 real tiles re-made with `arc_diff.py` (commands in the committed
  `summary.json` files; S3 byte ranges, maps in the scratchpad only). The injected stars and hits reproduce #264 exactly.
- **v1 (pre-written; compact = peak ≥ 2 × annulus median):** 28 mag 0.19 → **0.39**, 27.5 mag 0.64 → 0.68; real
  peer-stage passes 31 → **89** (×2.9) → rule fails. Looked at the 58 added passes: mostly fades on isolated faint
  compact sources. The ratio test fails because the mosaics are not background-subtracted (sky pedestal: median
  epoch-1 contrast of real passes 1.26), so faint compact sources counted as extended.
- **v2 (post hoc fix; compact = peak ≥ 5 annulus σ above the annulus median):** 28 mag **0.375**, 27.5 mag 0.675; real
  31 → **62** (×2.0, on the rule's edge; o001-confirmed 16 → 45). Looked at all 31 added passes
  (`arcdiff_tiles/extended/sheet_newly_passing.png`): detector stripes (h270, h299, h331, h412), spike fragments (h183,
  h321, h638), faint compact fades, knots on galaxies, and 7 positive hits that are all compact-core residuals of
  bright galaxies (the hit is > 0.15″ from the peak, so no compactness is measured). **None is a point brightening on
  an arc. Not adopted:** v2 is post hoc and the sheet shows that the peer cut was also doing artifact rejection.
- **Failed approach:** the first runs of this cycle used 4 `arc_diff.py` processes without `OMP_NUM_THREADS=1`; load
  15 on 4 cores, none finished in 16 CPU-min each; with one thread each a run takes ≈ 1.5 min (scripts/CLAUDE.md
  rule, now confirmed for `arc_diff.py`).
- **Limit of the comparison:** the real "old" verdict is rebuilt as |z_peers| ≥ 3 or no peers from `passes.ecsv`;
  over all 667 passes this keeps 185, not the 196 #261 reports (the injections use the stored `stored_pass`).
- **Consequence:** #261's "0 lensing candidates" still holds only at ≳ 36 nJy (#264). Outputs:
  `arcdiff_tiles/extended/` (`inject_summary.json`, `real_passes_4tiles.ecsv`, the sheet).
- **Handoff:** a replacement needs explicit stripe and spike vetoes (row/column-coherent S; position along a bright
  star's spike angles) and a compactness rule for hits offset from their source's peak before the annulus cut;
  re-calibrate on these injections and re-check the sheet. Alternatively accept 36 nJy as the tiling's limit and move
  on: the PEARLS 1176 registration offset (#263) is still unmeasured.

## 2026-10-16: Abell 2744 UNCOVER vs ALT `arc_diff` chain completeness: the peer cut halves 28-mag efficiency
- **Question:** what fraction of point brightenings on arcs and galaxy light survives the #261 tiling chain (hit,
  not `near_bright_core`, morphology, peer-population |z| ≥ 3, same-sign S ≥ 3 in UNCOVER→ALT o001)? No decision
  rule was written beforehand; this is a calibration run, and it changes the plan only if one stage dominates the losses.
- **Run (simulated stars in real maps, derived):** `arc_diff.py --inject-grid 40` (27.5 / 28.0 AB = 36 / 23 nJy, on
  pixels above the epoch-1 90th percentile, 1.5″ apart) on 4 tiles (t−1+0, t+0+0, t+0−1, t+1−1), UNCOVER→ALT o002
  and →o001 with the same stars (same epoch 1 and seed), tiling settings of #261; ≈ 2 min per run, 4 in parallel.
  New `scripts/arc_diff_inject_chain.py` runs morphology and peers and counts each stage
  (`results/transients/a2744_grid_alt/arcdiff_tiles/inject/summary.json`).
- **Result (80 stars per magnitude):**

  | mag | hit | unflagged | morph pass | peer pass | o001 confirm | chain efficiency |
  |---|---|---|---|---|---|---|
  | 27.5 | 77 | 65 | 54 | 51 | 51 | **0.64** |
  | 28.0 | 63 | 47 | 31 | 15 | 15 | **0.19** |

  The o001 confirmation costs nothing. Morphology removes 11 / 65 and 16 / 47 unflagged stars. The peer cut removes
  3 / 54 at 27.5 but **16 / 31 at 28.0**: it is the main avoidable loss for faint changes.
- **Looked at (contact sheet `inject/vetoed_28mag.png`, every vetoed unflagged 28-mag star):** the peer-vetoed stars
  are clean isolated positive points on smooth galaxy outskirts and ICL (z_stored 1.2–2.9). The peer MAD of their
  brightness bin (2–7, set by compact sources) is too wide for them. Morphology vetoes are a neighbour's rosette
  within 0.8″ (13), a mosaic edge (4) or an extended residual (3), as the morphology calibration on MACS0416 found.
- **Failed approach:** `scripts/arc_diff_peers.py` first rebuilt the uncommitted #261 peer step from its description
  (local maxima of epoch 1 within ±0.1 dex). It does not reproduce the stored `passes.ecsv` values (cut agreement 0.35–0.54,
  median |Δz| 1.2–2.6, 2–23× more peers), so the chain uses `z_stored`: S against the stored peer median and
  MAD of the 3 stored passes of the same tile nearest in `log_peak`.
- **Consequence for #261 (no new candidate claimed):** its "0 lensing candidates" holds at ≳ 36 nJy (0.64
  efficiency) on these tiles, not at 23 nJy (0.19). Of its 667 morphology passes, 471 fell to the peer cut; |z| ≥ 2
  would keep 307 (+111), and 24 / 31 of the 28-mag stars.
- **Limits:** Gaussian stars (no spikes); 4 of 33 tiles; one band (F356W) as in the tiling; `z_stored` borrows the
  peer statistics of real passes, not of the star's own position; the o001 check reads the tile map, not the
  10″ boxes of #261.
- **Handoff:** replace the peer cut for hits on smooth extended light (e.g. use peers only when the epoch-1 position is
  a compact peak, and otherwise the local S scatter in an annulus), re-calibrate on these injections, then re-screen
  the 471 peer-vetoed passes. Measure the PEARLS 1176 registration offset (from #263) before any on-arc photometry.

## 2026-10-16: Abell 2744 h182 against arc-pixel controls: within on-arc systematics; closed, not a candidate
- **Hypothesis before measuring:** h182's 2022→2023 red-band brightening (+45 % F356W; compact-control z_cal +4.9,
  #261) is a PSF/registration effect on steep extended light that compact-peak controls do not sample. Decision rule
  (ASSUMPTION, written before the run): h182 stays open only if |z_cal| ≥ 3 against arc-matched controls in ≥ 2
  independent program pairs; otherwise it closes as on-arc systematics.
- **Tool (new):** `hit_lightcurve_controls.py pick-arc`: grid positions (0.2″ step) whose 0.15″ aperture flux **and**
  annulus median both lie within ×1.5 of the hit's own (UNCOVER F356W), ≥ 0.6″ apart and from the hit. Unit-tested
  on a synthetic band with knots (only on-band knots are picked).
- **Run (derived):** 80 picks in a 32″ square box centred on h182 (corners ≤ 22.6″); 78 measured in the same 64
  mosaics as h182 (2 fell in a separate position group without a coverage query, as c08 in #261). Positions and map:
  `vet/ctrl182arc/positions.txt`, `controls_map.png` (looked at: knots on the 301 arcs, including two on h182's own
  arc, and many on the steep outskirts of compact cluster members). 5,056 measurements, 0 skipped. Command in the
  script docstring.
- **Result (derived; `vet/ctrl182arc/control_z.ecsv`):** control robust std 1.6–3.8 per pair (the compact controls'
  spread was smaller). h182 z_cal: F356W UNCOVER→ALT o002 **+2.3** (9 % of controls as extreme), →ALT o001 +1.4,
  ALT o002→o001 −1.4, UNCOVER→PEARLS +0.7; F444W UNCOVER→PEARLS +1.6, →SAPPHIRES +0.3; F410M +1.4, F277W +0.9,
  F200W +0.4, F150W −0.2. No pair reaches 3: **closed under the pre-written rule; not a candidate.** The rule's
  "independent" pairs share the UNCOVER epoch; with no pair at 3 the outcome does not depend on that.
- **Pick variance:** a first run, before a review fix aligned the annulus edge with `aperture_photometry`, drew a
  different random 80 (47 shared): F356W UNCOVER→ALT o002 z_cal +2.8 (6 % tail), every other pair ≤ 1.6. Same verdict.
- **Looked at:** tail controls in that first run changed as much as h182 (c63 +8.7σ raw, c18 +7.9σ, c12 −9.3σ). c63's
  stamps show a galaxy-outskirt position, and its PEARLS 1176 cutouts are offset by ≈ 0.3″ against the cross
  relative to the other programs: a mosaic registration difference, which moves flux on steep gradients.
- **Sensitivity:** with this control spread a real change on h182's knot needs raw z ≈ 11 (≈ +31 nJy, +56 %) in
  F356W UNCOVER→ALT o002 to reach z_cal 3.
- **Blocked:** TNS for h003 (www.wis-tns.org answers 403 from its own load balancer, not the proxy); h003 stays an
  ordinary SN-like transient with that check undone.
- **Handoff:** the `--inject-grid` completeness run on 2–3 Abell 2744 arc tiles is next; the PEARLS 1176
  registration offset should be measured (one shift per mosaic) before any further on-arc photometry with 1176.

## 2026-10-16: Abell 2744 UNCOVER vs ALT F356W `arc_diff` tiling and multi-epoch vetting of 6 priority hits: one SN-like transient, one variable, 0 lensing candidates
- **Hypothesis before measuring:** difference imaging of the whole UNCOVER o001 (2022-11) ∩ ALT 3516 o002 (2023-11/12)
  F356W overlap recovers PLATE-23a and the grid's real changes g1 and g2, and every other morphology pass is a
  star/spike residual, an ALT single-visit artifact, a mosaic-edge effect or a registration residual on a core.
  Decision rule (ASSUMPTION, written before the run): same sign at |S| ≥ 3 in UNCOVER→ALT o001 (9 days after o002)
  **and** |S| < 3 in ALT o002→o001.
- **Run (derived):** `arc_diff.py --band F356W <UNCOVER t003> <ALT o002> --half-arcsec 30 --min-bands 1 --kernel-px 4
  --kernel-stamps --maps` on 34 tiles of 60″ (`arcdiff_tiles/tiles.txt`; S3 byte ranges, nothing stored), 4 jobs,
  ≈ 4 CPU-min per tile. 33 tiles ran; t−2+3 (footprint corner) crashed on an empty array (no common data; not
  investigated). `arc_diff_morph.py --min-rosette-bands 1 --min-dipole-bands 1 --min-ring-bands 1` (single band):
  9,196 hits, 3,665 without the bright-core flag; extended 1,275, rosette 1,149, edge 443, dipole 116, ring 15,
  **pass 667** (`arcdiff_tiles/passes.ecsv`).
- **Population test (derived, post hoc):** S of each pass against S at all compact epoch-1 peaks of similar brightness
  in its tile. Compact sources show a systematic UNCOVER→ALT deficit (peer median S down to −6.7): the MACS0416
  compact-core class again (PSF difference between programs). **Failed cut:** |z| ≥ 5 drops g1 (z +4.7) and g2
  (z −3.1); the cut used is |z| ≥ 3 (or no peers), calibrated on those two and PLATE-23a (z +29): 196 survive.
- **Failed approach:** the pre-written rule rejects **PLATE-23a** (ALT o002→o001 S −7.2: the SN fades in 9 days) and
  g1 (+5.4). Revised rule: same sign, |S| ≥ 3 in UNCOVER→ALT o001 only (small 10″ `arc_diff` boxes per pass):
  **76 pass** (`arcdiff_tiles/survivors.ecsv`, sheets `sheet_survivors_{a..d}.png`: epoch-1 image and S).
- **Looked at, all 76 (by eye, not vetted):** 20 spikes/edges, 16 compact-core residuals, 7 UNCOVER pixel artifacts
  (bad-pixel blocks visible in the UNCOVER image), the 3 known changes, 24 faint compact fades or brightenings
  (mostly isolated faint sources, ±5–9σ; transient or variable population not separated), and **6 priority hits**:
  - t−1+0 h182 (3.552148, −30.376850): +8σ point on a bright arc, 4.6″ from Bergamini+23 image 301.1;
    UNCOVER→ALT o001 +7.3;
  - t−1+0 h123 (3.552406, −30.373976) and h287 (3.554220, −30.372327): −10σ / −6σ on compact knots of an arc,
    6.9″ / 5.7″ from 301.1; o001 −7.8 / −4.2 (knots fainter in both ALT visits);
  - t−1+0 h294 (3.550096, −30.378202): +6σ blob on blank sky 7.1″ from 301.1; o001 +3.2, o002→o001 −5.7;
  - t+0−1 h003 (3.577785, −30.394141): +48σ new compact source 19″ from image 64.1; o001 +41.5, o002→o001 −15.9
    (fading between the ALT visits; SN-like). Not in the grid's 45 groups (a host blend, like PLATE-23a);
  - t+1+1 h011 (3.592116, −30.366745): +14σ, growing (o001 +40, o002→o001 +30); variable source 51″ from images.
- **Vetting of the 6 priority hits (derived; `scripts/hit_lightcurve.py`, new):** forced photometry (r 0.15″, annulus
  0.35–0.6″, error = robust spread of 300 random apertures in the same box) at each fixed position in **every** public
  NIRCam level-3 mosaic covering it (MAST query; 46–64 mosaics, 2022-10 to 2024-10: DD 2756, UNCOVER, PEARLS 1176,
  MegaScience 4111, 3538, 2883, ALT, SAPPHIRES 6434; S3 byte ranges, nothing stored). Outputs and stamp sheets
  (looked at, all 6): `arcdiff_tiles/vet/`. Controls: 53 compact peaks (20–150 nJy) within 16″ of the 301.1 hits
  measured in the same mosaics (`vet/ctrl301/`, `scripts/hit_lightcurve_controls.py`); each hit's epoch-pair z is
  calibrated by the controls' median and robust std (`vet/ctrl301/control_z.ecsv`).
  - **h003: SN-like transient (ordinary).** Host flat at ≈ 25–35 nJy (2022-10 → 2023-11-06, 6 programs); a point source
    appears by 2023-11-20 (MegaScience: F090W 307 ± 3, F182M 187 ± 5, F360M 79 ± 3, F460M 61 ± 8 nJy; blue), rose
    ≥ 170 nJy in F182M within ≤ 10 days, fades through ALT (F090W 216 → 144 nJy in 9 days) and is gone by 2024-10
    (F090W 34 ± 4). Seen in ≥ 15 bands and 3 programs: not an artifact. 19″ from image 64.1; not a lensing anomaly.
    Known-transient lists (TNS, the PLATE catalog in prep) not checked.
  - **h011: variable compact source (ordinary; AGN-like).** ±10–20 % changes on 9–13-day scales in 2022 and 2023
    (F277W 171 → 136, F356W 147 → 124 → 171 → 185, F360M 198 → 166 nJy), no rise-and-fall. 51″ from any image.
  - **h294: single-visit artifact.** Only ALT o002 F356W (17 ± 3 nJy); nothing in the same visit's F070W/F090W, in ALT
    o001 nine days later, or in any of 44 other mosaics.
  - **h287: consistent with arc systematics.** Calibrated |z| ≤ 3.3 both ways; shows the size of on-arc excursions
    (|z_cal| up to 3.3) that compact controls do not capture.
  - **h123: marginal fade.** Red bands 25–40 % fainter after 2022-11 (F444W z_cal −3.0 in 2023-07, −3.3 / −2.5 in
    2024-10), blue bands unchanged; within the on-arc excursion size of h287. Not significant.
  - **h182: inconclusive brightening, ordinary explanations open.** Arc knot 4.5″ from 301.1b; red bands 20–45 %
    brighter in 2023 than in 2022-11 (z_cal +4.9 ALT o002, +3.7 ALT o001, +3.0 F444W / +2.8 F410M PEARLS 2023-07),
    −2.6 between the two ALT visits, back to the 2022 level in 2024-10 (SAPPHIRES F444W/F200W z_cal ≤ 1.3); no
    visible new point source in the stamps. Bergamini+23 gives μ 71 (z 3) to −359 (z 4) here (system 301 z 5.29;
    model_prediction): near a critical curve, so microlensing of a compact knot is the leading ordinary
    explanation, with the on-arc photometry systematic (h287) as the other. Microlensing changes one image only, so
    the lens model makes no counter-image prediction to test. Not a candidate.
- **0 lensing candidates.** Limitations: controls are compact peaks, not arc pixels (on-arc systematics are larger);
  the pair choice and calibration are post hoc; one control (c08, > 20″ from the hits) got no mosaics under `--query-only` and is absent; no injection through the tiling chain; the 24 faint open hits of the
  tiling are not classified; program-dependent PSFs not modelled.
- **Handoff:** h182 is the only open item (low priority): an arc-pixel control set (`arc_diff_vet.py` arc noise) on the
  same mosaics would decide whether +45 % exceeds on-arc systematics; a TNS check for h003. Then the `--inject-grid`
  completeness run on 2–3 tiles.
## 2026-10-16: S0 check: message-and-reply window in an unstable wormhole: literature already answers it; stop, no new unit
- Literature and code check only (≤ 2 h; no solver, no evolution). Record: `docs/state/units/S0-2026-10-16.md`.
  The S0-2026-10-15b radiation-fluid eigenvalue computation is cancelled (owner accepted #256).
- Published (Ellis + ghost scalar, two separate universes): self-gravitating ordinary pulses cross, then collapse
  the throat (Shinkai–Hayward 2002; Doroshkevich et al. 2009; Calhoun–Fay–Kain 2022). Test light rays return
  (CFK22 Fig. 3) or make a round trip (a possible path, González–Guzmán–Sarbach 2009 Fig. 4) before the black hole forms. The window is
  of order r_throat/c (e-folding 0.846 r_throat/c) and grows only logarithmically for weaker perturbations.
- Every published scheme for longer traversability uses fine-tuned **active phantom injection** (SH02 §III D; Xu–Chew–Yeom 2025), and is only
  temporary. No paper computes a finite-energy reply, receiver redshift, message capacity or a same-exterior geometry,
  so no delay advantage over a 20–100 ly path can be stated.
- Code: Shinkai's `wh_dual` is public (2002, page updated 2007) but has **no licence**; not downloaded. The other codes are not stated as public.
- Verdict: stop. The remaining computable gap (a two-leg self-gravitating exchange with redshift) would not change the
  feasibility judgement. Reopen conditions are in the record.

## 2026-10-16: X3 reopen check: DR4 epoch-astrometry fields confirmed (draft data model), precision not yet published; X3 stays paused
- Documents only (≤ 30 min; no Gaia data read; no X3 computation). Record: `docs/state/units/X3.md`, "DR4 reopen
  check".
- The official draft DR4 data model (2026-06-26) defines `centroid_pos_al`, `scan_pos_angle` and
  `centroid_pos_error_al` per CCD transit in `epoch_astrometry`, for all sources in the main astrometric
  processing.
- No official page or document read gives per-transit AL precision against G. The data model is still a draft.
- Verdict: partially confirmed. Waiting for the DR4 release documentation.

## 2026-10-15: Process: `merge=union` for CHANGELOG.md and trial.md; operations notes on background jobs
- `.gitattributes`: `CHANGELOG.md` and `docs/state/trial.md` use `merge=union`.
  - Checked locally with two test branches: both entries kept, no conflict markers, no duplicated lines.
  - Limits: a blank separator line can be lost; both versions of a line edited on both sides are kept silently.
    It applies to local `git merge` only; GitHub's web mergeability check may not use it.
- `docs/operations.md` §11: the session's `pkill -f` / wait-loop self-matches, per-row result writing, and
  background-wait timeouts, each with the fix used. No research content changed.

## 2026-10-15: Abell 2744 UNCOVER vs ALT F356W: grid misses PLATE-23a, `arc_diff` recovers it; 0 lensing candidates
- **Hypothesis before measuring:** the single-band grid UNCOVER 2561 o001 (2022-11) vs ALT 3516 o002 (2023-11/12)
  recovers PLATE-23a (arXiv:2608.20781; F356W < 29.7 → ≈ 26.1 mag); every other hit is a spike, star core, persistence
  or a single-visit artifact. Plan change: a missed known case means the grid has a blind spot that must be named.
- **PLATE-23a position checked:** the printed "03h33m09.92s" is degrees (3.552756°, −30.400340°); a point source
  appears there in ALT and is absent in UNCOVER.
- **Run (derived):** `transient_grid.py --min-bands 1 --inject 500 --inject-frac 1.0 0.5`; UNCOVER cut with
  `i2d_region.py` (207 MB, 16 s). 6,440 positions, 45 hit groups; injections −0.75 mag 95.6 %, −0.44 mag 50 %.
  Outputs `results/transients/a2744_grid_alt/` (`grid.ecsv` > 1 MB not committed). Control grids: UNCOVER vs ALT o001
  and ALT o002 vs o001 (9 days; subdirectories).
- **Failed approach / limitation:** the grid **misses PLATE-23a**: no catalog entry (blended into its host 2.2″ away).
  `arc_diff.py --min-bands 1` on a 24″ box finds it at +50σ, 0.06″ off (`arcdiff_plate23a/`).
- **Vetting (contact sheets looked at, all 45):** 16 spikes/wings, 9 star cores, 2 dipoles, 3 UNCOVER streaks, 1 edge;
  9 ALT o002-only pixel blocks, all absent in ALT o001 a week later; 3 UNCOVER F356W-only blocks, absent in the same
  visit's F277W/F410M/F444W. Two real changes, both ≥ 45″ from any Bergamini+23 multiple image (not lensing anomalies):
  - **g2** (3.613638, −30.416380): on sky in all 7 UNCOVER bands (12–43 nJy, r 0.25″), band centroids agree ≤ 0.03″
    across exposures hours to days apart (not a moving object), gone in both ALT visits (F356W −4 ± 3 nJy): a faded
    transient, SN-like, class not determined; not in the PLATE paper (its catalog is in prep). The GLASS 1324,
    DD 2756 and UNCOVER o002/o003/o006 F356W mosaics do not cover g1 or g2; SAPPHIRES 6434 F356W mosaics were not
    read (WCS conversion failed in the byte-range script) and MegaScience was not checked.
  - **g1** (3.562169, −30.400185): compact, F356W r 0.4″ 67 ± 2 → 111 ± 5 / 112 ± 6 nJy (+0.55 mag) in both ALT visits;
    variable AGN or a transient on a faint host; not vetted.
- **0 lensing candidates.** Data (≈ 1.8 GB of mosaics) streamed and deleted after the run.
- **Handoff:** next, a difference-image pass over the whole UNCOVER∩ALT footprint (`arc_diff.py` tiles,
  `--min-bands 1`) to close the host-blend blind spot; vet g1 with SAPPHIRES 2024–25 F444W/F200W if they cover it.

## 2026-10-15: Sunrise and SMACS two-epoch grids re-run under the MACS0416 defaults: 0 candidates
- **Hypothesis before measuring:** the first Sunrise o010/o120 run and the #237 runs (Sunrise o010/o052,
  SMACS o001/VENUS o057) used per-band recentring and the same-sign rule, which missed MACS0416 SN01 (#238). Under
  `--recentre-in origin` and mixed-sign hits, a colour-changing or neighbour-confused transient could appear.
  Known case: SN Atalanta (#237) must be recovered. Plan change: any new row that is not a star, spike or
  persistence goes to `/vet-candidate`.
- **Run (derived):** `transient_grid.py`, same bands, catalogs and injections as before; outputs
  `results/transients/{sunrise_grid_v2,sunrise_grid_o052_v2,smacs_grid_v2}/`.
  - SMACS/VENUS: 16 groups; all 15 earlier groups re-found, SN Atalanta A/B at −3.3/−4.7 mag, ≥ 14σ in both bands;
    2 new rows (g04188, g04192): bright-star proper-motion dipoles. Injection −0.75 mag 97 %, −0.44 mag 58 %.
  - Sunrise o010/o052: 10 groups; 9 of 10 earlier groups re-found (the lost one was a spike on a galaxy); new
    g03622 lies on a bright star's diffraction spike that moves between epochs. Injection 98 % / 68 %.
  - Sunrise o010/o120: 38 groups; all 36 earlier groups re-found; new g00650 (star spike) and g02509 (streak),
    both moving with the roll angle. Injection 99 % / 58 %.
- **Contact sheets looked at** for every new row. **0 candidates.** One mixed-sign row in total (SMACS g00612, a
  proper-motion star).
- **Failed approach:** my first contact sheets cut each epoch in its own pixel frame; Sunrise o010 and o120 differ
  in roll, so the difference stamps showed a false 2″ shift. Resampling epoch 2 onto epoch 1's WCS fixed it (the
  catalogs agree to ≤ 0.02″ in every field region).
- Data: 16 `_i2d` mosaics (≈ 9 GB) and their catalogs streamed from MAST, deleted after each run; `grid.ecsv`
  (> 1 MB) not committed.
- **Handoff:** the grid line is null under both rule sets in four clusters. Next per TASKS.md: Abell 2744 UNCOVER
  vs ALT F356W with PLATE-23a as the known case, or arc differencing on the Sunrise arc.

## 2026-10-15: MACS0416 arc tiling o211→o213, 28 / 28 tiles: 27 morphology passes, all ordinary, 0 candidates
- **Hypothesis before measuring:** o211→o213 shows the same artifact classes as o211→o212 (spikes, rosettes,
  persistence, the o211 SW compact-core deficit of #251), so its passes are either o211-epoch features already seen in
  o211→o212 or o213 detector effects. Plan change: a pass with no o212 counterpart that is on the sky, in ≥ 2 bands
  with LW support and not persistence goes to `/vet-candidate`.
- **Run (derived):** `arc_diff.py --kernel-px 4 --kernel-stamps --maps` on the 28 tiles of
  `tiles_o211_o212/tiles.txt`, F150W–F444W, `--procs 1` × 4 jobs with OMP=1 (2–16 min per tile; slower while the
  persistence check ran). Outputs: `results/transients/macs0416_arcdiff/tiles_o211_o213/<tile>/`, morph records
  `morph/tile_<tile>_o211_o213.json` (current `arc_diff_morph.py` defaults). 23 tiles: 1,433 hits, 330 without the
  bright-core flag; verdicts extended 164, edge 66, rosette 59, sign_flip 12, dipole 5, ring 1, **pass 23**.
- **The 23 passes, looked at (contact sheets `vet_o213/sheet_passes_{a,b,c}.png`: epoch-1 image, difference, S in
  F150W/F200W/F444W):**
  - 8 coincide (≤ 0.3″) with an o211→o212 hit (h007/h008 t−3−3, h023 t−3−1, h017 t+0−1, h020/h031 t−2+0,
    h021/h022 t+0+2, h029 t+0−3; t−1−2 h087 at 0.11″): o211-epoch features, the SW-positive core class of #251;
  - 5 in t−2−2 (h028/h029/h035/h039/h040): one negative diagonal streak on a diffraction spike (broken, so the
    extent test misses it);
  - h045 (t−2−1) and h087 (t−1−2): PSF residuals on bright stars (SW and LW of opposite sign); h037 (t−1−1): along
    the edge of a bright elongated galaxy, LW only;
  - h147 (t−1−4, SW +6.8/+8.4): **persistence** (`persistence_check.py` on o211/o212/o213 `_cal`: 5 detections,
    all suspect, earlier o213 NRCB4 exposures saturated that pixel; `vet_o213/persistence_*.ecsv`);
  - h014 (t−3−3, F150W/F200W/F277W +6.8/+5.1/+4.4): `on_sky` (47 clean detections), a faint compact source present
    in every epoch; its per-exposure `_cal` fluxes (not recentred) do not show an o213 brightening (F150W
    1.52 ± 0.09 o211, 1.28 ± 0.09 o212, 1.33 ± 0.04 o213; F200W 0.98 ± 0.05, 0.83 ± 0.04, 1.07 ± 0.07), so the
    difference-image signal is not confirmed; **open, low priority** (`cal_dither_phot.py` would settle it);
  - h053 (t+1−1), h035 (t+0+2), h021/h023 (t+0−3): SW-dominant positives on compact cores or knots without an
    o212 hit, the same class as the o211 SW deficit; not separately vetted.
- **Reading:** no candidate in 23 / 28 tiles. The o211 SW compact-core deficit dominates the remaining passes, as in
  o211→o212; detector-dependent PSF stays degenerate with epoch (o211 is all NRCB1).
- **Last 5 tiles (t+1+2, t+2−2, t+2+0, t+2+1, t+2+2; same command and defaults):** 160 hits, 21 without the
  bright-core flag; extended 0, edge 7, rosette 4, sign_flip 3, dipole 3, **pass 4** (sheet `vet_o213/sheet_passes_d.png`):
  t+1+2 h006 and t+2−2 h011 coincide (≤ 0.03″) with o211→o212 hits (h009, h014): o211-epoch SW-core features;
  t+2−2 h019: adjacent +/− pair on a compact core, SW only, LW null: same class; t+2+2 h002 (F150W −35σ, F200W −7σ,
  LW null; a point source in the o211 F150W image only): **persistence** (`persistence_check.py`, 64 `_cal`
  exposures: one detection, in o211 NRCB4 dither 4, and dither 3 had put 26 saturated pixels on that pixel; the other
  o211 F150W dither has the position on the array edge; o212/o213 flat; `vet_o213/persistence_*_h002.ecsv`).
- **h014 closed:** `cal_dither_phot.py` (16 knots within 14″, `knots_o211_o213.json`; `vet_o213/dither_h014.json`):
  o211→o213 excess in the r 0.08″ core aperture (3 + 3 exposures) F150W +3.0 ± 4.0 %, F200W −8.6 ± 8.4 %; no
  band-consistent brightening. The r 0.16/0.24″ values rest on 2 o213 exposures (masked pixels) with errors of
  ±11–80 % and opposite signs between epoch pairs, so their large `z_vs_knots` (knot scatter only) is not evidence.
  Not a candidate.
- **Totals, 28 tiles (derived):** 1,593 hits, 351 without the bright-core flag; extended 164, edge 73, rosette 63,
  sign_flip 15, dipole 8, ring 1, pass 27; every pass looked at; **0 candidates**. Limitation: the o211 SW
  compact-core class is not separately vetted (detector-dependent PSF stays degenerate with epoch).
- **Handoff:** o211→o213 tiling closed. Next per TASKS.md: re-run Sunrise/SMACS under the new `arc_diff` defaults.

## 2026-10-15: MACS0416 h044 per-dither `_cal` photometry: o211 deficit in every dither but not band-consistent; not a candidate (closed)
- **Hypothesis before measuring (from the previous handoff):** a deficit in some o211 exposures only is processing
  (resampling, outlier rejection); added point-source flux on the sky shows in every o211 exposure, in both SW bands
  at the i2d level (+4–7 % over the knots), and does not shrink with aperture radius. Plan change: if neither holds,
  h044 closes as not a candidate.
- **New `scripts/cal_dither_phot.py` (offline tests):** for every level-2 `_cal` exposure covering the target and the
  knots (`knots_o211_c004.json`, 150–1000 nJy, 17 knots): per-exposure knot offset (level-2 WCS lacks tweakreg; found
  ≤ 0.5 px here), recentred aperture fluxes at 0.08/0.16/0.24″, a per-exposure knot normalisation (leave-one-out for
  knots), epoch excess ranked against the knots, and sky-centroid shifts relative to the knots. A first version
  without the offset step and with a 1.5 px recentring limit gave a spurious +27 % o211 excess (h044's core sits
  ~1.2 px from the hit position, so recentring failed in some epochs): **failed approach, fixed**.
- **Data (derived):** o211 (4 dithers, all NRCB1), o212 (4, NRCB2), o213 (4–6, NRCB4/B2), CANUCS o004 (3–7), F150W
  and F200W; `results/transients/macs0416_arcdiff/vet_sw/dither_h044_h030.json` (per-exposure `t` included; epochs
  are labelled `<program>o<obs>`, e.g. `01176o211`, `01208o004`; pairs `a_b` are chronological, excess = b / a − 1;
  `n_measured` gives the exposures behind each number: the F200W r 0.16″ o211→o212 value rests on 3 + 3).
- **Result:** h044's o211 deficit is the same in every measured o211 dither (F200W r 0.16″: t = 0.93, 0.96, 0.93;
  the 4th dither's aperture has a masked (DO_NOT_USE or NaN) pixel; vs 1.00–1.05 in o212/o213/o004), so it is **not** a
  single-exposure or mosaic artifact. It is not consistent with
  added point flux: F200W +3.6 ± 2.8 % (r 0.08″, z 0.9), +9.0 ± 1.8 % (0.16″, z 3.1), +6.2 ± 2.2 % (0.24″, z 2.2) for
  o211→o212; F150W +3.7 % (0.08″, z 1.0) but −1.5 % and +1.7 % at 0.16/0.24″ (a hot source would be brighter in F150W;
  LW was already null; the F150W 0.16/0.24″ and F200W 0.24″ values rest on 3 + 2 exposures, so their errors are
  rough). o212→o213 control ≈ 0 in both bands. Centroid: h044 moves 9 mas west from o211 to later
  epochs in F200W (z −2.6), 4–5 mas in F150W (z −1.2), but also 12 mas south from o212 to o004 (z −2.5, no o211),
  so its centroid is less stable than the knots in general (compact core on a host gradient).
- **/code-review fixes (two passes):** sources whose recentring fails are dropped per exposure (no fallback centroid
  or flux; every h044/h030 number quoted above is unchanged); epoch labels carry the zero-padded program and pairs
  are ordered by time (the o004 pairs' keys and signs changed accordingly); per-target `n_measured`; NaN written as
  null (strict JSON); empty runs exit cleanly; target/knot id clash refused; one shared NaN-safe `robust_z`. `arc_diff_knots.py`: knots whose aperture touches a NaN pixel are excluded and targets get an
  `aperture_has_nan` flag, a NaN target fraction has no rank, and skipped targets are recorded. The stored
  `knots_*.json` predate these two rules (their maps were deleted); their h044/h030 rows were finite.
- **Reading:** h044 is **not a candidate (closed)**: a ≤ 3σ tail of the 17-knot distribution, picked as the most
  extreme of the o211→o212 hits over 28 tiles, with an aperture- and band-inconsistent excess. Untestable ordinary
  remainder: every o211 exposure is on NRCB1 and no later one is, so detector-dependent PSF is degenerate with epoch
  here. h030 stays ordinary (F150W excess follows o213, not o211). **All 9 open o211→o212 passes are now closed.**
- **Handoff:** next, o211→o213 arc tiling over the 28 tiles (`arc_diff.py --maps`, then `arc_diff_morph.py`), with
  `cal_dither_phot.py` as the per-dither check for SW-only survivors; HST pre-JWST epoch for h044 only if the
  owner wants it.

## 2026-10-15: MACS0416 h044/h030 knot test on o211→c004 and the o212→o213 control: h030 ordinary, h044 open
- **Hypothesis before measuring:** if the o211 SW core deficit explains h044/h030, both sit inside the
  compact-knot distribution in o211→c004 (an independent program), and neither stands out in o212→o213 (no o211).
  Plan change: a target that is the top knot in o211 pairs only stays open; one that also stands out without o211,
  or sits inside the knots, is ordinary.
- **New `scripts/arc_diff_knots.py` (tested offline):** the previous run's ad-hoc knot measurement as a script
  (epoch-1 peaks, footprint 0.25″, `arc_diff_vet.py` apertures, targets ranked against knots of 150–500 nJy,
  excluding knots within 0.2″ of the target; robust σ). **Validation:** the h044/h030 aperture fluxes of the
  rerun boxes equal the stored `vet_t32h044.json` / `vet_t33h030.json` values (e.g. h044 o211→c004 F150W 15.42 /
  281.7 nJy). Below 150 nJy, F150W picks up hundreds of noise peaks on extended light, so 150 nJy (the previous
  run's floor) is kept (ASSUMPTION).
- **o211→c004 (derived):** SW knot medians +1.7 % (F150W, n = 16) and +1.5 % (F200W, n = 11), LW +0.5 %: the
  o211 SW deficit is confirmed against CANUCS. h044 is the top knot in both SW bands (F150W +5.5 %, z 2.7;
  F200W +8.75 %, z 4.4); h030 is inside (z 1.6 / 1.3). LW ordinary for both.
- **o212→o213 control (derived):** F200W knot median +0.1 % (the F200W deficit is o211-specific), but F150W
  knots still give +1.3 % (+3.1 % for the two brightest), so part of the F150W offset is a general kernel-matching
  systematic. h044 is ordinary (F150W z −0.3, F200W z −1.7). h030 is the top F150W knot here too (+4.4 %, z 4.5).
- **o211→o213 (derived; finished at the end of the run):** SW knot medians +2.0 % / +1.8 %. h044 is the top knot
  in both SW bands again (F150W +8.0 %, z 4.0; F200W +6.4 %, z 2.2). h030 is the top F150W knot (+6.7 %, z 3.1),
  F200W z 1.8; its F150W excess tracks o213 (also in o212→o213), not o211.
- **Looked at the cutouts** (`sheet_h044_h030_c004.png`): both residuals sit on compact cores and are
  dipole-like (adjacent positive and negative lobes in F150W/F200W), the pattern of a core PSF or sub-pixel
  registration mismatch, not an isolated point source.
- **Reading:** h030 is **ordinary** (inside the knots against an independent program; its F150W excess appears
  without o211; dipole residual). h044 stays **open and unvetted, not a candidate**: an o211-only SW excess of
  about 5–7 % over the knot median (≈ 13–18 nJy F200W) on a compact core with a dipole-like residual. A hot point
  source would also fit SW-only (Rayleigh–Jeans: F356W ≈ F150W / 5.6, within the LW noise) — an ordinary
  lensed-star explanation is untested, not excluded. h044 is the top SW knot in all three o211 pairs and
  ordinary in the control. Limits: one box; aperture ratios, not PSF fits; a 4-band `--kernel-stamps` box takes
  7–22 min on 4 cores.
- **Handoff:** (1) per-dither o211 `_cal` photometry of h044's
  core against two nearby knots (a dither-dependent deficit is processing); (2) a sub-pixel-shift test: refit
  h044's core with a free 0.01–0.03″ offset and see if the net flux excess survives; (3) HST pre-JWST epoch.

## 2026-10-15: MACS0416 h044/h030: o211 compact knots are systematically fainter in SW; explains about half of h044
- **Hypothesis before measuring:** the o211-faint SW signature of h044/h030 is an o211-wide compact-core deficit
  (PSF or processing), so other compact knots in the same box show the same fractional residual. Plan change: if
  h044/h030 lie inside the knot distribution, they are ordinary; if they are clear outliers, go to per-dither tests.
- **Method (derived):** `arc_diff.py --maps` on the west box (64.0225 −24.0815, ±10″) for o211→o212 (F150W, F200W,
  F277W, F356W; `--kernel-px 4 --kernel-stamps`); difference / epoch-1 flux in the `arc_diff_vet.py` apertures at
  every epoch-1 local peak (0.25″ footprint) above 100 nJy. Table and plot:
  `results/transients/macs0416_arcdiff/vet_sw/knots_o211_o212.json`, `knots_frac_o211_o212.png`.
- **Result:** bright compact knots are fainter in o211 in SW only. Knots with an epoch-1 aperture flux ≥ 500 nJy
  give +1.3 to +3.6 % (F150W, up to 30.8σ) and +0.4 to +2.4 % (F200W); 150–500 nJy knots have a median of +1.8 %
  (F150W, n = 18) and +1.5 % (F200W, n = 13). LW knots scatter around 0. At the hit positions h044 is +6.4 % / +6.6 %
  (F150W / F200W) and +4.4 % / +5.4 % on its own epoch-1 peak 0.05″ away; h030 is +3.4 % / +4.8 %. The largest other
  knots are +3.6 % / +2.8 %. Only the F200W values stand out (h044 and h030 are the two largest, about 2.5 robust σ
  above the knot median).
- **Reading:** an ordinary o211 SW core deficit (cause not identified: PSF, focus or the kernel fit led by extended
  light) accounts for roughly half of h044's signal and most of h030's. The excess (≈ 2–3 %, 7–9 nJy) is **open and
  unvetted; not a candidate.** Limits: one epoch pair (the o211→o213 run was stopped for CPU time), one box, the
  ratio is of a 0.08″ aperture, not of a PSF-fitted flux.
- **Handoff:** (1) the same knot test on o211→c004 and o211→o213 (is the deficit o211-specific?) and on o212→o213 as a
  control; (2) per-dither o211 `_cal` differences registered to the i2d; (3) HST Frontier Fields pre-JWST epoch.
  CPU note: two `--kernel-stamps` runs at once on 4 cores took > 20 min each (load 15); run them one at a time.

## 2026-10-15: MACS0416 o211→o212 morph passes vetted: 7 ordinary; h044 and h030 are an open SW signature (unvetted)
- **Hypothesis before measuring:** the 6 SW-dominant passes (t−3−3 h028/h030, t−3−2 h044/h051, t−2−2 h035, t−1+0
  h104) are o212 afterimages or matching residuals, and t−1−4 h124/h159/h246 are o212 LW core-PSF mismatches. A real
  point transient would keep its sign and flux against independent epochs. Plan change: a hit that keeps a ≥ 4σ
  forced flux in pairs without o212 goes to `/vet-candidate`.
- **Method (derived):** `arc_diff.py --maps` in three boxes (west 64.0225 −24.0815, south 64.0326 −24.0889, north
  64.033681 −24.069529) for o211→o212, o212→c004, o211→c004, o212→o213, o211→o213 (CANUCS o004 does not cover h028);
  `arc_diff_vet.py` on each hit. JSONs, box summaries and the west-box sheet: `results/transients/macs0416_arcdiff/vet_sw/`.
- **Ordinary (not candidates):**
  - h124, h159, h246 (t−1−4): an **o212-only LW dip** (F277W/F356W −8 to −19 nJy in o211→o212, +7 to +14 in
    o212→c004 and o212→o213, ≤ 4 nJy in o211→o213) on three separate compact cores at once: an o212 LW matching
    artifact; h246 is arc-coherent in three pairs.
  - h051: a c004-only F200W deficit (−11.5 ± 3.8 in both pairs with c004; o211→o212 +2.6 ± 2.6); its o211→o212 S sits
    on a SW streak (sheet).
  - h035: forced fluxes ≤ 1.7σ against arc noise in every pair; c004/o213 pairs show rings around the core.
  - h104: ≤ 2.2σ in o211→o212 in the re-centred box (S +3.4 / +4.1); o212→o213 arc-coherent.
  - h028: o211→o212 F150W +3.6 ± 1.5 only; o212→o213 rings around the compact source.
- **Open, unvetted (not candidates):** **h044** (64.022499, −24.081711) and **h030** (64.023039, −24.081869), 1.9″ apart:
  o211 is fainter than **all three** later epochs in F150W and F200W with no LW change and no arc coherence.
  h044: o211→o212 +18.0 ± 3.9 / +17.2 ± 3.2 nJy, o211→c004 +15.4 ± 6.1 / +22.6 ± 3.4, o211→o213 +22.5 ± 5.1 /
  +16.6 ± 3.7; o212→c004 and o212→o213 within 1.7σ of 0. h030: o211→o213 +14.7 ± 3.2 / +8.8 ± 2.1, same pattern.
  The sheet shows sharp positive spots in every pair starting at o211, and sharp pixel-scale dipoles across the
  o211 SW stamps. Leading ordinary explanation (hypothesis): an o211-side SW deficit (detector or processing),
  shared by both. Alternative: a rise between 2022-10-07 and 2022-12-29 that then stays flat for 43 d.
- **Failed approach:** comparing per-exposure `_cal` aperture fluxes (`persistence_check.py` output) between o211
  and o212 on galaxies gives the opposite sign to the mosaic for h044/h035/h051; archive `_cal` WCS lack the level-3
  alignment, so the aperture lands on different parts of the galaxy. `persistence_check.py` returns `on_sky` for all
  nine because the host galaxy is detected in every exposure; it cannot test persistence on a galaxy.
- **Handoff:** vet h044/h030 first: per-dither o211 `_cal` differences in a box registered to the i2d (is the deficit
  in every o211 dither, one detector, or one exposure?), HST Frontier Fields F160W/F814W as a pre-JWST epoch, and
  whether other compact knots within 10″ show the same o211 offset. Then `/vet-candidate` if it survives.


## 2026-10-15: MACS0416 `arc_diff_morph.py` ring and sign_flip verdicts; all 28 o211→o212 tiles have morph records
- **Hypothesis before measuring:** t−1−4's passes are PSF-mismatch rings around galaxies; a ring test (and a
  SW/LW sign test) removes most of them while losing < 0.1 of injected point sources and none of Yan+2023. Plan
  change: if either rule vetoes a Yan+2023 transient or > 0.1 of injections, drop or loosen it.
- **t−1−4 re-run with maps (derived):** 46 unflagged passes without the new rules. Ring (fill ≥ 0.5 in ≥ 2 detected
  bands) and sign_flip (±5) leave 20; injections in the same tile (`--inject-grid 40` at 27.5/28.0 and at 29.0/29.5,
  simulated): of 56 unflagged recovered stars, ring removes 1 and sign_flip 2. Chain pass fraction in this
  artifact-heavy tile: 10 / 20, 10 / 20, 9 / 20, 5 / 20 at 27.5, 28.0, 29.0, 29.5 mag (rosettes take 8 of the 25
  faint unflagged). `results/transients/macs0416_arcdiff/inject_morph/summary_t-1-4_ring.json`.
- **Validation:** Yan+2023 11 / 11 pass on fresh o211/o212 Warhol maps; o211/o213 unchanged (D21-S2 rosette). A sign
  level of 3 was rejected: it vetoes D21-S1 (F200W −3.2, LW +7). Rejudge of the stored tiles: 10 former passes,
  already judged ordinary by eye (#245), become sign_flip (h081 and h074 among them); none else changes.
- **Looked at t−1−4's 20 remaining passes (contact sheet):** rings centred on a neighbour or cut by the window,
  streaks (h143, h253, h310) and three compact single-sign LW residuals on epoch-1 compact cores (h124, h159,
  h246); the last three are unvetted (likely core PSF mismatch; tile-wide SW rings around every compact source).
- **The 6 tiles without morph records** (t−3−3, t−3−2, t−3−1, t−2−2, t−2−1, t−1+0) re-run with maps: 6 passes, all
  SW-dominant with weak or no LW: t−3−3 h028/h030, t−3−2 h044 (SW +11.7/+11.3, LW < 2.2) and h051 (on a SW
  streak), t−2−2 h035 (F200W −3.0 against F150W +8.2), t−1+0 h104 (S/N 5.9). **Unvetted, not candidates**; sheet
  `results/transients/macs0416_arcdiff/morph/unrecorded_tiles_passes.png`.
- **Limits:** Gaussian injection PSFs; the ring centre is the brightest epoch-1 pixel within 1.2″, so rings around
  a fainter neighbour escape the test; stored JSONs of the 21 earlier tiles have no `ring_fill`.
- **Handoff:** next, vet the 6 SW-dominant passes (persistence on `_cal` frames first, then o213 / CANUCS o004 with
  `arc_diff_vet.py`) and h124/h159/h246; then o211→o213 over the 28 tiles.

## 2026-10-15: MACS0416 morphology veto calibrated by whole-chain injections; rosette rule now needs strong lobes
- **Hypothesis before measuring:** point transients on arcs and galaxies pass `arc_diff_morph.py` (≥ 0.9 of the
  recovered, unflagged ones) unless they sit in an artifact-dominated area. Plan change: if a veto removes more than
  0.1 of them, find which rule and fix it before quoting a limit.
- **New `arc_diff.py --inject-grid N`:** N Gaussian stars (27.5 and 28.0 AB in turn) at common sky positions on
  pixels above the epoch-1 90th percentile, 1.5″ apart, added to epoch 2 of every band before detection; the hits,
  maps and `injected.csv` carry them, so `arc_diff_morph.py --known injected.csv` tests the whole chain.
- **o211→o212, 11 tiles incl. the Warhol box (403 stars; simulated in real maps, derived):** 402 recovered as hits;
  326 without the bright-core flag. With the original rosette rule, 0.82 of those pass morphology (maps kept: 207 /
  251); the losses are rosettes 40, extended 10, dipole 3, edge 1. A no-injection control of t−1−3 shows the
  vetoing lobes are there without the star (lobe count = control + 1): neighbouring galaxy and BCG residuals within
  0.8″ in LW, not the star's own kernel ringing.
- **Fix:** a rosette counts only lobes whose peak is ≥ 0.3 |S_hit| (`--rosette-lobe-ratio`, default 0.3; the per-band
  `lobe_peaks` are now stored). Pass fraction 0.82 → 0.92 (231 / 251); it changes **none of 244 real-hit verdicts**
  on the same maps (0.5 would change 4). Yan+2023: 11 / 11 still pass (plain o211/o212 Warhol maps). Chain
  efficiency (hit, unflagged, morph pass) at 27.5 / 28.0 mag: 120 / 152 = 0.79 and 111 / 150 = 0.74 (maps kept).
  Summary: `results/transients/macs0416_arcdiff/inject_morph/summary_o211_o212.json`; ring sheet
  `t-1-4_real_passes_rings.png` there.
- **Looked at the remaining vetoed injections (contact sheet):** inside bright-star rosettes, on t−1−4's horizontal
  streaks and its ring residuals, on a compact core with its own −14σ SW residual. A veto there is the stated cost.
- **Gap found in the #245 record:** 7 of 28 o211→o212 tiles have no morph JSON (t−1−4, t−3−3, t−3−2, t−3−1, t−2−2,
  t−2−1, t−1+0). On the injection runs' maps, t−1−4 has 40 real morph passes: all sit on ~1″ ring residuals
  (opposite signs in SW and LW, or SW-only fading), an artifact class the rules do not cover; **not candidates**.
  t−3−3 has 2 passes, not yet looked at. So "28 / 28 tiles, 0 candidates" holds only for the 21 tiles with morph
  records until these are looked at.
- **Limits:** Gaussian PSFs (no spikes, so no self-rosette); only 11 tiles; two magnitudes; maps for 3 early tiles
  were deleted, so their ratio-0.3 pass rate is not measured.
- **Handoff:** next, a ring-residual rule (or a SW/LW sign-consistency rule) validated on t−1−4 and Yan+2023; then
  look at t−3−3 and the other 5 unrecorded tiles; then o211→o213 over the 28 tiles with `--maps` and the new default.

## 2026-10-15: `arc_diff_morph.py` review fixes; re-judged o211→o212 tiles: 4 new passes, all ordinary, still 0 candidates (#245)
- **Hypothesis before measuring:** the open review findings (top-band-only extent, lobes and edge counted in bands
  without the hit) can hide or invent vetoes; fixing them should change few verdicts. Plan change: any new pass not
  explained by an ordinary cause goes to `/vet-candidate`.
- **Fixes:** `classify` uses only detected bands (|S_hit| ≥ 3; the top band if none) for the edge, extent and rosette
  tests, and takes the extent over all of them. The dipole ratio uses the opposite region's local peak (within
  0.8″), not a far streak peak. Border targets become edges rather than being dropped, and NaN pixels are now
  `not_covered`. Per-band products are cached and computed band by band (memory), and the thresholds now live in
  `Params`. `--rejudge` re-classifies stored JSONs and refuses changed measurement thresholds. 7 new tests, each
  failing on the old code.
- **Re-judged 25 morph JSONs (stored per-band values; maps are gone):** Yan+2023 still 11 / 11 pass (o211/o212). Of
  the 13 changed verdicts, 9 became extended (t+0−3 h064/h067 on the o212 trail, t+0+2 h050 and six t−2−3 rosettes). The
  **4 new passes** are all ordinary (`results/transients/macs0416_arcdiff/vet_rejudge/`):
  - t+2+2 h007 (SW +6.2/+9.3): one o212 SW dither, near an NRCB3 corner. The same detector pixel (1977, 1996) shows S/N
    2.6, 3.8, 3.2 and 16.3 in the four o212 F150W dithers, which see four different sky positions. In F200W it then
    decays 8.8 → 4.9 → 2.8 → 0.6. That is detector-fixed persistence; a control pixel stays below 1.7σ.
  - t−2+0 h036 (SW −6.2/−5.1): the o211 F150W flux is only in the two dithers within 30 px of the NRCB3 right edge
    (S/N 4.8 and 2.4); the interior dithers give 0.6 and 0.8. That is a detector-edge artifact.
  - t+1+0 h081 and t−2−3 h074 change sign between detected bands (PSF and registration residuals).
- **Limits of the re-judge:** stored `dipole_ratio` values keep the old definition (in-disk maximum), and 8 early files
  have no dipole measurement; a fresh `--maps` run could add dipoles (fewer passes), never passes. t−2−3 keeps its
  pre-fix extents.
- **Failed approach:** `persistence_check.py` called with two directories after one `--cal-dir` (argparse error; repeat
  the flag). The script also only tests exposures where S/N ≥ 5, so a fixed-pixel scan of every exposure decided
  h007.
- **Handoff:** #245 should now be mergeable. Next: injection-calibrate the morphology veto through the whole chain,
  then o211→o213 over the 28 tiles (`--maps`, OMP=1).

## 2026-10-15: MACS0416 arc tiling o211→o212 (28 / 28 tiles): 0 candidates; residual-morphology triage `arc_diff_morph.py`
- **Hypothesis before measuring:** outside the Warhol box, the adopted `arc_diff.py` settings (#242) leave few
  unflagged hits per 20″ tile, and those are point-like. Plan change: if outer tiles are dominated by a new artifact
  class, build and validate a veto for it before screening further.
- **Tiles:** 28 boxes of 20″ (18″ step) holding the 106 CATS v4.1 multiple images outside the #242 box (shifted
  +0.208″, −0.025″ to the JWST frame); list in `results/transients/macs0416_arcdiff/tiles_o211_o212/tiles.txt`.
  o211→o212 done on 16 / 28 (first 10 with 30 injections per magnitude: 28.0 mag recovered 0.43–1.0 per band; the
  rest without injections). 1,353 hits, **390 without the bright-core flag** (t-1-4 alone 199, t-2-3 60).
- **Looked at t-2-3:** the unflagged hits are a diffraction spike of a bright star rotated between the epochs (a
  negative diagonal streak in every band), PSF rosettes around compact sources below the bright-core level, and
  residuals at the mosaic edge.
- **New `scripts/arc_diff_morph.py`** (unit tests on synthetic maps): per hit, the length of the S region containing
  it (S smoothed by σ = 2 px, ≥ 3σ), the number and signs of |S| ≥ 3 lobes within 0.8″, and the distance to missing
  data. Verdicts edge (< 0.5″), extended (> 3.0″ in the top band), rosette (≥ 4 lobes, both signs, ≥ 2 bands)
  (ASSUMPTIONs).
- **Validation on known cases (derived):** at 1.0″ the extent test flagged two published o211/o212 transients
  (D21-S1, D21-S2; 1.1–1.6″ on their arc), so the threshold was raised to 3.0″ (streaks measure 14–23″). At 3.0″:
  all 11 Yan+2023 positions pass in o211/o212; in o211/o213 one (D21-S2, outside its discovery pair) is a rosette.
  Not yet calibrated by injections through the chain (follow-up).
- **Morphology on 9 tiles with maps:** t-2-3 60 → 3 pass; over t+0±, t-1±, t-2-3, 15 passes remain, unvetted and
  not yet vetted. Looked at t-1-3's 7: low-S spots (mostly ≲ 6σ, two bands) on compact sources, in the BCG halo noise
  or beside the mosaic edge; none is point-like in every band. JSON: `results/transients/macs0416_arcdiff/morph/`.
- **Failed approach:** a 1.0″ extent cut (kills arc transients); rosette in the top band only (missed h074).
- **Handoff:** finish o211→o212 on the 12 remaining tiles with `--maps`, run `arc_diff_morph.py` on every tile, look
  at the passes (contact sheets), vet survivors with `arc_diff_vet.py` (CANUCS o004 as fourth epoch); calibrate the
  morphology veto with injections; then o211→o213. t-1-4 (199 unflagged) needs a look first.
- **Failed approach (run 016oUw9Y, 08:08–08:50Z):** two `arc_diff.py --procs 2` tile jobs in parallel without
  `OMP_NUM_THREADS=1` pushed the load to about 15 on 4 cores, and no tile finished in 30 min. Always export
  `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=1` (scripts/CLAUDE.md, parallel topology). The `--maps` files from the first
  16 tiles were in an ephemeral scratchpad and are gone, so the morphology passes of t+0-1, t-1-1, t-1-2, t-1-3
  and t-2-3 (15) need those tiles re-run with `--maps` before their contact sheets can be made.
- **t+0+2 done (17 / 28; 456 s per tile at 2 jobs × `--procs 2`, OMP=1):** 51 hits, 10 without the bright-core flag; morphology
  edge 5, rosette 1, pass 4. Contact sheet looked at: h015 and h033 are +/− dipoles on one compact elongated galaxy
  core (registration/PSF residual), h028 a dipole on a compact core in SW only, h035 a weak SW-only spot on a knot of
  a clumpy galaxy (nothing in LW). None is single-signed and point-like across bands; not candidates (not formally
  vetted). Remaining o211→o212 tiles: t-2+0, t+1±, t+2± (11) plus `--maps` re-runs of the 7 map-less earlier
  tiles and the 5 with passes (≈ 70 min at this throughput: one run's worth). Suggest adding a dipole test
  (opposite-sign lobe within 2 × FWHM, about equal |S|) to `arc_diff_morph.py`; validate it on Yan+2023 first.
- **Run 01QcfDQb (10:09–10:50Z): 28 / 28 tiles.** t−2+0, t+1±0/±1/+2/−2 and t+2−1/−2/+0/+1/+2 done (`--procs 1`, 4 jobs, OMP=1;
  2–15 CPU-min per tile, so the 456 s figure was not a constant). 598 hits, 50 without the bright-core flag.
- **`arc_diff_morph.py` dipole verdict (new):** a hit is a dipole when an opposite-sign region (|S| ≥ 3, ≥ 4 px)
  within 0.3″ reaches ≥ 0.5 × |S_hit| in ≥ 2 bands (ASSUMPTIONs; unit tests). **Validation on Yan+2023 (Warhol box re-run with `--maps`):** the first version
  flagged 3 / 11 (Dc2-W4, D31-W7, D21-S2) from bands where |S_hit| < 3, so a nearby noise lobe gave a large
  ratio (failed approach); a band now counts only when |S_hit| ≥ 3, and 11 / 11 pass. Tile verdicts unchanged by
  the fix. On the eleven tiles: dipole 11, rosette 8, edge 13, extended 3, **pass 15**.
- **Contact sheets of the 15 passes looked at:** t−2+0 h029 is a positive core inside a negative ring on a bright compact source (PSF residual). **t+2+2 h002 (64.04865, −24.05870 tile; F150W +20.6, F200W +5.6)
  and h003 (F150W +15.0, F200W +7.3) are compact positive spots on blank sky in o211 with nothing in LW (|S| ≤ 3.5):
  unvetted, the open items of this unit.** SW-only epoch-2 spots without a source match the persistence class seen
  in Abell 2744 (#246), but that is a hypothesis until `persistence_check.py` runs on them. t+2+2 h009 is +5.2 in
  F277W and +5.8 in F444W but −1.3 in F356W (inconsistent). t+2+1 h063 t+2+1 h063 fades in SW (−6.0, −6.5; F200W dipole) on a knot beside a galaxy but rises in LW (+3.3, +2.6); t+2+0 h035 is an F150W dipole with nothing in F200W (+1.8) and F277W −1.9; h087, h098 (t+1±), h025 (t+1+2) and t+2−1 h009 change sign between
  bands (e.g. F150W −7.1, F277W +6.6); h092 is a compact source with an F150W dipole; h100 is a weak SW-only
  spot (+5.3) on a galaxy knot. t+1+2 h009, h014, h019 are positive SW residuals centred on compact galaxy cores:
  **in t+1+2 the S at the 10 brightest compact peaks is > +3 for 9 / 10 in F150W and 10 / 10 in F200W (median +12,
  +9; t+2+0 F150W 7 / 7)**, so these three are a tile-wide SW core-matching residual, not single brightenings (derived). Not
  candidates (not formally vetted).
- **`--maps` re-runs of t+0−1, t−1−1/−2/−3, t−2−3 (hits identical to the stored tables):** morphology with the dipole
  verdict leaves 10 passes there (was 15; 5 are now dipoles); their contact sheets are not yet looked at.
- **Failed approach:** none new; the tile cost varies a lot, so queue dense tiles first.
- **Handoff:** **first `persistence_check.py` and `arc_diff_vet.py` (CANUCS o004 as third epoch) on t+2+2 h002 and h003**, then
  h063 (t+2+1); then o211→o213 over the tiles, then the
  `--maps` re-runs of t+0−1, t−1−1/−2/−3, t−2−3 for their contact sheets, and the Warhol box with `--maps` to
  validate the dipole verdict on Yan+2023. Add a **core-population test** to `arc_diff_morph.py` (a hit's S
  against the S distribution at the tile's compact-source peaks in that band) and validate it on Yan+2023 first.
- **Run 01UyLcH7 (12:09–12:45Z): the open items vetted** (`results/transients/macs0416_arcdiff/vet_t22/`, derived):
  - Hypothesis before measuring: t+2+2 h002/h003 are o212 afterimages. Ordinary alternative: a real short
    transient, which should show in more than one dither. Plan change: an on-sky verdict sends it to `/vet-candidate`.
  - `persistence_check.py` on 396 `_cal` exposures of o211 and o212: h002 and h003 → **persistence**. There is one
    detection each in F150W and F200W, in dither 1 of 06101/08101 on NRCB3, after F115W 04101 exposures that put 28
    saturated pixels there. h003 is the grid's g40 pixel (2033, 1926). The `_cal` contact sheet shows the saturated
    core and the fading blob.
  - With CANUCS o004 (`arc_diff_vet.py`): h002 and h003 are present only in o212. o212→c004 F150W gives S −20.1 / −14.7,
    and o211→c004 gives |S| ≤ 1.9.
  - h063, re-differenced in a box centred on it: F200W −6.7 ± 1.6 nJy (7 % of the knot), F150W −2.5 ± 2.0. The LW
    change is arc-coherent. The sheet shows a −/+ pair 0.2″ apart in F200W only, which is a registration dipole.
    Its S depends on the box (F150W −6.0 in tile t+2+1, −3.1 centred). Not a candidate.
  - **Code review found a bug in the extent test (fixed):** `arc_diff_morph.py` rescaled the smoothed S map as if S
    were white noise. S is a matched-filter output, so the rescaled noise was 2.1–3.7σ, and 18–42 % of pixels
    passed the "3σ" streak level. The map is now normalised by its own robust spread, and a correlated-noise test
    was added. Only "extended" verdicts can change. The four tiles with short extents or a uniform 20″ extent
    (t+0−1, t+0−3, t+1−2, t−1−3) were re-run with `--maps`, and their morph JSONs were replaced:
    - t+0−1 h031/h041: now rosettes;
    - t+0−3 h064/h067 and t+1−2 h041: now pass, but the contact sheets put them on one straight positive trail that
      crosses all five bands in o212 (a satellite or asteroid trail). They pass only because the top band, F200W,
      shows the trail broken up;
    - t−1−3 h016: now passes, SW-only (+5.6 / +6.0). `persistence_check.py` → **persistence**. It appears only in
      dither 4 of each o212 filter, after dither 3 put a saturated star on those NRCB2 pixels, with weak LW too, as
      in Abell 2744 g4;
    - t+0−3's other 19 hits remain "extended" (a 19.9″ F150W trail);
    - t−2−3's 28 "extended" verdicts come from the old code. That tile's diffraction spike was already confirmed by
      eye.
  - **o211→o212 over the MACS0416 arcs: 0 candidates.** This is not a limit: the morphology veto is not
    injection-calibrated (D-027 addendum 2026-10-15f).
  - **Failed approach:** the extent test uses only the top band, so a trail that is clean in F150W but broken up in
    F200W passes. Next, take the extent over every band with |S_hit| ≥ 3, re-validated on Yan+2023.
- **Handoff:** first fix the open code-review findings listed in #245's body (multi-band extent, the |S_hit| guard for
  lobes and edge, the border case, per-band caching, `Params`), re-run t−2−3 morphology and re-validate on Yan+2023; then
  o211→o213 over the 28 tiles (`--maps`, OMP=1, 4 jobs `--procs 1`), with `persistence_check.py` on
  every single-epoch compact pass. Calibrate `arc_diff_morph.py` with injections through the whole chain. Add the core-population test.

## 2026-10-15: Abell 2744 two-epoch grid, UNCOVER o001 vs DD 2756 o002: 46 hit groups, all ordinary, 0 candidates
- **Hypothesis before computing:** a catalogued position in the Abell 2744 core changed by ≥ 0.3 mag at ≥ 5σ in two
  bands between UNCOVER (2022-11-02/04) and DD 2756 o002 (2022-12-06). This pair's first epoch is independent of the
  o003/o002 run. Ordinary explanations: spikes (PA 40.8° vs 59.5°), persistence, registration, edges. Plan change: any
  survivor goes to `/vet-candidate`.
- `i2d_region.py` cut UNCOVER to the o002 footprint (SW 373 MB and LW 90 MB per band written; the SW sources are 5.2–7.7 GB each).
  `transient_grid.py` was unchanged: 4,182 positions, noise scales 1.22–1.44. Injections: −0.75 mag 94.6 %,
  −0.44 mag 82.6 %.
- **46 hit groups, by contact sheets (6 bands × e1 / e2 resampled / difference):**
  - 24 star spikes; 21 of them come from one bright star at (3.5996, −30.4291);
  - 9 registration dipoles: the 0.5″ aperture changes by ≤ 0.06 mag in every band;
  - 4 edges and 3 background;
  - 3 persistence (`persistence_check.py`: g4, g7 on UNCOVER, g39 on o002; every detection suspect, none clean);
  - 2 detector-fixed artifacts: the o003/o002 run's g16/g17, recovered;
  - 1 processing artifact: g11, a star at F115W −0.82 mag only, from a suppressed core in the UNCOVER F115W mosaic.
  - **0 candidates.** `results/transients/a2744_grid_uncover/`.
- **Failed approach / lesson:** g4 looked like the best fading source: compact in all six UNCOVER bands and gone in
  o002. Every one of its detections is in dither 4, on pixels where the bright star's saturated core sat in dither 3.
  This is SW + LW persistence, so a multi-band detection does not rule out persistence. D-027 addendum 2026-10-15e.
- Data: 6 o002 `_i2d` (4.6 GB) plus the UNCOVER cuts, streamed and deleted.
- **Handoff:** the next Abell 2744 pair is UNCOVER F356W vs ALT 3516 F356W, single band (`--min-bands 1` plus
  `persistence_check.py`), validated on PLATE-23a once its position is checked. Or move the grid to another cluster
  with two NIRCam epochs.

## 2026-10-15: S0-2026-10-15b re-check: the proposed static radiation-fluid background does not exist; two over-strong claims withdrawn (derived)
- **Question (owner, ≤ 1 h):** is the proposed next background self-consistent, and is a solver worth building?
- **Background obstacle** (sympy-verified):
  - A static perfect fluid in −N²dt² + dl² + r²dΩ² obeys p′ = −(ρ + p)N′/N. With p = ρ/3 that gives ρ = C/N⁴.
  - With N finite and non-zero at both asymptotic ends (no horizon), ρ → 0 forces ρ ≡ 0.
  - It cannot be truncated either: without a surface layer, p must be continuous.
  - So no Ellis + static isotropic radiation background exists, and no solver will be built. This holds only for
    this closure (not for directed, injected or anisotropic radiation).
- **Withdrawn:**
  - The general spherical no-go: Birkhoff needs a vacuum gap, and Ellis's phantom scalar has monopole waves.
  - The claim that a first-order drive must be non-perturbative. h/Ω² is the mode's relative jitter, not
    necessarily the background's. Whether the background stays perturbative is undetermined until h is derived
    from a source, so a direct drive is not excluded.
- **Restated:**
  - The thin-shell toy is the static stability of already-trapped radiation, comparing different exotic-matter
    theories: the EoS intercept moves with f.
  - The 35–130 % and 10⁵² W figures are model estimates only.
  - "Not found" describes four queries only.
- **Paused:** a stability calculation is proposed only with a specified radiation distribution, stress tensor,
  boundary conditions, confinement or supply mechanism, and a fixed matter theory.

## 2026-10-15: S0-2026-10-15b Kapitza screen (partly superseded by the re-check above): an ordinary high-frequency drive can act on a wormhole throat only through its averaged stress, at about 10⁵² W or under an unproven confinement (derived, toy)
- **Question (owner):** can Kapitza-style dynamic stabilisation, driven by an explicit source, suppress known
  wormhole instabilities? Record: `docs/state/units/S0-2026-10-15b.md`. ≤ 2 h; X4/R1 paused.
- **Literature** (checked in the bodies):
  - Kapitza criterion h > √2 γΩ (1407.4803 §5; 2507.02736).
  - Floquet SYK (2404.08394) is a boundary-coupled AdS₂ model whose drive heats and closes the wormhole; it does
    not transfer to 4D.
  - Ellis radial mode β ≈ 1.18 c/r (0806.0608 Table I).
  - No prior paper stabilises a wormhole by driving or applies Isaacson averaging to one.
- **Derived:**
  - Spherical external drives cannot reach the l = 0 throat mode (shell theorem; 4D only).
  - Non-spherical fast drives act at second order, through the Isaacson / Brill–Hartle stress, which is positive
    and satisfies the NEC.
  - A first-order drive would need a stiffness modulation of about 20/a², 6–7 times the Ellis potential depth.
- **Toy (exact thin-shell junction conditions):**
  - Confined 2D radiation can stabilise the throat when the exotic EoS slope is < ½. For throats a₀ ≥ 4M it needs
    radiation energy 0.35–1.3 × |σ₀| and raises the exotic negative energy by 35–130 %; a₀ = 2.5M needs more.
  - It destabilises for slopes > ½.
  - Unconfined, it needs about 2–8 × 10⁵² W whatever the throat size.
- **Not done:** the field-supported (Ellis + radiation fluid) eigenvalue, about 3–4 h, which decides the sign for
  an explicit Lagrangian; S6a's 5D pair.
- **Verdict:** pause. A concrete shaker exists, but it needs more exotic matter plus 10⁵² W or a hypothetical
  confinement, and it does not make a communication channel.

## 2026-10-15: X4 S1f: the validated unlensed search finds no ordinary solution that makes R1 fail the screen; R1 stays undetermined (simulated)
- **Gate revision (owner, recorded before running):**
  - An exactly verified ordinary solution with ρ_req > 30 would settle R1 without proving the whole tool
    reliable.
  - Not finding one supports nothing.
- **Check:** the S1e unlensed procedure (validated on V6 and V7), seeds 21–23, on the S1c family-D R1 target, with
  the saved solutions re-scored.
  - Best FF 0.91351, at q 2.65 with a nearly anti-aligned |χ1| = 0.99 primary, viewed edge-on.
  - An independent explicit-ψ rebuild at pad 64 and pad 256 agrees to 1.2e-7.
  - ρ_req 7.4 against the 30 needed (the screen needs FF > 0.994987); intrinsic SNR needed 38 (≤ 100 holds).
  - The best ordinary fit of any kind is still 0.945 (lensed, S1c).
- **Result:** no counter-example, so R1 stays undetermined. No pilot proposed; S2 not started.
  - Missing: a validated positive-lens search, and a consistent unlensed optimum (seeds give 0.892 and 0.914).
  - 0.6 h used; X4 has about 7.2 h left.

## 2026-10-15: X4 S1e: joint lens + intrinsic search makes the unlensed fits reliable; one lensed check still fails, so R1 stays undetermined (simulated)
- **Question (owner):** with a joint search, does the tool pass its injection checks, and what is R1's verdict?
  Diagnostics and plan frozen first (`docs/state/units/X4.md`, S1e).
- **Record corrections:**
  - Bilby can run XPHM with phase marginalisation turned off. It was not used for task fit and cost; the
    10⁵–10⁶-call figure is an estimate.
  - "No existing tool" is narrowed to "no ready-to-use complete pipeline found in this round's check".
- **Diagnostics** (truth used only here):
  - The formal parameter path scores every truth at ≤ 3e-16.
  - The cached lens grid alone leaves ε 9e-4 – 1.3e-3 even with the true intrinsics, so it can only locate the
    region.
  - Exact continuous refinement from there reaches 6e-6.
- **Validation** (exact lens, pad 64):
  - U: ε ≤ 2.1e-6 on both seeds of V6 and V7.
  - P: V5 2.4e-5 / 3.7e-5; V9 1.5e-4 and **1.5e-3**. The failing seed's DE was still improving at its
    400-generation cap, and its refinement was still gaining at its 10-round cap.
  - The tool fails the frozen rule, so **R1 was not fitted** and stays undetermined. No physics conclusion.
- **Handoff:**
  - Minimal failing case: `scripts/x4_s1e_joint.py one V9 11`.
  - Continuing likely needs about 1,000–1,500 P generations (an estimate: about 4–5 h on 4 cores, at least about
    2.5–4 h on any number of cores without a code change) or advice on a precession parametrisation.
  - Owner's option: an R1 U fit testing outcome 1 only (about 0.5 h).
  - No pilot proposed; S2 not started. 1.8 h used; X4 has about 7.8 h left.

## 2026-10-15: X4 S1d: the reference global search (SciPy DE) fails its injection checks; R1 stays undetermined (simulated)
- **Question (owner):** does R1's negative-lens XPHM waveform keep a reliably identifiable difference, enough for a
  real-data pilot? Reuse check and plan frozen first (`docs/state/units/X4.md`, S1d).
- **Reuse:**
  - SciPy differential evolution is the reference search.
  - Polarisation and amplitude are maximised analytically, as in precessing searches; checked against a ψ scan.
  - Bilby/dynesty was not used: it does inference, not max-match, at an estimated (not measured) 10⁵–10⁶
    calls. It can run XPHM with phase marginalisation turned off (wording corrected in S1e).
  - PyCBC has no max-match optimiser for this objective (and is GPLv3). GLoW computes lens factors, which we already
    have exactly.
- **Result:** the tool fails the frozen rule (ε ≤ 5e-4 on both seeds).
  - Unlensed: ε 5e-6 – 1.5e-3, much better than S1c's 0.026, but every run hit its generation cap.
  - Lensed: ε 0.045–0.091 in 3 of 4 runs. The lens-grid scan from unlensed intrinsics picks a weak lens, and the
    node-repeat stop ends the search there.
  - So the R1 case was not fitted. R1 stays **undetermined**; this is not evidence for or against the
    negative-mass model.
- **Handoff:** no pilot proposed; S2 not started. Remedy (owner's call, about 4–4.5 h): a joint lens + intrinsic DE
  on the cached lens grid, and longer unlensed runs. About 1.3 h used; X4 has about 9.6 h left.

## 2026-10-15: Abell 2744 two-epoch grid (DD 2756 o003/o002): 22 hit groups, all ordinary, 0 candidates
- **Hypothesis before computing:** a catalogued position in the Abell 2744 core changed by ≥ 0.3 mag at ≥ 5σ in two
  bands between 2022-10-20 and 2022-12-06 (47 d; e.g. the DD 2756 lensed SN or a caustic transient). Ordinary:
  spikes, persistence, proper motion, edges, background. Plan change: any survivor goes to `/vet-candidate`.
- **Pair choice (failed approach first):** UNCOVER o001 (2022-11) vs o006 (2024-07) looked ideal by MAST centre
  coordinates, but o006's mosaic covers Dec −30.43 to −30.55 and misses the core. The ALT and MegaScience epochs share
  only F356W or F090W with earlier data. The DD 2756 visits have six shared bands over the core.
- `transient_grid.py`, unchanged (6 bands, 3,431 positions, noise scales 1.18–1.34). Injections: −0.75 mag 99 %,
  −0.44 mag 89 %. **22 hit groups:** 12 star spikes/wings (the PA changes 30°→60°), 1 star wing (g13, 20.5 mag
  point source, no proper motion beyond the 13/22 mas frame offset), 5 persistence, 2 detector-fixed artifact, 1 galaxy-edge background, 1
  mosaic edge. **0 candidates.**
  `results/transients/a2744_grid_2756/` (`hit_verdicts.ecsv`).
- **Persistence:** g0/g3/g4/g6/g7 are diffuse SW-only blobs in epoch 1. They are absent in the simultaneous LW
  exposures, in epoch 2 and in UNCOVER 13 days later. `persistence_check.py` gives "persistence" for all five.
  g16/g17 (epoch 2, SW only): the tool gives on_sky / inconclusive, but every detection of both sits on one NRCB3 pixel
  (~1855, 1976), in dithers 2 and 1, with S/N decaying (F115W 64 → 34, F150W 11, F200W 5). That makes them a
  detector-fixed feature at two sky positions (by hand). Gap: the tool checks each position alone.
- **Contact sheets looked at:** six bands × (e1, e2 resampled onto e1, difference), 2″ stamps; UNCOVER F150W, F200W
  and F277W stamps at the eight artifact positions. First sheets without resampling were misleading: the 30° roll
  made stars look displaced.
- **Validation limit:** there is no published Abell 2744 transient with coordinates in this window (the DD 2756 SN
  has no public position), so recovery rests on injections and on the grid's MACS0416 validation (D-027 addendum).
- New: `scripts/i2d_region.py` (byte-range SCI/ERR cut of a huge mosaic to another mosaic's footprint; unit tests),
  for an UNCOVER pair. Data: 12 `_i2d` (9.6 GB) streamed and deleted.
- **Handoff:** UNCOVER o001 (2022-11-02) vs DD 2756 o002 (2022-12-06), with `i2d_region.py` cutting UNCOVER SW to
  the 2756 footprint. UNCOVER F356W vs ALT 3516 F356W (2023-11/12) is single-band, so it needs `--min-bands 1` plus
  the persistence test; PLATE-23a (Pang+2026) would validate it once its position is checked.

## 2026-10-15: X4 S1c: R1 keeps its residual against validated aligned-spin fits; undetermined with IMRPhenomXPHM (simulated)
- **Question (owner):** does R1's large difference (30 M☉ behind a 300 M☉ negative lens, y 0.3) survive a validated
  ordinary fit and a more complete waveform? Plan frozen first (`docs/state/units/X4.md`, S1c). 2.0 h, the cap.
- **Tool:**
  - One fitter serves validation and the case fit: Nelder–Mead restarted to convergence, plus a frozen 1,271-node
    lens-grid scan.
  - The FFT length is the next fast length (FF change ≤ 1.6e-7, 5.6× faster). A batched-FFT grid scan was measured
    slower and not used.
  - S1b's failed injection is now recovered (ε 3.5e-6); every aligned-spin check passes.
  - The XPHM unlensed check fails (ε 0.026 > 0.0125). The XPHM lensed check passes from one start only.
- **Result:**
  - Aligned-spin, dominant-mode templates: the residual is kept, ρ_req 5.8 (observed SNR), intrinsic SNR 30. It is
    bound-conditional (q 15, |χ| 0.99) and provisional: the frozen saved-solution starts were cut for budget. The best mimic is a strong positive lens (2,400 M☉, y 0.1).
  - IMRPhenomXPHM: **undetermined**. The best ordinary fit found is FF 0.945 (ρ_req 9.2), from precession with
    near-maximal spins plus a positive lens (1,400 M☉, y 0.22). The starts disagree and the fits did not converge.
- **Disclosed:**
  - family-A saved starts were cut for budget;
  - family D used only 4 of the 25 saved starts, and two of those fits were stopped at the cap;
  - the results file was post-processed after the stop (label, grid maps);
  - the convergence flag excludes the intrinsic restart status.
- **Wording tightened:** "absorbed" means only ρ_req > 30; the difference is smaller, not gone. It says nothing
  about the 16 untested S1 cases.
- **Handoff:** no real-data pilot proposed; S2 not started. Next (owner's call): a validated precessing fitter for
  R1.

## 2026-10-15: MACS0416 arc-difference hit h108 is an arc-segment residual; arc-coherence vetting test
- **Hypothesis before measuring:** h108 (o211→o213, #242) is a point source on a faint thin arc that brightened. It
  would be one PSF-sized spot, with the same sign in every band, and additive over the epochs. A matching residual
  would also appear on the neighbouring knots of the arc.
- There is no jw01176 o214; the #242 handoff meant o213. **CANUCS jw01208 o004 (2023-01-11)** is an independent fourth
  epoch between o212 (2022-12-29) and o213 (2023-02-10), covering h108 with 8 exposures. Five pairs differenced.
- `scripts/arc_diff_vet.py` (new; unit tests on synthetic arcs): forced aperture fluxes in nJy with blank-sky and
  **arc noise** (apertures of similar epoch-1 arc flux), S at the hit, and **arc coherence**: the fraction of
  neighbouring knots (0.25–1.0″) with S of the same sign and ≥ 0.5 × |S_hit| (ASSUMPTIONs).
- **Result (derived):** the fluxes are additive (F356W o211→o212 + o212→o213 = +5.6 vs +5.0 nJy direct); the largest
  change is o211→c004, about 13 nJy (28.6 AB) in F277W–F444W. But the arc's knots follow h108 in 4 of 5 pairs, including both
  pairs without o211: c004→o213 F356W knots −5.5, −5.3, −4.2 (h108 −3.7). In o212→o213, F277W rises (+4.2 to +6.6)
  while F356W falls (−3.8 to −5.2). **Verdict: artifact (arc-segment PSF/background matching residual); not a
  candidate.** Record: `docs/candidates/macs0416-arcdiff-o211-o213-h108.md`; JSON in
  `results/transients/macs0416_arcdiff/vet_h108/`.
- **Validation:** the Yan+2023 arc transients are never flagged arc-coherent in their discovery pair (0 / 9
  testable); flags appear only in the other pair, where the transient is weak and the Warhol arc carries other
  transients. Caveat: coherence can veto a weak transient on an arc with several real ones.
- **Contact sheets looked at:** 1.5″ and 0.6″ stamps, five pairs × five bands.
- **Failed approach:** the first per-band "max |S| within 0.2″" numbers (mixed signs) were misleading; S at the exact
  position, and aperture fluxes against arc noise, are the measurements to use.
- **Handoff:** tile the rest of MACS0416's arcs with `arc_diff.py` (adopted settings), add CANUCS o004 as a fourth
  epoch, and run `arc_diff_vet.py` on every unflagged hit. A per-segment local kernel may remove the arc residual.

## 2026-10-15: MACS0416 arc differencing: fitted pixel kernels remove the arc ridges and the compact-core residual
- **Hypothesis before computing:** the arc ridges left by #241 are a PSF-matching failure that a least-squares pixel
  kernel (Bramich 2008 style) removes without losing the published arc transients. Plan change: if recovery of the
  Yan+2023 transients drops, the kernel is not adopted.
- `scripts/arc_diff.py`: `--kernel-px 4` (9 × 9 kernel + constant, fitted on the whole box, 4σ clipping),
  `--kernel-stamps` (second kernel for compact-source stamps, 97th-percentile peaks, leave one stamp out),
  `near_bright_core` flag (0.8″, 99.9th percentile; ASSUMPTIONs). Unit tests on synthetic scenes.
- **Results (20″ box, five bands; derived):**

  | PSF match | Ep1→Ep2 published hits | Ep1→Ep3 (pair 31) | compact-peak residual, SW | unflagged hits o212 / o213 |
  |---|---|---|---|---|
  | Gaussian + scale (#241) | 4 / 5 | — | +20–43 % | — |
  | whole-box kernel | 4 / 5 | 3 / 4 | +11–28 % | 30 / 28 |
  | stamp-only kernel | 1 / 5 | 2 / 4 | ≈ 1 % | 2 / 9 |
  | stamps ∪ arc pixels, one kernel | 2 / 5 | 2 / 4 | +2–10 % | 2 / 9 |
  | **whole-box + stamp kernels (adopted, after review fixes)** | **4 / 5** | **2 / 4** | **≤ 3 %** | **4 / 8** |

  Adopted run: injections on bright pixels 28.0 mag 0.79–1.0, 28.5 mag 0.38–0.96 (F444W lowest); the bright-core
  flag costs about 30 % of them (recovered and unflagged in that band: 0.64–0.73 at 27.5–28.0 mag). Missed: D21-W3,
  D31-W5 (≤ 4.8σ in every band) and, after the review fixes, D31-S4 (it was a hit before them). D23-S3 is a hit in
  o211/o213 (negative). D21-W1 is negative in o211/o213 (brighter in epoch 1 than in epoch 3; observed).
  `results/transients/macs0416_arcdiff/summary_o211_o21{2,3}_kernel.json`, `hits_*_kernel.ecsv`.
- **Contact sheets looked at:** the whole-box kernel removes the Warhol and Spock arc ridges in every band; the
  residual it leaves is positive cores of compact sources in F150W/F200W (stars, knots, galaxy cores), which a
  stamp kernel fixes. All 4 unflagged o211/o212 hits are published transients. Of the 3 unexplained o211/o213
  hits, 2 are a rosette wing (h080) and the box edge (h109); **h108** (64.03682, −24.06626; F200W/F277W, 5.7σ) sits
  on the arc noted in #241 with no visible point source. **Unvetted; not a candidate.**
- **Failed approaches:** a stamp-only kernel (it fits cores but not the arc light, and loses the arc transients);
  one kernel on stamps ∪ arc pixels (a compromise worse on both); leave-one-stamp-out alone changed nothing for
  the published transients (they are not in stamps), so self-absorption was not the cause.
- Review fixes (code-review): leave-one-out fits with too few rows fall back to the whole-box kernel; stamp
  pixels are never differenced with a kernel trained on themselves; the final clip is refitted; stamp-region
  variances use the stamp kernel.
- **Not covered:** PSF rotation rosettes around bright stars (flagged, not removed); only one 20″ box.
- **Handoff:** vet o211/o213 h108 (third epoch o214, cutouts per band); then tile the rest of MACS0416's arcs with
  the adopted settings.

## 2026-10-15: X4 S1b: against precessing, higher-mode binaries the representative passing cases fall below the screening threshold (simulated)
- **Question (owner):** after the ordinary explanations get a fuller fitting chance, is there still a representative
  case worth taking to real data? Plan and criteria frozen first (`docs/state/units/X4.md`, S1b).
- **S1 status corrected:** "18 pass" is a preliminary result of the searches run so far, not a proven optimum.
- **Numerical stage** (4 exploratory cases chosen from S1; multi-start Nelder–Mead with restart convergence;
  fit-error injections):
  - R2 and R3 keep a residual against aligned-spin dominant-mode models. Strictly, they are undetermined: the
    best P block descent was not converged (review finding). Step D was run on them anyway, as a disclosed
    deviation.
  - R1 (the large-difference case) is undetermined: the positive-lens fit fails its own injection test
    (ε 0.13).
  - The R4 control is absorbed.
- **IMRPhenomXPHM** (target and templates; no free overall phase): R2 (ρ_req 30.8) and R3 (35.8) are absorbed, which here means only ρ_req > 30: the difference is smaller, not gone.
  - R2 through an edge-on inclination (higher modes); R3 through in-plane spins at inclination 49–84°. q stays
    1.2–1.7.
  - R3 was already absorbed in the frozen run (31.4).
  - R2 passed the frozen run (28.9) and is absorbed only after post-hoc extra starts. More search can only raise
    ρ_req.
- **Post-hoc, labelled:** convergence continuations and 8 extra R2 starts, after the frozen runs hit their
  evaluation caps.
- **Handoff:** no real-data pilot proposed; S2 not started. Open: R1-type cases need a P optimiser that passes its
  injection test, then XPHM (owner's call). Not covered: one target orientation, real noise, priors, other lenses.
## 2026-10-15: MACS0416 arc difference imaging (o211/o212): tool validated on compact arc transients; arc ridges remain
- **Hypothesis before computing:** two-epoch difference images reach the caustic-crossing stars on the Warhol and
  Spock arcs that the catalog grid cannot (D-027 addendum). Ordinary: misregistration, PSF and zero-point differences,
  star spikes, persistence; known transients (Yan et al. 2023). Plan change: if the published arc transients are not
  recovered, fix the tool before any search.
- New `scripts/arc_diff.py`: S3 byte-range box (both epochs, SCI + ERR), resample, global + tiled registration
  (3″), Gaussian blur of the sharper epoch and a flux scale fitted on the brightest 10 % of pixels, 0.6″ median
  background, matched-filter S ≥ 5 in ≥ 2 bands (ASSUMPTIONs). Unit tests on synthetic images.
- **Validation (20″ box, F150W/F200W/F277W/F356W/F444W):** 4 of 5 published Ep1→Ep2 arc transients are hits
  (D21-W1 13σ, W2 6σ, S1 9σ, S2 7σ); W3 peaks at 4.9σ. Injected point sources on bright pixels: 28.0 mag 0.89–1.0,
  28.5 mag 0.58–0.95 (LW lowest). Flux scale epoch 2/epoch 1 = 0.977–0.986 in every band (derived).
  `results/transients/macs0416_arcdiff/summary_o211_o212.json`.
- **Failed approaches (contact sheets looked at, three iterations):** global shift + global-rms blur left dipole and
  positive ridges along every thin arc (blurring an epoch also lowers its noise, so the global rms over-blurs);
  tiled registration alone did not remove them; scoring the blur on bright pixels cleaned the Warhol region in LW,
  but the Spock arc and the arc near (64.0369, −24.0664) still show a positive ridge in F200W and F356W.
  D31-S4 at 6.8σ in this Ep1→Ep2 difference sits on that ridge, so it is not a detection.
- **No search result:** 149 hits, unvetted, mostly arc ridges and bright-star residuals. No candidate claimed.
- Data: ten 20″ boxes streamed by byte range (no mosaic stored).
- **Handoff:** fix the arc ridge (fitted PSF-matching kernel, e.g. a pixel kernel by least squares on stars, or a
  local flux scale along arcs), re-validate on the five Ep1→Ep2 transients, then o211/o213 (W5–W7, S4).

## 2026-10-15: MACS0416 grid, epoch 1 against epoch 3 (o211/o213): no new transient
- **Hypothesis before computing:** a two-band change between 2022-10-07 and 2023-02-10 that the published search
  (Yan et al. 2023, F356W-led) did not report. Ordinary: as in the o211/o212 entry below. Plan change: any survivor
  goes to `/vet-candidate`.
- Same command and defaults as #238: 8,345 positions (197 merged after refinement), 3,470 measured in all four
  bands, 104 hits in 50 groups: 47 bright-star spikes, wings or footprint edges, 2 SW-only persistence
  afterimages (`persistence_check.py`: every detection suspect), SN01 (`on_sky`, 26 clean exposures; mixed sign).
  **0 new candidates.** Injection −0.75 mag 95 %, −0.44 mag 40 %. Contact sheets looked at.
  `results/transients/macs0416_grid_o213/`.
- **Blind spot, larger here:** neither the o211 nor the o213 catalogs have an entry within 3.2″ of the Warhol arc,
  so its five published transients (D21-W1/W2, D31-W5/W6/W7) have no grid position; in o211/o212 only the o212
  catalogs supplied them. Arc transients need image differencing, not the catalog grid.
- Data: o211 and o213 mosaics (6.4 GB) streamed and deleted.
- **Handoff:** o212/o213 is the last PEARLS pair (expect the same limits); the higher-value step is PSF-matched
  difference imaging of the Warhol and Spock arcs, validated on the 12 published arc transients.

## 2026-10-15: MACS0416 two-epoch grid, validated on published transients: two grid fixes, no new transient
- **Hypothesis before computing:** the grid recovers the published PEARLS epoch-1→2 transients (Yan et al. 2023:
  6 caustic stars, SN01, SN02); any further two-band change in o211/o212 is a candidate. Ordinary: spikes,
  persistence, SNe and caustic stars (the expected populations). Plan change if the known cases are missed.
- **Validation failed first: 0 of 8 recovered.** Causes (D-027 addendum 2026-10-15): a 0.20″ frame offset of the
  published positions; per-band recentring pulled SN01's LW apertures onto a neighbour; SN01 changed colour
  (fades in F115W, brightens in F356W), which the same-sign rule rejects.
- New: `transient_grid.py --recentre-in origin` (default; centroid once where the catalog saw the source) and
  mixed-sign hits (column `mixed`), `--catalog-bands`, re-merge after refinement, with unit tests. SN01 recovered; the new rules add only that row.
- **Result:** 174 hits in 59 groups: 50 star spikes and wings, 6 edges, 2 persistence (`persistence_check.py`),
  SN01. **0 new candidates.** Injection −0.75 mag 95 %, −0.44 mag 46 %. Contact sheets looked at.
  `results/transients/macs0416_grid/`.
- **Failed approach / limit:** the caustic stars (F356W 27.1–28.6 on arcs) are below the grid's depth (|σ| ≤ 3.3),
  and SN02 has no catalog position of its own. The grid cannot test transients on arcs; image differencing can.
- Data: 8 `_i2d` mosaics (6.0 GB) streamed and deleted.
- **Handoff:** Ep1/Ep3 (o213) and Ep2/Ep3 with the same command; arc-region image differencing (PSF-matched) is
  the step that would reach the caustic stars; re-run Sunrise/SMACS under the new defaults (cheap, ~10 s each,
  needs the mosaics again).

## 2026-10-15: X4 S1: free aligned-spin binaries mostly do not absorb a negative-mass lens's GW signature (simulated)
- **Question:** with masses, spins, amplitude, time and phase free (IMRPhenomXAS, aLIGO design curve LIGO-P1200087),
  can an unlensed binary or a positive point lens fit a binary lensed by a negative point mass? Configuration
  and screening threshold were frozen first (`docs/state/units/X4.md`, S1).
- **Tool:** validated (FF 0.9998–0.99995 for matching models; positive-lens optimiser floor 0.9963). Exact lens
  factors with a tested geometric-optics fallback at very large w, cached on disk.
- **Result (36 cases, all converged):**
  - Main run: 19 pass the screen. 17 fail: 13 are too demagnified to be seen (intrinsic SNR ≥ 124), and 4 are
    absorbed by a positive lens (200 M☉ binary behind 100 M☉, or behind 300 M☉ at y = 1.5).
  - The frozen 6-parameter positive-lens refinement keeps all 19.
  - With mass ratio up to 15, 18 of 19 pass, for 30–60 M☉ binaries behind 100–1,000 M☉ lenses and 200 M☉ behind
    300–1,000 M☉, using the best fit over all stages. Best ordinary FF 0.63–0.98 (unlensed) and 0.75–0.99
    (positive lens); observed SNR needed 4.5–20, intrinsic 20–95. The result is bound-conditional: fits run to
    q = 15.
  - Extreme mass ratios absorb part of the signature (fits run to q = 15), so higher modes and precession are
    needed next.
  - IMRPhenomD fits agree within 0.0065.
- **Review fixes:**
  - The first IMRPhenomD cross-check had silently used IMRPhenomXAS; it was rerun.
  - The frozen refinement was run.
  - Bounds and time-resolution effects are disclosed.
- **Not covered:** precession, higher modes, eccentricity, other lens models (SIS, embedded, binary), a detector
  network, real noise, priors and selection. Screening threshold only, not a detection threshold.
- **Handoff:** S1 gate met, conditionally (aligned spins, dominant mode). The S2a pilot on GW231123 (≤ 3 h, after a
  higher-mode and precessing check) is proposed; it waits for the owner.

## 2026-10-15: Sunrise two-epoch grid on every catalogued position: no transient (D-027 addendum)
- **Hypothesis before computing:** a source in the o010/o120 overlap changed by ≥ 0.3 mag at ≥ 5σ in two bands, but
  the catalog stage and its two-band rule missed it (e.g. a blue transient seen only in F090W and F115W).
  Ordinary: spikes, persistence, moving objects, background structure. Plan change: any survivor goes to
  `/vet-candidate`.
- New: `scripts/transient_grid.py` (whole-mosaic forced photometry on the union of both epochs' catalogs, noise
  scale from all positions, injections with the real zero point) and unit tests; `results/transients/sunrise_grid/`.
- **Result:** 6,401 positions (2,331 measured in all four bands), 66 hits in 36 groups: 34 star spikes, streaks or
  wings, and the known persistence afterimages `n0022` and `n0150` (recovered with no catalog-stage input).
  **0 candidates.** Injection at nominal amplitude: −0.75 mag 100 % (198/198), −0.44 mag 53 % (before by-eye
  vetting). Contact sheets looked at.
- **Failed approaches:** a difference of two negative fluxes (annulus brighter than the aperture in an extended
  galaxy) passed as appeared/disappeared; now one epoch needs positive flux. A zero point recomputed on the injected positions absorbed the injected brightening (5 %
  recovery); fixed by using the real grid's zero point and scale.
- Data: eight `_i2d` mosaics (6.4 GB) streamed into the gitignored data root and deleted after the run.
- **Handoff:** the same grid for Sunrise o010/o052 and SMACS/VENUS (F150W, F444W), with a spike veto first.

## 2026-10-15: S0 screen after X3: GW wave-optics lensing by negative-mass objects qualifies (X4)
- Three directions (`docs/state/units/S0-2026-10-15.md`):
  - A, GW lensing by repulsive lenses: **qualifies**.
  - B, VASCO vanishing sources: not qualified; no mechanism links it to the hypothesis.
  - C, the quantum-processor wormhole: not qualified; it is a simulation of a toy model.
- **Minimal step (A; derived and simulated, no strain):**
  - Closed-form point-lens amplification factor for either sign, checked against the diffraction integral
    (≤ 3e-7 at the tested points) and against the W3 magnification (< 3 %).
  - A negative-mass lens is a low-pass filter on GWs.
  - With intrinsic parameters fixed, it separates from the best positive point mass at observed SNR
    ρ ≈ 3.1–16.5 for M_Lz ≥ 300 M☉ and y ≤ 1 (4.8–46.5 at y = 1.5), but not for 30 M☉ lenses.
  - The separable cases are demagnified, so their detectable volume falls by ≳ 100×.
  - Review fixes: exact residual ρ²(1 − O²); the Ellis wormhole is a separate model; Kobrin, Schuster & Yao
    cited for C; X4 gates sharpened.
  - Real-data hook: GW231123, the GWTC-4.0 lensing outlier, has been fitted only with positive lenses.
- **Handoff:** X4 S1 (intrinsic-parameter degeneracy with an IMR waveform, ≤ 4 h) is proposed, not started.

## 2026-10-14: MACS1149 system 16: z 2.5–2.9 from the pair; a possible far image (CANUCS 5106117)
- **Hypothesis before computing:** system 16's far image is detectable along its redshift track and fixes z, or
  no z keeps every predicted image consistent in both models. Ordinary: a faint far image, chance field sources.
  Plan change if no z in 2–6 is allowed in both models.
- New: `scripts/m1149_sys16.py` (CATS v4.1 and Sharon v4cor z scan, pair rms, forced photometry of every extra
  image in three bands, colour matches at one offset) and unit tests; output
  `results/lens_consistency/macs1149-cats/sys16_track.json`.
- **Result** (D-037 addendum 2026-10-14, docs/fields/macs1149.md): the pair is reproduced at z 2.10–2.90 (CATS) and
  2.50–3.30 (Sharon); joint 2.5–2.9, overlapping the CANUCS photo-z of 16.2. The far image is predicted ≤ 2.5σ
  there (point-source μ). One colour-matched source near both models' far image at z ≈ 2.5–2.65, CANUCS 5106117
  (z_phot 2.94, 2.49–3.16), is a possible third image; the three other matches have photo-z 1.23, 1.68 and 4.59.
  Stamps looked at. **Null:** no system 16 image is unmet.
- **Failed approach:** the far-image track as a redshift ruler; the point-source |μ| of the fold pair (≥ 39) makes
  the predicted far image ≤ 2.5σ, so photometry did not constrain z. First-pass colours measured each band at its
  own best offset (caught in review; now one F277W offset for all bands, which also found S1).
- **Handoff:** MACS1149 system 16 is settled up to spectroscopy (16.1/16.2 or 5106117). Next field items in TASKS:
  the Sunrise rel_weight plateau, duplicate merged sources (Abell 2744 `3999`/`7179`).

## 2026-10-14: MACS1149's 11 untested counter-images: none unmet in both models
- **Hypothesis before computing:** one of the 11 CATS forced rows without a reference flux (systems 13, 14, nine SN
  Refsdal host knots) is a predicted image both models need and the data do not show. Ordinary: model copies of
  catalogued images, resolved host light, images below the noise. Plan change if a gated row is `absent` and Sharon
  v4cor predicts it too.
- New: `scripts/m1149_refs.py` (sibling references without the |μ| cap in F150W/F277W/F444W; Sharon v4cor solved per
  system, D-041 cross-model rule) and unit tests; tracked input and output in `results/lens_consistency/macs1149-cats/`.
- **Result** (D-037 addendum 2026-10-14, docs/fields/macs1149.md): 0 `absent` in any band, gated or ungated. 13 is
  CATS's misplaced 13.2; 1002 and 1222 are CATS-only extras; 1007 is both-model with μ 18.3 vs 0.1 (untestable); 14
  is undetectable (2.4σ); six both-model rows lie in the resolved host images 1.2/1.3 (ungated `recovered` ratio
  1.4–1.9, or untestable). Stamps looked at.
  **Null:** no MACS1149 counter-image is unmet in both models.
- **Failed approach (caught in review):** reading "Sharon's nearest image lies on a catalogued image" as "CATS
  misplaced it" without checking that CATS reproduces that image; fixed by splitting Sharon's images first.
- **Handoff:** no MACS1149 counter-image is unmet in both models (six rows untestable, no injection limit). Next field items in TASKS: system 16's far-image
  track (fixes its z), the Sunrise rel_weight plateau, duplicate merged sources.

## 2026-10-14: X3 G2 prerequisite: astrometry mostly repeats the blend effect; narrow lens-shift gain
- **Question before computing:** can Gaia epoch astrometry plus photometry tell a W3 negative-mass lens from an
  ordinary blended variable, with the same blend freedom in both? The criterion was committed first:
  Δχ² ≥ 25 measurable, 9–25 marginal, < 9 not measurable.
- **Analytic result (`docs/state/units/X3.md`, G2 prerequisite):** the blend-ratio photocentre shift (∝ 1/F along
  a fixed line) is reproduced exactly by any one-variable blend (residual ~1e-24). Only the lens's own
  image-centroid shift is new.
- **Cases (`scripts/x3_g2_ident.py`, `results/x3/g2_ident.json`; simulated):**
  - The image shift is measurable against that ordinary model for G ≲ 17, θ_E ≳ 3 mas and t_E ≈ 100 d, under the
    assumed per-transit σ (doubling σ divides Δχ² by 4). Base
    case Δχ² 70; G 15: 486; G 19: 10; θ_E 1 mas: 8; t_E 30 or 300 d: 6–7.
  - It adds sign-of-mass information at most at G 15 or θ_E 10 mas (Δχ² ≤ 42, ≤ 67; upper bounds, because the
    positive-mass comparison keeps W3's t₀, t_E and u₀).
  - Against two variable blended stars, astrometry alone adds nothing.
- **DR4 (ESA DR4 content page):** epoch astrometry for all sources in the main astrometric processing. Whether
  it carries AL coordinates, scan angles and uncertainties, and its faint-source coverage, are unknown.
- **G1 corrections (owner):**
  - the 196 flags were excluded by rules, not individually proven ordinary;
  - the 92–99.6 % RUWE figure and the blended-prior limit are model estimates;
  - the claim that DR4 astrometry would make the photocentre motion a signature is withdrawn.
- **Handoff:** no DR4 development until ESA documents the epoch-astrometry content. If it fits (AL, scan angle,
  σ for G ≲ 17), build a joint photometry + image-shift likelihood on dev injections against the ordinary model.

## 2026-10-14: X3 G1, W3 screen of held-out Gaia GAPS: 196 flags, no candidate, conditional limit
- **Hypothesis before computing:** negative-mass lenses would show the W3 dip in unselected Gaia light curves.
  Ordinary: eclipsing binaries, dust dimmers, LPVs, single-scan photometry, crowding. Plan change if any flag
  survives ordinary vetting with W3 morphology.
- **Counts:** the dev split `MOD(source_id, 10) = 0` is 20 %, not 10 %, because GAPS ids are even. At G ≤ 19 the
  held-out set is 423,598 sources. The split is kept as frozen.
- **New scripts:**
  - `x3_g1.py`: full screen with a repeat-dip veto (no period search) and a per-band blend colour test; ECL, YSO
    and LPV references; selection bound.
  - `x3_bulk.py`: streams the bulk epoch-photometry files; verified identical to DataLink on 309 dev sources.
  - `x3_vet.py`: batch vetting.
- **Continue conditions** were frozen before the injection and reference results were read; the dev real count and
  the bulk check were already known. All were met. Results on dev: W3 efficiency 0.32 (t_E 30–300 d), PSPL
  0 / 1,995, dev real flags 0 / 1,995.
- **Limits of the screen (measured):**
  - The colour test removes 39 % of W3 and 48 % of dust dips.
  - Blended W3 events inflate their own RUWE, so an estimated 92–99.6 % would be vetoed by v1. This is a model
    estimate under assumed blend and error priors, not a measured Gaia rate or a strict bound (owner correction).
- **Held-out run (once):**
  - 395,764 exposed sources, 196 final flags.
  - The flags were excluded by rules; no ordinary cause was proven for each flag individually (owner correction).
    The rules were post hoc, and every rule was costed on the dev injections. First failed rule: 124
    single-visit, 8 bright, 29 neighbour, 27 known variables, 5 degenerate fits, 3 with no multi-visit dip.
  - **No candidate.**
  - Vetted efficiency 0.276 [0.253, 0.300].
  - Γ₉₅ < 9.7 × 10⁻⁶ per star per year for photocentre-stable W3 (t_E 30–300 d); 4.6 × 10⁻⁴ under the blended
    prior (a model estimate with the same label as the RUWE estimate).
- **Review fixes before merge:**
  - D2 coded and costed;
  - host rules costed;
  - v1 no longer counted twice;
  - t_E-matched retained fraction;
  - SIMBAD otype match;
  - id-keyed caches.
- **Failed approach:** the global `vari_classifier_result` reference query timed out (HTTP 408); per-HEALPix
  source_id ranges worked. The M31 field has too few dev YSOs, so Orion was used for them (different cadence).
- **Handoff:** X3 G2 waits for DR4, and its design on dev (epoch astrometry, joint colour fit) comes first.

## 2026-10-14: the El Gordo and Sunrise follow-up sources are ordinary
- **Hypothesis before computing:** one of El Gordo `2828`/`1601` or Sunrise `1756`/`1907`/`1578` could be a lensed
  image with an unmet model prediction, or a source no ordinary class explains. Ordinary: spikes, persistence,
  catalogue effects, dusty disks, stars, emission-line galaxies. Plan change if a counter-image is `absent` with
  injection `recovered`, or a source survives every ordinary test.
- New: `scripts/field_followups.py` (DJA matched photometry, spike geometry on the mosaic axes, five-band stamp
  photometry, Caminha+23 counter-images with D-029 forced photometry, RELICS magnifications and counter-images,
  two-epoch proper motion) and unit tests; `results/field_followups/summary.json`.
- **Result** (details: docs/fields/elgordo.md, sunrise.md "Follow-up sources"):
  - El Gordo 2828 is the horizontal diffraction spike of Gaia DR3 4931899405421624704 (G 15.9), on its mosaic
    row 6.0″ away. An artefact.
  - El Gordo 1601 is a real faint source whose SW bands are ~2 mag brighter than its LW bands (an emission-line
    galaxy is a hypothesis). Its eight Caminha+23 counter-images at z 2–6 have no `absent` verdict.
  - Sunrise 1578 is an edge-on dusty disk; 1907 is a dusty clumpy disk (μ ≤ 6, singly imaged).
  - Sunrise 1756 is a point-like source on the sky in 46 / 48 exposures, steady over 164 d, with no detected
    proper motion (≤ 48 mas/yr, 2σ) and a stellar-like SED. As a z ≥ 2 source, 2–3 of the 4 RELICS models at
    each z predict counter-images that forced photometry with injection finds `absent`. So it is read as
    foreground (likely a star). DJA misses it (undetermined; a stripe 0.6″ away is not star 1817's spike).
  - **Null:** no unmet lens-model prediction, no candidate.
- **Failed approach:** the DJA v7.0/v7.5 `eazypy.zout.fits` URLs return 403 (they ship only in tarballs), so the
  lens checks scan z_s ∈ {1, 2, 3, 6} instead of using photo-z.
- **Handoff:** the field follow-up lists of Abell 2744, El Gordo and Sunrise are closed. Next from TASKS
  "Field follow-ups": Sunrise `1869` (spike), the rel_weight plateau, duplicate merged sources.

## 2026-10-14: the five Abell 2744 follow-up sources are ordinary
- **Hypothesis before computing:** one of the five unvetted M1 follow-ups (docs/fields/abell2744.md) could be a
  lensed image no published model explains, or a configuration around an invisible deflector. Ordinary: known
  compact populations (little red dots, brown dwarfs), clumpy dusty galaxies, rejected candidate images, noise.
  Plan change if a source is a lensed image with an unmet model prediction, or `f277w_264` shows images of one SED.
- New: `scripts/a2744_followups.py` (published-image match, Bergamini+23 magnification and counter-images per
  photo-z percentile, `--knots` F200W-peak photometry in seven bands) and unit tests.
- **Result** (details and references in docs/fields/abell2744.md "Follow-up sources"):
  - 5904 and 7987 are catalogued little red dots (NED: z_spec 4.46; Kocevski et al. 2025 sample).
  - 7298 is Furtak+23's candidate image c65.13 of system 65 (z 3.519), but its NIRSpec z_spec is 3.987: excluded.
  - 264 (dusty star-forming galaxy, McKay et al. 2025): of the three F200W peaks, one is the red core
    (F150W/F200W 0.05 ± 0.03 vs 0.36–0.45), and the two blue clumps sit on one side with no counter-image.
  - 4731 is a faint compact galaxy at the noise level.
  - Bergamini+23 (`model_prediction`): four are singly imaged (μ 1.6–6.2). 4731 has μ ≈ 22 near system 700.1 in
    the model-limited infall region; its brightest predicted counter-image (F200W 27.8) has a 27.0 catalogue
    source 0.37″ away and the other three are predicted at 28.6–29.4. **Null:** no unmet prediction, no candidate.
- **Failed approach:** a 0.1″ solver grid over ±244″ did not finish in 15 min; 0.25″ over ±214″ took ~3 min.
- **Handoff:** the M1 Abell 2744 follow-up list is closed. Next field follow-ups in TASKS: El Gordo `2828`/`1601`,
  Sunrise `1756`/`1907`/`1578`. Optional: 4731's counter-images in UNCOVER v2.0.

## 2026-10-14: off-plane potentials in the Abell 370 and SMACS 0723 models: null
- **Hypothesis before computing:** a CANUCS (Abell 370) or Mahler+22 (SMACS 0723) potential with a MUSE z_spec off
  the cluster plane might, on its own plane, break the image fit or predict a robust extra image. Ordinary: real
  foreground/background structures absorbed by a single-plane fit, z_spec of a lensed knot on a member, unrefitted
  parameters. Plan change if Δχ² ≫ 10 % at every plausible σ, or a robust new extra image.
- New: `offplane_potentials.MUSE` entries for Richard+21 `a370.dat` and Caminha+22 `muse.dat`, with an optional
  per-catalogue `frame_offset_arcsec` (SMACS: Mahler+22's frame is 0.34″ from Caminha+22's; measured on 24 members,
  MAD 0.009″); unit test.
- **Result** (`model_prediction`, unrefitted; D-046 addendum d, docs/fields/abell370.md):
  - Abell 370: 36 / 284 off-plane. 23 foreground potentials at z 0.30–0.35 lower χ² 1003.0 → 985.3; 11 background
    at z 0.41–0.47 +2; 273 (a z 2.80 lensed source on a member) −3; 180 (z disputed: MUSE 0.465 vs GLASS 0.38) +12
    to +46. `images` is gated off for this source-plane-fitted model.
  - SMACS 0723: 2 / 149 off-plane: 610 is the BCG potential carrying a lensed source's z 0.94 (misassociated); 489
    is a real z 0.746 background galaxy. χ² 31.18 → 31.33; `images --plane` unchanged (75 images, no class change).
  - **Null.** The D-042 off-plane listing is now done for all five Lenstool models in the repo.
- **Failed approach:** matching SMACS without the frame offset left only 0.31–0.48″ matches near the 0.5″ radius.
- **Handoff:** next lens-model item from TASKS "Supporting"; a multi-plane refit only if a flag comes to depend on
  an off-plane potential.

## 2026-10-14: off-plane potentials in the Abell 2744 and El Gordo models: El Gordo's z 0.63 group, no tension
- **Hypothesis before computing:** a Bergamini+23 or Caminha+23 potential whose galaxy has a MUSE z_spec off the
  cluster plane might, on its own plane, predict a robust extra image or break the image fit. Ordinary: a known
  foreground structure absorbed by the single-plane fit, misassociated redshifts, unrefitted parameters. Plan
  change if Δχ² ≫ 10 at every plausible σ or a robust new extra image appears.
- New: `offplane_potentials.py` reads the authors' MUSE catalogues on CDS (Richard+21 for Abell 2744, Caminha+23
  for El Gordo; quality-flag trust, model frame) when no `--field` is given; unit test.
- **Result** (`model_prediction`, unrefitted; details docs/fields/elgordo.md, abell2744.md; D-046 addendum c):
  - Abell 2744 Bergamini+23: 72 / 180 with z_spec, **0 off-plane**.
  - El Gordo Caminha+23: 188 / 265 with z_spec, 20 off-plane, all at z 0.6305–0.6355: the paper's own
    foreground group of 20 ellipticals (positive control). Moved to z 0.6325: χ² 82.5 → 98.2 at best σ (× 1.10;
    100.3 fitted, 110.5 lensing-equivalent, 127.8 luminosity-rescaled; 312.9 removed). The paper's refitted
    model without the group has χ² 103, so the unrefitted multi-plane cost is smaller than dropping the group.
  - `images --plane`: the existing extras persist; one new system-17 extra at F200W 29.2 (undetectable). **Null.**
- **Handoff:** the D-042 off-plane listing is now done for MACS0416, Abell 2744 and El Gordo. Remaining: Abell 370
  CANUCS (CANUCS DR1 z_spec, `--field abell370`), SMACS 0723 (Caminha+22 MUSE, J/A+A/666/L9). A multi-plane refit
  stays out of scope until a flag depends on an off-plane potential.

## 2026-10-14: MACS0416 CANUCS potentials with off-plane spectroscopic redshifts: no tension
- **Hypothesis before computing:** a CANUCS potential whose galaxy has a z_spec off the cluster plane (D-042 rule)
  might carry an extra image, or the catalogued images might reject its true redshift. Ordinary: compiled z_spec
  belonging to a blended lensed image or neighbour, single-plane fits absorbing a foreground galaxy, unrefitted
  parameters. Plan change if a potential at its z_spec costs Δχ² ≫ 10 at every plausible σ, or predicts a robust
  new extra image.
- New: `scripts/offplane_potentials.py` (potential × CANUCS DR1 `Z_SPEC` within 0.5″; off-plane at |Δz|/(1+z_cl) >
  0.02; photo-z agreement |Z_ML − z_spec|/(1+z_spec) ≤ 0.15; all ASSUMPTIONs) and a unit test.
- **Result** (`validate`/`images --plane`, other parameters **not refitted**, so Δχ² is an upper bound; 303 images,
  single plane χ² 330.81; details docs/fields/macs0416.md):
  - 137 / 222 potentials have a z_spec; 12 are off-plane. 3 of them (4677 z 0.94, 8785 z 2.09, 3719 z 2.54 = MUSE
    system 45 image) disagree with their photo-z (0.31–0.39): misassociated, kept at the cluster.
  - 7 near-cluster interlopers (Δz/(1+z) 0.04–0.09, σ 40–68 km/s): χ² 330.98 (+0.17).
  - **O5** (σ 136 km/s, z_spec 0.114 Shipley+18, Z_ML 0.071; 66″ south-west, lenses D16 and D17 directly): χ² 404
    (fitted σ), 370 (150 km/s, best of 67–200), 443 (123, lensing-equivalent), 1255 (67, luminosity-rescaled).
    The Δχ² ≈ +39 at 150 km/s is spread over D16/D17 (beside O5) and D14/D20/D62 (multi-plane deflection of
    the rays). Only a refit can say how much survives; a ~12 % rise unrefitted is no tension.
  - `images --plane O5=0.1137[:150]` (F277W catalogue, no forced photometry): predicted extras change only at
    folds (|μ| 3–49) in D20, D25, D77, D115 within ≈1″ of catalogue sources; no robust new extra image. No
    existing MACS0416 flag (systems 27, 45, 51, 55) depends on O5.
  - **Null.** The 8757 explanation of system 51 (D-046 addendum) stays the only off-plane potential that matters.
- **Handoff:** next lens-model item: the same listing for Abell 2744 (UNCOVER v2.0 members are photometric; use
  UNCOVER/MUSE z_spec) and El Gordo (Caminha+23); a local refit (O5 σ, r_cut and the nearest halo) if a field's
  off-plane potential carries a flagged image.

## 2026-10-14: `--plane NAME=Z[:SIGMA]` for `lens_consistency.py validate/images`; MACS0416 system 51 check
- **Hypothesis before computing:** the D-046 explanation of MACS0416 system 51's missing fourth image (CANUCS
  potential 8757 is a z_spec 0.268 foreground galaxy; at its own redshift with σ ≤ 60 km/s the fourth image goes)
  would fail if moving 8757 broke the fit to the CANUCS catalogued images. Plan change if Δχ² ≫ 10 or a nearby
  system's images move by ≫ σ_pos.
- New: `--plane` (D-046 addendum 2026-10-14): `split_planes` on the CLI, provenance under `multi_plane`, separate
  output directory, no single-plane map comparisons for a multi-plane model. Unit tests for parsing, the move and
  the output directory.
- **Result (`model_prediction`, other parameters not refitted):** single plane χ² 330.81 over 303 images (Lenstool
  344.30). 8757 at z 0.268: χ² 330.55 (fitted σ), 332.71 (70 km/s), 336.44 (60 km/s). CANUCS D52a–c, 1.3″ from
  8757, absorb most of it (first images +0.28–0.45″ each at 60 km/s). **No tension**: the foreground explanation of the
  system-51 fourth image stands.
- **Handoff:** `images --plane` is wired but only exercised through unit tests (no field run yet). Next lens-model
  item: other model potentials with spectroscopic redshifts away from the cluster (D-042 rule) across the CANUCS
  and Abell 2744 models, then `images --plane` for any that predicts an extra image; or the next field's second
  model (Sharon v4cor, MACS1149).

## 2026-10-14: Abell 2744 both-model extra images get sibling reference fluxes: none unmet
- **Hypothesis before computing:** an extra image that Bergamini+23 and UNCOVER v2.0 both predict, left
  `no_reference` by the D-034 |μ| ≤ 50 cap and gates, would become a both-model unmet prediction if its siblings
  predict it at ≥ 10σ and nothing is there. Ordinary: fold-pair μ near a critical curve (prediction ∝ 1/μ_sib),
  resolved or contaminated references, a target on another knot's image.
- New: `scripts/a2744_xmodel_refs.py` (smacs_ref_fluxes approach on the tracked cross-model tables; S3 byte-range
  F150W/F277W/F444W stamps with the 1″ halo filter; no lens maps). Targets are the `both_loose` `no_reference`
  rows. Each sibling's peak flux / |μ_sib| × |μ_target|, and the fold pair's summed flux / summed |μ| (`pred_snr_pair`).
  `forced_class` only when every pair sibling passes the D-034 gates; otherwise `no_reference`, with the
  all-sibling verdict kept as `ungated_class` (a diagnostic). Most siblings fail the gates (resolved knots), so the
  verdicts below are ungated unless stated.
- **Result [derived; positions and μ model_prediction]:**
  - 3.2: on catalogued 3.1c (0.55″ / 0.75″); 5–8× brighter than predicted (`confused`): the galaxy's third image, seen.
  - 26.2: `recovered` in both models (9–19σ, flux 1.6–2.5× the pair prediction), 0.37″ from 26.1c.
  - 33.1 third, 62.1: predicted at only 0.1–0.7σ in every band and model; the pair's |μ| (45–216) would have to be
    overestimated 15–84× to reach 10σ (33.1 F277W/F444W: `undetectable` also with gated references). Not testable.
  - 4.2c: `absent` in both only ungated (pair 80–206σ, ratio 0.06–0.27); every sibling fails the gates (resolved knots);
    the injection test and the vetted verdict (docs/candidates/abell2744-family4-c.md) stand.
  - Cutouts viewed (all targets, three bands). **Null: no new flag.**
- `/code-review` fixes: the system's widened search radius (the stored one is NaN on `no_reference` rows), gated
  classes, `off_image`, the 1.5″ knot-match threshold applied, siblings a model leaves unmatched recorded (UNCOVER
  3.2a, 26.2a: its pair sum is then one image), sibling photometry once per system and band.
- **Handoff:** Abell 2744 counter-images are exhausted with two models. Next lens-model item: `--plane` for
  `images/validate`, or the next field's second model.

## 2026-10-14: D-041 cross-model rule on every Abell 2744 forced-photometry row: no image unmet in both models
- **Hypothesis before computing:** an extra image that both Bergamini+23 and UNCOVER v2.0 predict at ≥ 10σ, with
  nothing there, would be a lens-model residual that no single model's systematics explain. Ordinary: one-model
  predictions (D-041), fold pairs straddling a misplaced critical curve, member-buried images, fitted redshifts.
- New: `a2744_uncover.py --crossmodel --catalog --forced-image`. UNCOVER's extra images are force-photometered under
  the same D-034 rules and 1″ halo filter as Bergamini's (`predict_counter_images` from the WLS source). Each
  model's extras are matched to the other's extras within 1.5″ / 3.0″ (ASSUMPTIONs), and to its images of catalogued
  ones (an extra within 3″ of those is that image, misplaced).
- **Result (derived; positions and μ model_prediction):**
  - Extras: Bergamini 33 (12 / 15 also predicted by UNCOVER at 1.5″ / 3″); UNCOVER 45 (14 / 17).
  - Bergamini's forced classes reproduce the recorded ones (recovered 6, confused 2, absent 2).
  - **Unmet:** 4 `absent`, 0 `ambiguous`.
    - Bergamini 700.1 ×2: model-dependent (UNCOVER's nearest images are 3.6″ and 12.7″ away).
    - UNCOVER 3.1 (μ −59.5) and 34.1 (μ 28): fold pairs UNCOVER merges into one image. Bergamini predicts the
      partner 2.0″ / 2.7″ away, on the observed arc and on the recovered 34.1 image.
  - Cutouts viewed. Nothing is unmet in both models. Null; details in `docs/fields/abell2744.md`.
- `/code-review` fixes: verdicts now use what the other model predicts there (the first version labelled UNCOVER
  3.1 and 34.1 "both models (loose tier)", contradicting this entry); matching only against the other model's
  extras; NaN-free JSON; the Bergamini input must carry the same halo filter.
- **Failed approach:** the first UNCOVER map download was truncated (sha256 mismatch on alpha_y); a retry passed.
  The sha pin caught it.
- **Handoff:** five extra images are predicted by both models but untestable (`no_reference`): 3.2, 4.2c (vetted),
  26.2, 33.1 third and 62.1. Next: sibling reference fluxes for them without the |μ| cap
  (`smacs_ref_fluxes.py` approach). Other lens-model item: `--plane` for `images/validate`.

## 2026-10-14: UNCOVER v2.0 passes as the second Abell 2744 model; it also predicts 4.2c, and the vetted verdict stands
- **Route:** the UNCOVER DR4 lens maps (v2.0, Furtak & Zitrin, 2024-08-07) from Google Drive
  (`drive.usercontent.google.com`, sha256-pinned in `scripts/a2744_uncover.py`; deflection x/y 75 + 71 MB gz, 4561² at
  0.1″/pix, deleted after use) and UNCOVER's own image table (186 rows). The claim started as `bayes.dat` search
  radii and was redirected: D-045 already measured the chain spread of the flagged images (0.2–0.4″).
- **Validation gate (D-035 rule, ≤ 1.5 × the quoted 0.60″; ASSUMPTION): passes** with the magnification-weighted
  least-squares source per family (`wls_source`): own list 181 / 181 traced images re-imaged (63 families), rms **0.84″**,
  median 0.60″, p90 1.21″, max 2.31″, no family short of images; 28 images share their nearest predicted image with a
  sibling (knot or fold pairs; their offsets are optimistic). Bergamini+23's list through the same maps: rms 1.00″.
- **Failed approaches** (numbers from a first parse that split the 11 one-decimal-id systems, e.g. 83.1–83.3,
  into single images; fixed after `/code-review`): the mean back-traced source (the `imageplane_residuals` default) gives rms 4.8″: it falls
  outside the caustic for fold pairs, so 34.1 and 80.1 come back as single images 22–32″ away. The best single
  image's source gives 1.01″. Solver grid 0.1″ instead of 0.25″ changes nothing (≤ 1e-6″). The source definition
  was chosen after the mean failed (post hoc); WLS is the standard first-order image-plane χ² source.
- **4.2c, D-041 second-model test [model_prediction; observed photometry]:** UNCOVER also predicts 4.2c, μ 8.83,
  0.93″ from Bergamini's position. High-pass (1″) peak photometry within 1″ of it: F150W/F277W/F444W flux
  0.33/0.20/0.24 × the μ-scaled 4.2b expectation, at the west end of an arc-like feature 0.43–0.52″ E, and 0.32 mag
  bluer in F150W/F444W than 4.2b (cutouts viewed). Injections of 4.2b's knot at the prediction: recovered at 1× in
  all bands and at 0.5× in F277W/F444W. So both models predict an image not seen at ≥ 0.5× its flux; it is not
  model-dependent in the D-041 sense. The vetted verdict (docs/candidates/abell2744-family4-c.md: μ and position
  systematics next to member 34423, shared by any scaling-relation model) stands: UNCOVER, like Bergamini, puts the
  knots' c images 2.3″ apart against 0.45–0.49″ in a and b. Not a candidate.
- **Handoff:** UNCOVER v2.0 is usable as Abell 2744's second model (`a2744_uncover.py`). Next: the full D-041
  cross-model rule on every Bergamini forced-photometry row (37 / 63 UNCOVER families and 32 / 50 Bergamini families get extra predicted images, mostly
  third images of catalogued doubles or central demagnified images). Other lens-model item: `--plane` for
  `images/validate`.

## 2026-10-14: S0 screen picks X3 (W3 in unselected Gaia epoch photometry); X3 G0 passes on dev; Gaia DataLink fix
- **S0-2026-10-14** (`docs/state/units/S0-2026-10-14.md`; owner request to return to observational searches).
  - **A, pulsar-timing Shapiro sign test: not qualified.** A negative-mass lens would advance pulses
    (Δt = −(ε/c) ln b), so the sign of a timing bump is a real discriminator. But a NANOGrav-like array expects
    ≤ 0.08 events even for an all-dark-matter population (`scripts/s0_pta_shapiro.py`).
    - NANOGrav 15-yr searched positive amplitudes only, and not the dynamic Shapiro channel.
    - The densities a PTA could reach are already excluded by microlensing.
  - **B, FRB lensing by Ellis or negative-mass lenses: not qualified.** A single echo (Δt, R) cannot separate
    exotic from ordinary lenses in geometric optics (1302.7170).
  - **C qualifies as X3.** Gaia's Andromeda survey (GAPS) publishes G/BP/RP epoch photometry for all 1,257,319
    sources around M31 with no variability selection [observed, TAP]. DR4 is scheduled for 2 Dec 2026.
- **X3 G0** (`docs/state/units/X3.md`, `scripts/x3_gaps.py`, `results/x3/`). The dev split and the gates were
  frozen before any data.
  - **Screen v0 failed the false-alarm gate.** On 998 real dev light curves, 2.7 % flagged. 24 of 27 were
    blend-type astrometry (no 5-parameter solution, RUWE > 1.4, multi-peak) and 3 were known ECL/RS variables.
  - **Post-hoc v1 adds an astrometric-quality veto**, not the variability flag. It passed on a fresh dev sample
    of 1,000:
    - W3 efficiency **0.70** at t_E = 30–300 d (0.42 at 10 d);
    - real flags **0.1 %**;
    - PSPL→W3: 0;
    - vetoed: 7.5 %.
  - Simulated injections and dev data only. **No candidate, no held-out data touched.**
- **Fix.** The Gaia DataLink service now answers `DATA_STRUCTURE=INDIVIDUAL` with HTTP 500, which broke D-061's
  fetching. `gaia_mulens` now uses `DATAMODEL_STANDARD` (same CSV columns).
  - The manifest URIs in `w3_gaia.py` are updated.
  - The stored manifest updates on its next re-run.
- **Failed approaches:**
  - A single sync TAP dev list silently truncated at 50,000 rows in storage order.
  - The `random_index` thinning and the async jobs time out: anonymous jobs are capped at 60 s.
  - Fix: query per level-5 HEALPix `source_id` range.
- **Handoff.**
  - X3 next is G1: periodicity and achromaticity vetoes frozen on dev, then the single held-out GAPS screen. That
    screen is about 0.96 M sources, so it needs the bulk epoch-photometry files, not DataLink.
  - X3 used about 1.5 / 16 h.
## 2026-10-14: Sunrise counter-images in the four RELICS models: null (D-033 addendum 4)
- **Tool:** `scripts/sunrise_counter.py` (byte-range deflection blocks → `MapLensModel` → `find_images`, D-029 forced
  photometry on F200W with an injection check, D-041 cross-model rule); `results/sunrise/counter_images.json`.
- **Known cases:** system 2 re-predicted by all four models (rms 0.16–0.69″); system 1 only partly (1–5 of each knot's
  images). Leave-one-out control through the same chain: 16/20 `recovered`, 3 `confused`, 1 `undetectable`, 0 `absent`.
- **Result:** 0 flags. Glafic's `absent` arc-end images of 1.1 and 1.2 (|μ| 39, 79; predicted 16σ, 25σ; injections
  recovered) are predicted by 1–2 of 4 models and are its displaced 1.1c / 1.2c (5.1″, 3.3″; cutouts empty, arc ~2″
  away). The arc's counter-image across the cluster is
  predicted at S/N ≤ 1.7 in every model, at positions up to ~19″ apart. System 2 counter-images: `undetectable` or
  `confused`. Details: docs/fields/sunrise.md.
- **Handoff:** the Sunrise counter-image line is closed until a JWST-era model fits every knot. Remaining lens-model
  items: `--plane` for `images/validate`; `bayes.dat` search radii; Abell 2744 UNCOVER cross-check.

## 2026-10-14: X2 S6a writeup corrections (documents only; no computation re-run)
- **`X2_s6a_summary.md`, "Who did what".** Updated from the owner's cross-conversation record. It replaces the
  earlier "no recorded GPT output":
  - GPT read the paper, the code and the results. It helped with scope and verification design, and flagged three
    issues: min vs last step, the merger-grid differences and NaN.
  - The owner relayed these to Claude.
  - GPT did not re-derive the equations or re-run the numerics.
  - Still no domain-expert review.
- **`X2_s6a_repro.md` §7.**
  - The full rotation range, other sectors and time-domain evolution are now listed as possible strengthening,
    not as presumed submission requirements.
  - The claim stays limited to the two verified points. Sufficiency is for experts and editors to judge.
  - The Comment assessment is marked provisional, not an exclusion.
- **Literature-search scope** is now stated wherever it is summarised: 47 citers screened by title, relevant
  abstracts and some full texts checked. The search itself was not re-done.
## 2026-10-14: PSF-commuting parity fit makes the acceptance test worse (76 %); the PSF does not explain the flags; tool paused
- **Hypothesis before computing:** the 3 persistent Abell 2744 parity flags (1.1b, 7b, 600.3b; previous entry) come
  from the unlensed PSF, which the free affine map distorts and mirrors in A but not in B. If a statistic exact for
  an affine map under a PSF (P ⊗ T(A) = K ⊗ B, K(d) ∝ P(M d)) clears them and the acceptance reaches ≥ 95 %
  (ASSUMPTION), the tool can run on other fields; if the flags persist, the PSF route is falsified.
- New in `scripts/parity_test.py` (default; `--no-psf` keeps the plain statistic): `empirical_psf` (median stack of
  Gaia DR3 stars on the UNCOVER F200W mosaic, recentred, local pedestal subtracted, peak-rule rejection; cached in
  `results/parity/psf-jw02561-o001_t003_nircam_clear-f200w_i2d.json`; mirror asymmetry 8–15 % of the flux),
  `PsfPair` (the PSF-commuting statistic), `refine_psf` / `compare_psf` (refined from the plain optima, the
  predicted map and reflection starts of both), PSF-consistent synthetic pairs (A_syn = P ⊗ S, B_syn = P ⊗ T(S),
  S = smoothed A), and the stability rule (`unstable` unless 16- and 24-angle start densities agree). Test
  `test_psf_commuting_statistic`: on a compact source through a toy asymmetric PSF, χ² at the true map is 1147 for
  1185 pixels (plain statistic 34 483); handedness recovered both ways; a wrong prediction is flagged.
- **Result (derived; D-032 addendum; `results/parity/abell2744-bergamini23-psf.json`, ~20 min on 4 cores): worse.**
  First run 51 / 68 = 75 %. `/code-review` then found three defects (B's mask not applied to T(A) before its
  convolution, no PSF pedestal subtraction, a cache keyed on the image only); fixed and rerun: 27 `consistent`,
  13 `untestable`, 10 `parity_residual`, 6 `unstable`; acceptance (consistent + untestable + unresolved)
  52 / 68 = 76 % (plain: 87 %). 1.1b and 7b stay flagged and 600.3b becomes `unstable`, so the unlensed PSF does
  not explain them; 8 new flags (2.1a, 2.1b, 2.4d, 2.5c, 2.6d, 2.7c, 24b, 600.5b). Not candidates; no parity
  conclusion. Known remaining limit: K = P(M d) is truncated at 0.6″, exact only when M's smaller singular value
  ≥ 0.83.
- **Looked at the contact sheet** (1.1b, 2.1a, 2.4d, 7b, 2.3b): 2.4d is a long knotty arc with striped residuals in
  both families (the map is not affine over the 0.6″ disc); 7b keeps a core residual in the predicted family; 2.1a
  is a faint diffuse image beside an arc. |Δχ²| grew ×4–8 on every pair: convolving both sides correlates the noise,
  which the per-pixel χ² ignores, so the fixed DCHI2_MIN = 100 is effectively lower (ASSUMPTION: the main cause of
  the new flags). A goodness-of-fit gate (min χ²/n ≤ 2, applied afterwards to the stored tables) removes only 2 of
  first run's 12 flags and none of the plain run's 3. VizieR returned empty results for the Gaia cone during the
  rerun, so the cached Gaia rows of the first run were reused (`empirical_psf(stars=...)`).
- **Failed approach:** PSF commutation as the fix for the parity flags. **Next:** the tool is paused (three acceptance
  failures). Reopen only with a non-affine forward model (source-plane reconstruction through the published
  deflection field) or a Δχ² threshold calibrated for correlated noise on PSF-consistent synthetics.

## 2026-10-14: halo-subtracted flux ratios on MACS0416 (CANUCS model): five systems testable, no anomaly
- **Hypothesis before running:** a fourth cluster extends the D-032 flux-ratio line; no compact image deviates by
  > 0.75 mag (both routes) from the `macs0416-canucs` μ ratio, and `fluxratios --halo-phot` finds no 3σ tension.
  A flag would go to `/vet-candidate`.
- Unchanged code: `halo_phot.py` on all 303 images (111 systems; F150W + F444W, ±1 mag injections; 18 min on 4 cores,
  dominated by serial S3 stamp reads), then `fluxratios --halo-phot` F444W, both routes
  (`results/halo_phot/macs0416/`, `docs/fields/macs0416.md`).
- **Result (derived): null.** 5 systems testable (D4, D13, D21, D98, C3; F444W 11 images, F150W 7), max |r| 0.35 mag;
  `fluxratios` 14 / 11 images, σ_sys 0.25 / 0.26 mag, 0 `flux_tension`, 0 colour outliers. Injections (simulated):
  1 / 2 mag deficits flagged in 50 / 29 % (medfilt) and 36 / 36 % (annulus). Cutouts looked at: compact sources.
- **Limitation:** no bayes.dat for this model (no μ error per image); the q ≥ 0.80 gate uses the three-field star
  calibration. ~96 % of images fail the compactness gates, as in the other fields.
- **Next:** the halo-flux line is now null in four clusters; MACS1149 needs a Lenstool par (CATS is map-only for
  `fluxratios`). For arcs, a surface-brightness-conserving test (D-032) is the remaining flux tool.
## 2026-10-14: parity acceptance test fails (87 % vs 95 %); fits not converged, PSF suspected
- **Hypothesis before computing:** the 6 Abell 2744 parity flags (previous entry) come from neighbour light and
  point-like sources; with a segmentation mask and a resolution gate, ≥ 95 % of catalogued non-near-critical pairs
  (ASSUMPTION) are `consistent` or `untestable`. If not, the test is not used on any field.
- New in `scripts/parity_test.py`: `segment` (own vs neighbour light per stamp), `size_ratio` and the `unresolved`
  class, `mirror_starts` (72 reflection axes on the other family's best map), denser default starts, a process pool;
  `--no-mask` keeps the first version. Test: `test_segment_separates_neighbour_and_size_ratio`.
- **Result (derived; D-032 addendum): acceptance failed, 59 / 68 = 87 %.** 56 fitted pairs: 27 `consistent`,
  20 `untestable`, 6 `undetermined`, 3 `parity_residual` (1.1b, 7b, 600.3b); QSO1 and 42.1 now `unresolved`
  (`results/parity/abell2744-bergamini23.json`). Not candidates; no parity conclusion.
- **Failed approaches:** (1) the original cross-seed scanned the mirror axis in 15° steps; on sharp cores this left
  the predicted family Δχ² ~ 10³ worse (dipole residual at the core on the contact sheet). Reflection-axis starts
  rescued 2.2c, but (2) classes still depend on the start set: 600.4a went from Δχ² +32 030 to −52 264 to +3 329,
  2.5d from −111 to +183. (3) A toy asymmetric PSF (lobe + spike) reduced synthetic mirror-pair power but flipped no
  pair, so it does not yet explain the 3 persistent flags. All 3 are predicted-mirror pairs with bright compact cores.
- **Next:** a PSF-commuting fit, P ⊗ T(A) vs T(P) ⊗ B with an empirical F200W PSF stacked from mosaic stars (exact
  for affine T), plus a stability rule (class only when Δχ² keeps its sign across two start densities); then rerun
  this acceptance test. No field run before it passes.
## 2026-10-14: observational parity test built; validated on synthetics, fails on known Abell 2744 systems
- **Hypothesis before computing:** the relative parity of two images of one source, sign(μ_A μ_B), is visible as
  mirror vs non-mirror morphology; a resolved pair preferring the non-predicted handedness, far from critical curves,
  would be a lens-model residual. Ordinary: symmetric or unresolved sources, ICL/member light, PSF, non-affine
  structure, near-critical images (model-dependent parity). Plan: `docs/plans/parity-test.md`.
- New: `scripts/parity_test.py` (free affine fit of B by A in both handedness families; cross-seeded refits;
  per-pair power from synthetics drawn from a smoothed A; 8 threaded S3 byte-range readers) and
  `tests/test_parity_test.py` (handedness recovered both ways and flagged when the model is mirrored; symmetric
  source `untestable`).
- **Result (derived; D-032 addendum): the tool is not validated on real data.** Abell 2744 Bergamini+23, UNCOVER
  F200W, 1″ halo filter: 116 pairs, 31 `consistent`, 6 `parity_residual`, 4 `undetermined`, 27 `untestable`,
  37 `near_critical`, 6 `off_image`, 5 `faint` (`results/parity/abell2744-bergamini23.json`). The 6 flags include the point-source
  quasar A2744-QSO1 (53a/b) and system 1: tool failures, not residuals; not candidates; no parity conclusion.
- **Failed approaches:** (1) synthetics drawn from A itself share A's noise pattern and gave symmetric sources Δχ²
  ≈ ±100–160 of fake power; fixed by drawing from A smoothed by 2 px. (2) a single optimisation per family stalled
  in local minima (a symmetric source gave −30 in the wrong direction); fixed by grid starts plus cross-seeding.
  (3) a template chosen by peak S/N without halo subtraction picks images on the BCG halo (1.1b, 2.7d: looked at the
  cutouts); 6 of 15 decided pairs flagged. (4) 2.5″ stamps read row by row from S3 took minutes per image; 1.6″
  stamps and 8 readers take ~1 s.
- **Next:** before any field run counts, an acceptance test on catalogued non-near-critical pairs (≥ 95 %
  `consistent` or `untestable`), with member + ICL models subtracted (`member_sub.py`-type) and a fit mask from the
  source's own segmentation; then El Gordo, MACS0416/MACS1149, SMACS.
## 2026-10-14: member-galaxy subtraction for member-buried counter-image rows: one testable row, already explained
- **Hypothesis before computing:** the `confused` rows the median filter could not clear (D-029 addendum, the halo-filter
  entry) become decidable once the bright neighbours are modelled; an `absent` among them without a recorded
  explanation would be a lens-model residual. Ordinary: model position/topology errors near critical curves,
  galaxy-scale caustics, member-model residuals, uncatalogued light.
- New: `scripts/member_sub.py` (Sérsic per catalogued neighbour brighter than the prediction, search disc masked
  except the cores, empirical ring noise, injections, control discs rotated about the neighbour) and
  `tests/test_member_sub.py` (synthetic member + image: recovered at ratio 1.03, empty position `absent`, blend,
  faint neighbour). Runs: `images --forced-image <F277W i2d, S3>` (no halo filter) then
  `member_sub.py --table <images_predicted.ecsv> --catalog <F200W cat> --forced-image <F277W i2d> --classes
  confused,recovered,absent` for `macs1149-cats`, `macs0416-cats`, `abell2744-bergamini23` (catalogue sha256 `9953c869…`;
  no photo-z: the forced classes do not use it). Outputs: `results/member_sub/*.json`.
- **Result (derived; D-029 addendum): no new unexplained `absent`.** Of 31 rows, 1 testable (MACS1149 system 2,
  `absent`, 0.30 × prediction vs 0.32 × in the controls; explained by the CATS/Sharon topology disagreement; looked
  at the residual with the prediction injected), the rest `untestable` (control residuals 0.6–660 × the prediction),
  `blend` or `no_member`. MACS1149 21's forced `recovered` sits on a member: doubtful.
- **Failed approach:** initialising Sérsic amplitude with the peak pixel (Sersic2D's amplitude is I(r_eff), ~100×
  lower for n = 2.5) left 56× residuals on a synthetic member; fixed. First version masked only up to 0.3″ short of
  the core (0.95″ of a 2.25″ search disc), and selected neighbours within 2.5″ only; both widened to the search disc.
- **Next:** none on these rows unless a PSF-convolved member model is built for another reason (D-029 addendum);
  other Supporting 1 items (`--plane` option, orphan-pair injections).
## 2026-10-14: X2 S6a writeup: research summary, reproduction package and prior-work check (no new physics)
- **Summary** (`docs/state/units/X2_s6a_summary.md`). It is limited to the two fully verified points, J/A = 0.121
  and 0.142. Published results, published conjectures and what this work adds are kept apart. Contributors are
  listed: the owner, Claude, no recorded GPT output, and no human expert yet.
- **Reproduction package** (`X2_s6a_repro.md`):
  - equations (V₁₀ corrected), parameters, methods, criteria, a results table and run commands;
  - venue assessment: a Comment on 1309.2448 is poorly suited; a short article is possible only after a wider
    J/A range, odd parity and an expert check.
- **Prior-work check** (`X2_s6a_prior_work.md`).
  - Scope: all 47 INSPIRE citers of 1309.2448, author queries, arXiv and Crossref.
  - No prior computation of the post-merger pair was found. 2510.11406 conjectures it.
  - No erratum or typo note for V₁₀ was found.
  - "First" is not used.
- **Audits:**
  - `Shooter.root` returned the minimum step, not the last, while the docs said "last". The full step record was
    added and the shooting re-run (the static gate was recomputed whole). Every point reached 1e-9 (last = minimum), the roots are bit-identical,
    and no status changed.
  - At the merger, the eigenvalues at the bracket ends differ between grids (pair ±0.014i against ±0.079i), as
    expected near an exceptional point. J_EP moves by 4e-6 in J/A. The representative points are unaffected.
  - NaN is replaced by null, and the results are now strict JSON.
- **Handoff.** X2 is at about 13.9 / 16 h. The next step, a human expert review, is the owner's decision. Agents
  will not submit anything or contact authors.

## 2026-10-14: X2 S6a: in 5D equal-J rotating Ellis wormholes the two unstable modes continue past their merger as an oscillating growing pair
- **Equations re-derived** (sympy, 5D Ricci of 1309.2448 Eq. (pertlineel)).
  - The background equations and R_ll are reproduced exactly.
  - The gauge H₁ = H₃ − H₂ with H_φ = 0 is legal for complex Ω, via the δΦ = 0 gauge and the scalar equation.
  - The G system matches the printed one except V₁₀. The re-derived equations reproduce the published static
    eigenvalue (−21.80); the printed V₁₀ gives −146. This supports a typesetting error, but does not establish
    what the authors' code did.
  - The printed H_ω′ (Eq. hop) is 2× the derived one; it does not enter the G system.
- **Gates passed:**
  - background: constraint ≤ 3.4e-7, Smarr ≈ 2e-7, digitised Fig. 1 within its read-off precision (≤ 0.3 % relative);
  - units: 4πG = 1, from the extremal Myers–Perry point;
  - static mode −21.801758 (dense and shooting);
  - merger at J/A ∈ [0.100622, 0.100633], against 0.10063.
- **Result (even parity, paper's ansatz).** Past the merger the modes form a complex-conjugate pair, i.e. an
  oscillating growing mode.
  - **Verified** at J/A = 0.121 and 0.142, with all six frozen checks passed:
    - grid, box and outer radius;
    - complex eigenpair residual;
    - two un-reduced constraint equations converging at second order;
    - independent Evans shooting within ≤ 1e-7.
  - Growth is about 2.3 A^{−1/3}, half the static rate.
  - J/A = 0.214 is a **candidate**: the shooting-radius check gives 4e-6 against a limit of 1e-6.
  - Exploratory tracking reached 0.40.
  - Odd parity was screened only (no recurring unstable eigenvalue in 0.3 < |z| < 60); the near-extremal limit is
    unresolved.
- **Post-hoc method changes** (spectrum filter, shooting radius and stop rule, thresholds) are recorded with their
  before/after values. They were frozen before the verification run, not set in advance.
- **Failed approaches:**
  - a two-box filter at the same grid step lets grid modes through;
  - shooting from l ≈ 200 loses the determinant to cancellation;
  - `pkill -f` with the script name in the same shell killed the shell (again).
- **Handoff:** X2 at about 13.1 / 16 h, paused for the owner. No 4D, NED + SV or communication conclusion.
## 2026-10-14: halo-filtered counter-images in Abell 2744, MACS1149 and MACS0416: no new absent image
- **Hypothesis before computing:** as for SMACS system 17, rows that earlier `images` runs left `confused` or
  marginal on BCG/ICL light may turn `absent` (a ≥ 10σ prediction unmet) once the halo is median-filtered.
  Ordinary: member light the filter cannot remove, model copies and galaxy-scale caustics, fitted redshifts.
- Runs (`lens_consistency.py images --forced-image <F277W i2d, S3> [--halo-filter-arcsec 1.0 | 0.6]`; Abell 2744 with
  the D-029 catalogue and DJA photo-z, sha256 as `docs/fields/abell2744.md`; MACS1149/0416 with the F200W pipeline
  catalogues, sha256 `7f964bf8…` / `00cb6e18…`, no photo-z, which the forced classes do not use). Unfiltered runs
  reproduce the recorded classes (MACS1149 2/2/1, MACS0416 3/13/2/3; Abell 2744 3/3/2 with undetectable 4 vs 3, as the
  solver now predicts 178 images, not 176).
- **Result (derived): no new `absent` in any field.** Forced classes, unfiltered → 1.0″: Abell 2744 recovered 3 → 6,
  confused 3 → 2, absent 2 → 2; MACS1149 recovered 2 → 2, confused 2 → 4, absent 1 → 1; MACS0416 recovered 3 → 3,
  confused 13 → 11, absent 2 → 2. The `absent` rows are the explained ones (700.1 ×2, MACS1149 16, MACS0416 27 ×2).
- Looked at raw and 1.0″-filtered 5″ cutouts of the 16 `confused` rows with predicted S/N ≥ 10: member cores
  survive a 0.6–1.0″ filter (neighbour 4–900× the prediction). At the exact positions the filtered S/N is below the
  prediction in 14 of 16, but all have recorded ordinary explanations, and next to bright cores the annulus is biased
  (down to −8σ). **Not candidates.** Median filtering fixes smooth halos (SMACS 17), not member-buried images.
- Fix: the filter floor `3 × FORCED_R_AP` was 0.6000000000000001 and refused `--halo-filter-arcsec 0.6` (test added).
- **Next:** member subtraction (isophote/Sérsic models) in `forced_check` for member-buried rows; otherwise the
  other Supporting 1 items (`--plane` option, orphan-pair injections).

## 2026-10-14: SMACS systems 11, 16, 26: no reference flux makes their counter-images testable
- **Hypothesis before computing:** D-029 left systems 11, 16 and 26 `no_reference` (catalogued images at |μ| > 50
  or S/N < 5). Dropping the |μ| cap, a catalogued sibling may still predict an uncatalogued image at ≥ 10σ; if
  nothing is there in F200W and F444W under more than one model, that is a lens-model residual. Ordinary: μ of
  merging pairs near a critical curve is ill-determined, fitted redshifts, resolved or neighbour-contaminated
  references, model dependence.
- New: `scripts/smacs_ref_fluxes.py` (ICLv2 plus the RELICS Glafic v2 and Zitrin LTM v2 maps of
  `smacs_s17_vet.py`, each system at its ICLv2-fitted z: 1.65, 1.10, 4.58), F200W and F444W by S3 byte range; per
  predicted image the S/N each sibling predicts (all, and those passing the D-034 gates except the |μ| cap), the
  μ-error factor needed for 10σ, and the best forced S/N within 1″.
- **Result (`results/smacs_ref/ref_fluxes.json`; model_prediction vs derived): no testable image, so no `absent`.**
  - System 11: both catalogued images are undetected (S/N ≤ 3.7 at the peak, ≤ 2.7 at the position, both bands); the
    counter-image (μ 2.3–4.2 in the three models) is predicted at ≤ 1σ. Untestable at this depth.
  - System 16: the catalogued pair is one merging knot (μ 110–340 in ICLv2/Glafic); its counter-image is predicted at
    ≤ 0.6σ (a 17–28× μ error would be needed for 10σ). 16.1 and 16.2 share one 0.4″ peak, so they are one reference.
    Zitrin (pair μ 10–13) predicts a third image 2.5″ from the pair at 18σ from a gated reference: the 1″ search
    finds 41σ (×2.4, `recovered`) on the edge of a bright arc (looked at: the arc runs ~2″ N of the prediction, so
    the identification is uncertain); its μ 1.9 image is predicted at 3.9σ.
  - System 26: only ICLv2 predicts counter-images; Glafic and Zitrin give one image at the pair (μ 35 / 5.3; a
    merging pair the 0.25″ solver grid does not split) and no distant counter-image. ICLv2's
    μ 26.6 image is predicted at 10.3σ (F200W) / 10.7σ (F444W) only from 26.2, whose reference fails the gates: its
    0.4″ peak is 2.3–3.2× the flux at the catalogued spot (looked at: the wing of a bright compact neighbour
    1–2″ away; concentration 0.29–0.33). From 26.1 (diffuse, concentration 0.48–0.53) it is 3.3σ / 2.2σ, and the
    sky there shows 4.5σ / 2.9σ within 1″ (as D-029's 4.6σ scratch run). Its μ ≤ 5.8 images: ≤ 2.3σ.
- **Ordinary: the counter-images of these merging, high-μ pairs are 6–60× fainter than the pairs, below the
  forced-photometry depth in every model, except Zitrin's system 16 third image, which is recovered. The one other
  ≥ 10σ prediction (26, ICLv2) rests on a neighbour-contaminated reference and a single model. No `absent`; not
  candidates.** This closes the D-029 `no_reference` systems at the current depth.
- Review fixes (`/code-review`): wording for the recovered Zitrin image and the one-image RELICS pairs; NaN/zero μ
  and non-finite photometry guards; 4-decimal fluxes in the JSON. Not changed (recorded): the D-034 gates are
  restated, not shared with `forced_check`, and the RELICS loader duplicates `smacs_s17_vet.relics` (refactor
  when either changes); no halo filter (the systems are 20–36″ from the BCG).
- **Next:** `--halo-filter-arcsec` on the other fields' `images` runs near BCGs (Supporting 1).

## 2026-10-14: SMACS system 17 near the BCG: halo-subtracted counter-image absent, explained by its free redshift
- **Hypothesis before computing:** D-029's marginal recovery of system 17's μ −10.2 image (7.8σ, ratio 0.36) sits on
  the BCG's light gradient; with the halo removed, either a compact image remains (recovered) or the 7.8σ was halo
  light and a ≥ 10σ prediction is unmet. Ordinary: halo residuals, reference choice, model position error, the
  fitted (not spectroscopic) redshift, model dependence of central images.
- New: `lens_consistency.py images --halo-filter-arcsec` (median-filtered stamps, `halo_recovery` from ring
  injections). Reproduced the D-029 run first (24.4σ / 7.8σ / 0.36; the μ 5.4 image `confused` by a cluster galaxy).
  System 9's third image is now `no_reference` without the filter (the D-034 reference gates).
- **Result (derived, `results/smacs_s17/`):** filter 1.0″: μ −10.2 image `absent`, predicted 35.7σ, best 3.6σ, flux
  ratio 0.09, recovery 0.98; filter 0.6″: 25.5σ / 2.7σ. μ 5.4 image still `confused` (×81). Looked at the raw and
  filtered F200W cutouts: nothing within 1″; within 2″ only an unrelated compact source (7.9σ, ratio 0.22).
- **Vetted (`scripts/smacs_s17_vet.py`, model_prediction):** z is fitted (Mahler 2.12 +0.11/−0.09; Caminha
  1.84–1.92; Pascale 1.72; photo-z 2.34; literature check by a subagent, arXiv:2207.07101 Table 2, 2207.07567,
  2207.07102). In ICLv2 the central pair merges at z ≈ 1.92 (μ −36 / +31, best 3.3σ) and is gone at z ≤ 1.84. RELICS
  Zitrin LTM v2 (best z ≈ 1.5, spread 0.37″) predicts no central pair; RELICS Glafic v2 (z ≈ 1.5, 0.33″) predicts one
  0.9–1.5″ from ICLv2's, with nothing of the predicted flux within 1″ (3.0σ, 0.73 against 2.1–4.7 from the siblings;
  RELICS maps shifted by the ICLv2 frame offset, ASSUMPTION). **Ordinary: a near-caustic prediction that depends on the
  free redshift and the inner (BCG) mass profile. Not a candidate;** the absence is a constraint on those models.
- **Failed approach:** the annulus-only background next to the BCG (D-029): the gradient made the 7.8σ "recovery".
- Review fixes (`/code-review`): RELICS maps in the JWST frame, forced photometry at their images, maps deleted after
  use, a filter floor (≥ 0.6″), one shared median-filter helper. Not changed: `halo_recovery` does not rescale the
  prediction, because the reference passes the same filter (losses cancel for compact images; recovery 0.94–0.98 here).
- **Next:** reference fluxes for systems 11, 16 and 26 (Supporting 1); `--halo-filter-arcsec` on the other fields'
  `images` runs near BCGs.

## 2026-10-14: counter-images of uncatalogued bright arcs: five fields null (Abell 370 3881 is known system 7)
- **Hypothesis before computing:** every strongly sheared background arc that is not a catalogued image has the
  counter-images its model predicts at its photo-z; a robust predicted image (z16 and z84 agree within 3″) of ≥ 10σ
  with nothing detected would be a lens-model residual. Ordinary: photo-z error, knots of catalogued systems,
  cluster galaxies/ICL, model extrapolation, extended-source flux scaling.
- `scripts/arcs_counter.py` (new; `lensmodel.find_images`, the D-029 forced photometry, F200W i2d by S3 byte range)
  on the stored `results/arcs/*/arcs.ecsv`. Positive control (`--control`, catalogued arcs, Abell 2744): 18 of 20
  known counter-images not absent; of the two `absent`, 7247 ( a catalogued image detected at 86σ, flux ratio 0.27) shows
  the isophotal-to-aperture prediction over-predicts bright extended arcs by up to ×4, so a flag needs best S/N < 5.
- **Result (model_prediction vs derived, `results/arcs_counter/`), after the exclusion fix below:** Abell 2744 2 arcs /
  5 counter-images, Abell 370 12 / 42, El Gordo 4 / 9, MACS0416 4 / 7, MACS1149 3 / 7: **0 flags in five fields**
  (3 more images untested: their search circle would reach the arc).
- **Abell 370 3881 vetted (was the one robust flag: predicted 237σ, best 4.5σ, 64″ out):** it is image 7.5 of system 7
  (z_spec 2.751) in the HFF CATS v4 `arcs.txt` (0.0″); CANUCS lists no image within 7″ of it, and the A370 image list
  is gated off (D-035, D-044), so the 2″ exclusion never ran. Catalogued 7.4 lies 2.5″ from the flagged position and is
  detected (F200W source 2578, 24.05 mag against 23.6 predicted; looked at: compact and elongated like 3881). At
  z_spec, CANUCS puts the image 1.6″ from 7.4; the CATS model predicts it 3.3–6.4″ from the flag at z 2.6–3.4. The
  z_phot 2.99 (z16–z84 spread only 0.47″) shifted the prediction 2.6″, beyond the 1″ search. **Ordinary: photo-z
  error on a catalogued system.** Not a candidate.
- **Fix:** `known_images` excludes arcs near the model's own image list even where it is gated off for position tests,
  plus the HFF CATS list of the same cluster. 16 Abell 370 arcs, and one more in Abell 2744, are now excluded.
- **Controls (`--control`, catalogued arcs, all fields):** MACS0416 22 counter-images, 0 absent; MACS1149 8, one
  `absent` that is not a flag; El Gordo none testable. Abell 2744 20, flags 2528 (the system 26 knot with z_phot
  5.16 against z_spec 3.054, now in the control because it is within 2″ of 26.1a). Abell 370 8 arcs / 26, flags only 3881 (system 7 at z_phot 2.99,
  as above).
- **Review fixes (`/code-review`):** the arc no longer counts as its own counter-image's detection (catalogue match
  excludes the arc's label; images whose search circle comes within 2″ of the arc are untested); NaN magnitudes never
  win the catalogue match; `robust` needs both z16 and z84; masked redshifts are NaN; stale `counter.ecsv` is removed;
  the chain check runs after the outputs are written. Not fixed (recorded): a fixed 2″ self radius for long arcs,
  and `nearest_image` accepting any image within 4.2″ (only `--chain-samples`, not used here).
- **Lesson:** "robust" (z16 and z84 agree) does not guard against a wrong photo-z: both false flags (2528, 3881) were
  photo-z errors on known systems. A future flag needs a spectroscopic redshift or an independent-model image search
  wider than the 1″ floor before vetting.
- **Failed approach:** a 1″ exclusion radius. Abell 2744 arc 2528 lies 1.1″ from 26.1a; its photo-z 5.16 (z_spec
  3.054) moved the predictions up to 8″ and made a 23σ `absent` (looked at: F115W–F444W cutouts). At z = 3.054 its
  images land on 26.2b (0.6″) and 26.1c (1.5″). Exclusion is now 2″.
- `recovered` among unknowns is weak: a random 5σ source within 1–3″ at 1/3–3× the flux is common in deep fields
  (2528's z = 5.16 "counter-image" was recovered 4.7″ from 26.1c); only `absent` with no detection is informative.
- **Next:** the counter-image test of uncatalogued arcs is closed at this depth (null). Remaining Supporting 1 items:
  the BCG/ICL-subtracted test for system 17, reference fluxes for systems 11, 16 and 26.

## 2026-10-14: X2 S6 screen: rotation is not an established wormhole stabiliser; one checkable gap (5D complex modes)
- **Sources read.** 2403.08387 (4D, second-order slow rotation) and 1309.2448 (5D, full rotation); 2510.11406 v1
  and v2 compared. Follow-ups via INSPIRE; no errata and no public rotating-wormhole code.
- **Shown:**
  - In 4D (perturbative), the main radial mode weakens (C = 0: ω_I = −1.182 + 16.358 J²). That static value
    matches our S5 tool's 1.18199.
  - A second mode grows from the zero mode, and the two branches cross near J/A ≈ 0.013. That they merge and
    vanish is a conjecture.
  - In 5D, the purely imaginary modes merge and vanish at (|J|/A)_cr = 0.10063, but only real Ω² was searched.
- **Unsettled.** In the charged analogue the merged modes persist as a complex pair, with a growth rate that
  goes to zero near extremality (2510.11406 v2). For rotation the authors draw only an analogy ("long, close to
  extremal Kerr") and defer to a non-perturbative study.
- "Only real Ω² was searched" in 1309.2448 is our inference from its method.
- **Open:**
  - 4D full-rotation radial M_z = 0 (no calculation exists);
  - complex modes after the 5D merger;
  - non-radial sectors (charged: polar ℓ = 2 instability, 2607.18399).
- **Proposed S6a** (≤ 6 h, awaiting the owner): the complex spectrum of 5D equal-J rotating EB wormholes beyond
  J_cr, as ODEs, with a reproduction gate at J_cr.
- **S5 scope fix.** The wording is now "this background is radially unstable". ε ≲ 10⁻⁵⁸ is a linear-extrapolation
  requirement, not a computed merger initial condition or collapse time.

## 2026-10-13: X2 S5: the S4 echo background is radially unstable (e-folding 9.9 M, 139 e-folds per echo spacing)
- **Equations.** CPS framework (arXiv:1911.13103) in δΦ = 0 gauge: δr free, so the throat may move. Magnetic NED
  enters as a fixed function of the perturbed areal radius, since F is fixed by the Bianchi identity.
  - Background: Φ′² = 2a²/r⁴ (phantom), U = 6Ma²/(5r⁵), V = 4Ma²/(5r⁵).
  - The Ellis–Bronnikov master equation is reproduced symbolically.
- **Result.** At a − 2M = 3.575e-4: λ = 0.1011244 M⁻¹, i.e. 3.35 ms for GW150914.
  - Converged in grid, domain and initial data; the independent C-equation residual is 8.5e-6 and falling.
  - Ellis–Bronnikov reference 1.18199 (CPS 1.18207).
  - The mode sits at R ≈ 2.05M on each side of the throat.
  - The first echo is 133 e-folds, the spacing 139. Growth time is not collapse time.
- **Decision.** Echo searches on this background stop (owner rule).
- **Scope fix to S4b.** Both EM figures rest on the heuristic relative energy weight. Withdrawn: "instability
  makes echo bounds moot"; the growth time must be compared with the window instead.
- **Failed approaches.**
  - Evolving C on its own admits a constraint-violating pointwise mode (0.168 M⁻¹).
  - Single-sided shooting misplaced the mode at the throat.

## 2026-10-13: forward-modelled arc curvature: all 5 testable arcs bend as their models predict; El Gordo 2527 explained
- **Hypothesis before computing:** El Gordo 2527's bend away from −α (D-024 addendum 5) is a saddle effect that
  the Caminha+23 model reproduces; if the model bends it the other way, it is a lens-model residual.
- `scripts/arcs_curvature_model.py` (new): a round 0.1″ source at the arc's source position, ray-traced through the
  model, fitted with the same parabola; validated on an SIS in the tests.
- **Result (model_prediction vs derived, `results/arcs_curvature/*/forward.*`):** 5 of 18 curved arcs have a
  predicted bend ≥ 3σ; all 5 agree with their model, including El Gordo 2527 (model 12.8σ away from −α, as
  observed). The other 13 are not testable (predicted bend < 3σ). Null (D-024 addendum 6).
- **Next:** curvature is closed at this depth; critical curves at z_s = 1, 2, 4, or blend rejection in F200W
  segmentation for the `arcs` test (TASKS Supporting 1).

## 2026-10-13: arc curvature against the models' mass direction: not a lens-model test at these arc lengths
- **Hypothesis before computing:** a tangential arc bends around the mass (centre of curvature toward −α); a long,
  single arc that bends away would be a lens-model residual. Ordinary: saddle points between clumps, radial arcs,
  blends, intrinsically curved galaxies.
- `scripts/arcs_curvature.py` (new; F200W i2d S3 cutouts via `cutouts.make_cutouts`, halo median filter, parabola in
  the major-axis frame) on the stored `results/arcs/*/arcs.ecsv`; 43 long background arcs in strong shear.
- **Result (derived, `results/arcs_curvature/`):** 11 agree, 7 reverse, 24 flat; the aligned control is 9 / 7, so
  the sign carries no lensing signal. The circular-lens curvature c_pred = 1/(2r) is 0.011–0.024 arcsec⁻¹ against a
  measured median |c| of 0.056: intrinsic bends, knots and blends dominate. 5 testable arcs (c_pred ≥ 3σ_c): 3
  agree, 1 window-clipped (Abell 370 4613), El Gordo 2527 reverse in the bimodal merger, where c_pred does not apply.
  Looked at all five contact sheets. Not a flag (D-024 addendum 5).
- **Failed approach:** the circular-centre sign test; the formal σ_c from pixel residuals also understates the
  scatter (spurious 3–7σ on faint 1″ blobs: Abell 370 4401, 4429).
- **Next:** forward-model each arc (ray-trace an elliptical source at its source-plane position through the model,
  fit the same parabola) for the arcs ≳ 3″, starting with El Gordo 2527; widen the window for Abell 370 4613.

## 2026-10-13: arc orientations in F444W vs F200W: the same axes, no new anti arc (five fields)
- **Hypothesis before computing:** lensing is achromatic, so a lens-set axis agrees between F200W and F444W; a blend
  of differently coloured objects need not. An F200W anti source that is aligned in F444W would be a blend; one that
  stays anti is a single source whose shape lensing does not explain.
- `scripts/arcs_bands.py` (new; reuses `lens_consistency` `load_shapes`, `orientation_table`, `anti_expected`) on the
  stored `results/arcs/*/arcs.ecsv` with the F444W pipeline catalogues of the same observations (manifest sha256s).
- **Result (derived, `results/arcs_bands/`):** background, strong shear, 90 of 154 usable in F444W (60 unmatched, 4 below e 0.3). Control: 81 of 83
  F200W-aligned stay aligned, 0 turn anti; median axis difference 1.7–3.9°. F444W anti 3 vs 1.30 expected
  (P = 0.14; null at the F200W e ≥ 0.5 cut): Abell 370 340, 4540 and El Gordo 742, each one source with the same axis in both bands (looked at:
  6″ F200W/F444W cutouts). 1565, 1788, 4236 and 1703 have no F444W source within 1″. Null (D-024 addendum 4).
- **Limitation:** an intrinsic shape is achromatic too, so the band test is a blend veto, not a lensing test.
- **Next:** critical-curve curvature against arcs; F444W shapes for the 60 unmatched sources need forced moments on
  the i2d (S3 byte range), only if a new anti flag appears.

## 2026-10-13: X2 S4b: physical strain and energy of the S4 readouts; η_max 1.52 stands; no polar/radial equations exist
- **Conversion** (Yang & Lan definitions; Nagar–Rezzolla §6 as the Schwarzschild limit):
  - H₂ is the Moncrief / Regge–Wheeler function, so the strain is ∫H₂ dt. The NED correction falls as Σ^{-3/2}.
  - GW energy flux ∝ H₂². The physical EM flux has the same weight in the symmetrised form.
- **Strain check on the solver.** The h_rss of ∫H₂ dt agrees to 0.5–0.7 % with no drift. The L2 criterion
  failed as written because of the d/du = −d/dt sign; with the sign fixed (post hoc) and a trapezoid integral it is
  0.75–1.1 %. This tests linearity and the integration only; the physical relation rests on the derivation.
- **What stands.** For P2's strain-shaped ringdown source, the run output is the strain and the physical energy is
  its ψ̇² measure. So S4's η_max = 1.52 and the receiver-side EM share of 67–70 % stand. The pre-written note had
  said ψ²; it was reversed **post hoc**, on the basis of P2 (budgets cannot decide between the readings).
- **New.** By t_end, 31 % of the initial energy has gone into EM (both universes); the budget closes to 96 %.
- **Failed approach.** The ψ² reading (53–56 %) assumes an H₂-shaped source with a memory offset. Kept for
  comparison only. Arguing from budget closure was also withdrawn, because both measures are conserved.
- **Coupling-off diagnostic** (V₂₂ unchanged): η_max = 1.24. Barrier shape adds about 10 % over "rw" (1.13), and
  coupling adds about 23 % more.
- **S4c.** No polar (ℓ ≥ 2) or radial (ℓ = 0) equations exist for SV with phantom + magnetic NED. 2607.10718's
  radial system uses a gauge that fails at throats. Nearby phantom and charged wormholes are unstable (ℓ = 0;
  polar ℓ = 2).
- **Next if resumed.** The radial ℓ = 0 stability of this background, in a throat-compatible gauge.

## 2026-10-13: arc orientations with a shape S/N cut: the five-field anti excess is not significant at S/N ≥ 50
- **Hypothesis before computing:** if the anti excess (7 vs 2.6, five fields) is a lens-model residual, it survives a
  shape-quality cut; if it comes from noisy shapes near critical curves, it disappears at high S/N.
- **Result (derived, stored `results/arcs/*/arcs.ecsv`):** pipeline isophotal S/N ≥ 50 leaves 3 anti vs 1.33 expected
  (P = 0.15) of 91 background sources in strong shear, aligned fraction 0.92; all three are intrinsic shapes looked at
  earlier. Abell 370 1565 and 1788 drop out at S/N 26.6 and 21.5. Null. Details: `docs/fields/abell370.md`.
- **Next:** blend rejection and F150W vs F444W shapes need the catalogues again; critical-curve curvature.

## 2026-10-13: arc orientations in Abell 370: a 4-vs-0.94 anti excess, all at critical curves or intrinsic shapes
- `lens_consistency.py arcs` (unchanged) with the CANUCS DR1 model and photo-z. Known images: 53/59 within 30°; the
  two beyond 60° are knots of the resolved spiral system 6.
- **Result (derived):** background 47/56 aligned, 4 anti vs 0.94 (P = 0.016). Looked at: 1565 and 1788 on critical
  curves (g_min 1.2, 4.2); 4540 is catalogued image 6.1 (resolved spiral, e 0.56, g 0.23); 340 compact, g 0.26.
  Five fields: 4 anti vs 2.13 (P = 0.17) away from critical curves. Null; D-024 addendum 3 restricts the shape-noise
  null to g_min < 1.
- **Next:** for g_min ≥ 1 anti sources, test the flip against the curve position (z scan across the photo-z range,
  chain spread where `bayes.dat` exists); MACS0717 (no photo-z) or blend rejection + S/N ≥ 50 shapes.

## 2026-10-13: arc orientations vs predicted shear in MACS1149 and MACS0416: null
- **Hypothesis before running:** background arcs align with the published models' stretch (as in SMACS, Abell 2744,
  El Gordo); a real, single background galaxy ≥ 60° off at every z would be a lens-model residual. Ordinary
  explanations: low-S/N or blended shapes, halo segments, members/foreground, near-critical direction flips.
- `lens_consistency.py arcs`, unchanged, with CANUCS DR1 photo-z; F200W pipeline catalogues (manifest sha256s match).
- **Known cases (MACS0416, CANUCS Lenstool):** 63/85 catalogued images within 30°, every e ≥ 0.6 image within 38°.
  MACS1149 (CATS maps) has no image list in `arcs`; its background alignment is the control.
- **Result (derived):** background in strong shear 20/24 (MACS1149) and 26/27 (MACS0416) aligned; anti 2 (0.61
  expected) and 0 (0.43). Both MACS1149 anti looked at (10″ F200W cutouts, background-subtracted): 4236 is diffuse
  light beside a bright galaxy (3.9σ centre peak despite catalogue S/N 112), 1703 sits on a critical curve. Null.
- **Failed approach:** the first contact sheet drew PAs as if north-up; i2d frames are rotated, so lines must go
  through the cutout WCS.
- **Next:** MACS0717 and Abell 370 `arcs` (no DJA; CANUCS covers Abell 370), or blend rejection + S/N ≥ 50 shapes;
  critical-curve curvature test.

## 2026-10-13: arc orientations vs predicted shear in Abell 2744 and El Gordo: no anti-tangential arc unexplained
- **Hypothesis before running:** as in SMACS (D-024), background arcs align with the published models' stretch; a
  real, single background source ≥ 60° off at every z would be a lens-model residual. Ordinary explanations: blends,
  low-S/N shapes, unlensed members or foreground, near-critical direction flips, intrinsic shape.
- `lens_consistency.py arcs` gains a shape-noise expectation for background `anti` sources (σ_ε = 0.26, ASSUMPTION)
  and `--chain-samples` (anti fraction over `bayes.dat` rows) + tests.
- **Known cases (validation):** catalogued images 35/44 (Abell 2744) and 14/17 (El Gordo) within 30°; every
  e ≥ 0.6 image within 31°. The six beyond 60° are compact, low-e or near-critical (looked at).
- **Result (derived):** background in strong shear 33/35 and 10/12 aligned; anti 0 (0.45 expected) and 1 (0.17).
  El Gordo 742: band-consistent thin shape, 60.8° off, anti in 55 % of chain rows: marginal, ordinary. The three
  Abell 2744 anti without photo-z are a z 0.54 spiral-arm knot and two low-S/N segments (cutouts looked at). Null.
- **Next:** critical curves at z_s = 1, 2, 4 and arc curvature against them; or blend rejection + S/N ≥ 50 shapes
  (D-024 "Revisit if") before running `arcs` on the HFF CATS map models.

## 2026-10-13: X2 S4: matter-consistent axial GW equations (Yang & Lan) replace the test-field proxy at one cell; η_max 1.52
- **Input.** arXiv:2603.20594 (axial perturbations of SV under fluid and NED + scalar sources) and arXiv:2112.13198
  (phantom scalar + magnetic NED source). Neither was assessed before.
  - Checked: background Einstein tensor, closed-form potentials, the Regge–Wheeler limit, G⁰₀ − G²₂ = 3Ma²/Σ⁵ > 0
    (no ghost EM channel), a regular throat and radiative ends.
  - Doubts recorded: the "non-Hermitian" asymmetry is a normalisation artifact; the transition-region tables jump
    between modes; the fluid closure is an assumption.
- **Tool.** `scripts/x2_axial_ned.py`, a two-channel leapfrog. It reproduces the published a = 2.20M QNMs (NED
  GR-led 0.246142 − 0.000116i against 0.246140 − 0.000111i; AF control 0.308249 − 0.000263i), converged.
- **Comparison** at GW150914's cell a − 2M = 3.575e-4 (design frozen first, `docs/state/units/X2_s4_matter.md`):
  - About two-thirds of the echo energy leaves in the EM channel.
  - η_max,NED = 1.52, against 0.79 (s = 1) and 1.13 ("rw") from the same code: outside the 0.70–1.24 proxy
    bracket.
  - Timing agrees across the three models tested (one a): spacing 4L + 3.1 to 3.6 %, and a barrier delay of +27
    to +32 M on the first echo. Pulses fall at 0.445 s and 0.910 s, inside the PMW.
- **Failed approach.** A 60 M peak-search grid put every peak at the grid edge for a − 2M ≈ 1e-4 to 1e-3. It was
  fixed with a guard and a test before the comparison.
- **Missing.** The polar sector (where the phantom scalar enters), η, spin and stability. X2 is paused for owner
  review. Next if resumed: AF at the same cell (≤ 0.3 h); then a literature check for the polar equations.

## 2026-10-13: Sunrise system 2 in the four RELICS HST-era models: one source at z ≈ 3; no anomaly
- **Hypothesis before running:** system 2's misfit in M5-G1 (previous entry) is that model's; the RELICS v1 models
  should map 2a–c to one source at some z. If none did, the system 2 identification would be the open question.
- New `scripts/sunrise_relics.py` (byte-range patches of all four RELICS models, ~15 s) + offline SIS tests.
- **Validation:** |μ| from finite differences matches the published z = 6.2 maps (median 0.998–1.000 at 7–12
  images per model); system 1 (known z = 6.2) returns z = 5.8–6.3 in every model.
- **System 2 (derived):** best z = 2.6–3.1 in all four codes, source-plane rms 0.11–0.23″ (M5-G1 ≥ 0.62″), image-plane
  offsets 0.05–0.88″. The published tension is M5-G1's; system 2 closed as ordinary. Details: docs/fields/sunrise.md.
- Not checked: whether RELICS used system 2 as a constraint (if so, partly in-sample).
- **Next:** Sunrise lens-model work is done to the published products' precision; return to TASKS.md "Now".

## 2026-10-13: Sunrise deflection maps read as 0.02″ pixels at z_ref ≈ 3; system 2 fits at no redshift (published tension)
- **Hypothesis before running:** the empirical 0.0223″ per unit is 0.02″ × r(6.2)/r(z_ref) for a round z_ref; if
  so, the z fit recovers system 1's z = 6.2 and gives system 2's redshift. A system 2 that fits at no z would be a
  lens-model residual, to be checked against the published modelling first.
- New `scripts/sunrise_zfit.py` (offline, from `results/sunrise/scofield25_positions.json`) + SIS tests.
- **Unit (derived):** z_ref = 3.02 (16–84 % 2.86–3.16) from the κ match of all 15 images; the paper says the maps are
  scaled to z = 6.2. Reading used as an ASSUMPTION (a global factor cannot be proven a convention).
- **Known case:** system 1's source-plane rms is minimal at z = 5.1; with a level of 1.5× that minimum (ASSUMPTION)
  z = 4.2–6.5 is accepted, so z = 6.2 is recovered (best z biased low by ~1).
- **System 2:** source-plane rms ≥ 0.62″ for every z ≤ 20 (3.2× the level); no redshift reproduces it. Cutouts
  (looked at): one thin arc between two bright cluster galaxies with three similar knots. Scofield+2025 already
  report that models including system 2 are unphysical with ≈ 1″ scatter: a known tension, plausibly missing
  galaxy-scale mass at members Q and R, not a new anomaly. Details: docs/fields/sunrise.md.
- **Failed approach:** the linear image-plane rms |A⁻¹Δβ| diverges for system 1's near-critical images (3.3″ rms at
  z = 6.2), so it cannot drive the z fit; it is reported only.
- **Next:** system 2 in the RELICS HST-era models (D-033), which used it as a constraint.

## 2026-10-13: WHL0137 (Sunrise) image positions in the Scofield+2025 maps: unit check failed; provisional null
- **Hypothesis before running:** the JWST images map to common sources in the published M5-G1 deflection maps to the
  published 0.06″ source-plane rms; a held-out image (1.1a, b, e; 1.7b; system 2) off by ≫ that would be a lens-model
  residual to vet. Checks first: κ and μ from the deflection against the published κ and μ maps.
- New `scripts/sunrise_scofield.py` (byte-range patches; maps are 1.1 GB each) + offline SIS test.
- **Failed validation:** the deflection unit is undocumented and is neither arcsec nor 0.02″ pixels; κ needs
  0.0223″ per unit (ratio 44.3–45.2 across images), the source plane prefers 0.0218″. Not understood (D-033 addendum).
- **Conditional result (derived):** at that scale, constraint rms 0.12–0.17″; held-out 1.1a/b/e and 1.7b within
  0.07–0.24″ of their sources, like the constraints. System 2 offsets 0.9–1.0″ at an assumed z = 6.2 (its z is
  unknown). No position anomaly, provisionally. Details: docs/fields/sunrise.md.
- **Failed approach:** 8 concurrent range requests to Zenodo dropped some (no retry); fixed with back-off and 6 workers.
  Zenodo serves ~180 KB/s and ~6 s per range request from the cloud proxy.
- **Next:** settle the unit (Zenodo record or the authors' MrMARTIAN convention), then predict counter-images and
  fit system 2's redshift; or test the RELICS HST-era models (pinned, D-033) on the JWST image list (held out).

## 2026-10-13: X2 S1–S3: SV-throat echo scattering tool and a GW150914 demonstration (phenomenological; η bounded to order unity)
- Owner review fixed the comparison gate. The basis is Miani et al. Table II (95 % upper limit on the in-window
  h_rss, and the merger-ringdown h_rss), not Table I's 50 % detection-probability sensitivity. The model-to-strain
  link is stated as assumptions P1–P4: a test-field barrier as a GW proxy, a free source amplitude η, spectral
  weights and timing. Design frozen before computing (`docs/state/units/X2_s2_design.md`).
- S1 (`scripts/x2_scatter.py`):
  - peaks found from the actual potentials (s = 1 exactly at R = 3M; s = 0 at R ≈ 3.016M);
  - flux to 4.3e-11; two routes agree to 1.4e-6; Schwarzschild 16πM² limit reproduced;
  - resonance spacing vs 4L: passes 1 % at a − 2M = 1e-4, **fails** at 1e-3 (+1.7 / +3.1 %). Post hoc reading:
    a constant 14–25 M reflection delay, the 4L approximation's bias (owner: not a code failure).
- S2, GW150914 (PMW 0.2–1.2 s), applicable cells only (Δt 0.32–0.58 s, a − 2M ≈ 2.2e-4 to 7.1e-4 M; flat weight
  only 0.45–0.58 s):
  - η_max = 0.70–0.73 (scalar), 0.77–0.80 (EM), 1.18–1.24 (RW-form) with the ringdown weight; 0.99–1.01 flat;
  - between the frozen result classes: η ~ 1 is disfavoured under the scalar and EM proxies (EM with the
    ringdown weight only), not under RW-form, so there is no proxy-independent statement.
- S3 (time domain, double barrier): echo amplitudes match the frequency domain to 2.8 % and 4.5 % (pass); the
  pulse spacing is 4L + 4.1 % (**fails** 1 %; measured post hoc). Shifting S2's pulses by that delay (≈ 16 ms per
  round trip) removes only the Δt = 0.58 s cell; the η_max ranges are unchanged.
- Missing irreplaceable input: SV spin-2 perturbation equations with their matter source, and η. X2 paused for
  owner review; next if resumed: the multi-event η_max map (≤ 2 h).

## 2026-10-13: halo fluxes in the fluxratios tension test: Abell 2744's one flag is A2744-QSO1, ordinary
- **Hypothesis before running:** with halo-subtracted fluxes the floor drops from 0.36 mag to ≈ 0.15 mag, so the
  3σ tension test reaches ≈ 0.5 mag; a flag in both routes goes to vetting, and a null tightens the limit.
- New `fluxratios --halo-phot` (D-032 addendum) → `results/halo_phot/abell2744_all/fluxratios_{band}_{route}.json`;
  `--mu-samples 100`, `--inject-mag 1 1.5 2`.
- **Result (derived):** F444W 15 / 11 images (medfilt / annulus), σ_sys 0.17 / 0.13 mag; F150W 5 / 2, no flag. System 53 is
  the only `flux_tension` in either route: 53a, |z| 4.1 (medfilt), and the 53a/53c pair, |z| 4.9 (annulus; 53b fails
  its S/N there). Injections (simulated) flagged at 1 / 1.5 / 2 mag fainter:
  71 / 57 / 43 % and 89 / 89 / 33 % (losses to S/N grow with the deficit).
- **Vetting (docs/fields/abell2744.md):** system 53 is A2744-QSO1, the triply imaged broad-line "little red dot"
  (Furtak+2025). The offset of 0.55–0.68 mag is achromatic (F150W agrees) and two models agree on the prediction. It is
  1–2σ under the published 20–40 % μ systematics, and the images sample the AGN 855 d and 7043 d apart. Ordinary;
  not a candidate. Contact sheet looked at: 53a and 53c are isolated point-like sources, and 53b is 1.3″ from a bright member.
- **Limitation:** a floor fitted on four other systems understates per-image cluster-model μ systematics, so
  |z| > 3 is a screen. The halo test reaches only five Abell 2744 systems; El Gordo and SMACS have no star-like
  image at S/N ≥ 10.
- **Next:** the lensing-consistency flux-ratio line is exhausted on the current catalogues (no anomaly in three
  fields). Move to the next ordinary lens check with reach: WHL0137 (Sunrise) map model or a fourth cluster with a
  Lenstool chain, or surface-brightness conservation on arcs (D-032).

## 2026-10-13: S0 addendum: X2 (SV-throat echoes vs published post-merger limits) authorized; B conditions stated
- Owner follow-up review; `docs/state/units/S0-2026-10-13.md` addendum.
- 2606.08351 is horizon (black-bounce) greybody, not two-sided throat transmission; that citation is withdrawn.
- GrayHawk-v2: Mathematica only and no licence; its method and benchmark targets are reusable, its code is not.
- No public wormhole echo code exists.
- Minimal check (`scripts/x2_echo_delay.py`, tests; derived): the SV double-peak echo spacing grows as a power
  law in 1 − 2M/a. Miani et al.'s 50–350 ms window corresponds to a − 2M ≈ 4.5e-4 to 2.2e-2 M (60 M☉), so their
  published per-event h_rss thresholds can be mapped without new injections. Direction A therefore qualifies as
  X2 (16 h; premises: non-rotating SV, test-field proxy).
- B (Dai–Stojkovic vs Krasnikov): the ℓ = 0 part is exactly degenerate by Birkhoff in our vacuum region. A time
  variation needs ℓ ≥ 1 transfer through the throat, which neither paper computes. B stays not qualified.

## 2026-10-13: halo_phot elongation gate: El Gordo 1c's flag was an arc; few images stay testable; no anomaly
- **Hypothesis before running:** the El Gordo 1c flag (previous entry) is an arc knot that passed the concentration
  gate; an axis-ratio gate removes it and leaves star-like images. A flag surviving the gate would go to vetting.
- New `axis_ratio` in `scripts/halo_phot.py`: Gaussian-windowed (σ 0.15″) second moments of the median-filtered
  light about an iterated centroid; gate q ≥ 0.80 in F150W and F444W (ASSUMPTION), other bands refused until
  star-calibrated. `scripts/halo_phot_stars.py` → `results/halo_phot/stars/{field}.json` (Gaia DR3, pm or
  parallax > 3σ, unsaturated core).
- **Validation:** Gaia stars (observed positions, derived shapes; 55 F150W / 58 F444W counted, S/N ≥ 10):
  q 5th / 50th percentile 0.91 / 0.95 and 0.94 / 0.97. Known thin arcs El Gordo 1a–c: q 0.57–0.67 in both bands.
  602.1a/b/c (compact, Abell 2744): F150W 0.77 / 0.89 / 0.83, F444W 0.85 / 0.94 / 0.92. Synthetic: point sources
  off a pixel centre q ≥ 0.9; white-noise point sources at S/N 10 q ≥ 0.90 (5th pct; noise reads round, so the gate
  is lenient for faint images); a 5″ thin arc with a knot at f(0.2″)/f(0.4″) = 0.606 gives q 0.22.
- **Re-run (derived; ±1 mag end-to-end injections simulated), tested F150W / F444W:** Abell 2744 2 / 11 (was 18 / 23),
  El Gordo 0 / 0 (was 4 / 2), SMACS 0 / 2 (was 3 / 6). Of the images passing concentration and S/N, most are
  elongated (Abell 2744 28 / 43 F150W). **No flag** in any field; El Gordo 1c is now `untested`. Abell 2744 F444W
  (30, 7, 53, 602.1): MAD σ 0.17 mag, max |r| 0.66; injections recovered −1 mag 12 / 15, +1 mag 7 / 15.
- **Failed approach (caught in /code-review):** moments about the peak pixel made a point source half a pixel off
  centre read q 0.68 on a 0.04″ grid; the first star calibration (q 5th pct 0.80 / 0.85) carried that artefact.
- **Consequence:** halo-subtracted flux ratios are testable only for ~4 Abell 2744 systems in F444W; El Gordo and
  SMACS have no star-like multiple image with S/N ≥ 10. The earlier three-field "scatter 0.10–0.27 mag" was on a
  sample that included arcs.
- **Next:** feed the F444W halo fluxes of the tested Abell 2744 systems into `fluxratios` (`--mu-samples 100`) for a
  tension test with the lower floor; for arcs, a surface-brightness-conserving test (D-032) is the right tool, not
  aperture ratios.

## 2026-10-13: halo_phot over every catalogued image of Abell 2744, El Gordo and SMACS: no anomaly
- Ran `scripts/halo_phot.py` unchanged on all systems (149 / 56 / 60 images), F150W + F444W `_i2d` stamps by S3
  byte ranges (UNCOVER 2561 t003; PEARLS 1176 o241_t012; ERO 2736 o001_t001), end-to-end injections at ±1 mag →
  `results/halo_phot/{abell2744_all,elgordo,smacs0723}/halo_phot.json`. Wall time 10.0 / 4.3 / 3.8 min on 4 cores
  (CPU ≈ 45–50 %: the stamps are read in sequence).
- **Hypothesis before running:** halo subtraction lowers the flux-ratio scatter below `mag_auto`'s σ_sys
  0.32–0.36 mag; a two-route flag on a system's worst image goes to vetting.
- **Tested (both routes, ≥ 2 gated images in the system), F150W / F444W:** Abell 2744 18 / 23, El Gordo 4 / 2,
  SMACS 3 / 6 images. Most images fail the concentration gate (resolved: 67 / 63 of 149 in Abell 2744) or S/N.
- **Scatter (derived, MAD σ of medfilt LOO residuals):** Abell 2744 0.10 / 0.15 mag (max |r| 0.22 / 0.66, 53a
  F444W), SMACS 0.13 / 0.27. On the compact subset this is 2–3× below the `mag_auto` floor (selection caveat: only
  compact images enter).
- **Injections (simulated, testable targets recovered as `flux_outlier`):** Abell 2744 −1 mag 17/18, 19/23;
  +1 mag 10/18, 10/23. El Gordo and SMACS: −1 mag 2/4, 2/2 and 3/6, 4/6; +1 mag 0/6 and 1/12. A dimmed image mostly drops out
  through the S/N or concentration gate (`untested`: 6/6, 9/12, 14/41 in Abell 2744), so the fainter-image limit is
  weak outside Abell 2744.
- **One flag, explained:** El Gordo 1a/1c F150W ±0.97 mag (both routes). Relative to 1a, 1c is 0.85–1.2 mag fainter
  than the `bayes.dat` chain predicts (m1c − m1a predicted −1.19 to −1.54 at 95 %, μ(1c) 13–20; observed −0.34);
  1b (S/N 5.9, gated out) agrees with 1a, and F444W shows the same ratio (achromatic). **Contact sheet:** 1b and
  1c are ~5″ thin tangential arcs and the 0.2″ aperture sits on a knot, so their aperture flux follows surface
  brightness, not μ. Ordinary (resolved arc). **No anomaly** in any of the three fields.
- **Failed approach:** the concentration gate f(0.2″)/f(0.4″) ≥ 0.6 passes thin arcs with a bright knot (1c: 0.607),
  because a line's light grows ∝ r. It needs an elongation gate (e.g. second moments, or f(0.2″)/f(1″) of the
  filtered light, calibrated on PSF stars per band) before the fluxes feed `fluxratios`.
- **Next:** add and validate that elongation gate (PSF stars, 602.1a/b, Abell 2744 7/30/6.1, El Gordo 1c as the
  known arc), re-run the three fields, read stamps in parallel, then feed halo fluxes into `fluxratios`
  (`--mu-samples 100`) for the tension test with the lower floor.

## 2026-10-13: Halo-subtracted photometry explains Abell 2744 602.1c's flux flag; 600.1 is untestable
- New `scripts/halo_phot.py` → `results/halo_phot/abell2744/halo_phot.json`; `tests/test_halo_phot.py`. Compact
  images on UNCOVER `jw02561-o001_t003` F150W/F444W `_i2d` stamps (S3 byte ranges, 6″, D-034 frame offset), two
  routes: stamp minus a 1″ median filter, and a local-plane annulus (0.5–0.7″); r = 0.2″ aperture centred on the
  filtered image's peak. Gates (ASSUMPTIONs, as D-032 / `exotic_screens`): concentration f(0.2″)/f(0.4″) ≥ 0.6 on
  the unfiltered light, |μ| ≤ 20, S/N ≥ 10 with 1.5 × ERR ⊕ blank-aperture scatter. `flux_outlier` needs both routes
  beyond 0.75 mag with one sign, on the system's worst image (as D-032); `one_route` and `untested` are never
  flags. The blank apertures' median (leftover halo) is subtracted from each flux.
- **Hypothesis before running:** the 600.1b and 602.1c flags (`mag_auto` −1.17 / −1.52 mag, D-032 addendum) are
  BCG/ICL light. Halo-subtracted residuals below 0.75 mag confirm it; a residual > 0.75 mag in both routes would go
  to `/vet-candidate`.
- **Validation (simulated):** a Gaussian on a synthetic exponential halo is recovered to +3 % (median filter) / +10 %
  (plane) when the halo's aperture light equals the source's; at 10× it leaves +0.3 mag, always brightening.
- **Ring checks on the real stamps (8 apertures at 1″, same peak search):** blank apertures keep 0.8–11 % of
  602.1c's flux (≤ 0.11 mag of leftover halo; ≤ 0.8 % off-halo on 602.1a/b); injected PSF-width Gaussians are
  recovered at 95–100 % for the compact images. Off-halo control: 602.1a/b residuals −0.04 to +0.18 mag.
- **Result (derived; LOO residual against 602.1a/b):** 602.1c F444W −0.27 (filter) / −0.32 (plane), statistical
  ± 0.01 / 0.02 (ERR, blank scatter and the whole halo correction; D-032's σ_sys 0.32–0.36 mag is *not* included and
  the class uses the fixed 0.75 mag threshold); was −1.52 in `mag_auto`. `consistent`. In F150W 602.1c fails the
  concentration gate on the halo (0.57). The flag is halo light. **600.1 is untestable:** a resolved spiral on the
  contact sheet, all four images fail the concentration gate except 600.1b, which then has no sibling; its
  `mag_auto` flag stays explained only by the contact sheet (D-032 addendum). 602.1d: |μ| = 25. **No anomaly.**
- **End-to-end injection (`--inject-mag`, real stamps; each image's own filtered light within 0.45″ scaled, so the
  real profile and halo stay; whole chain re-run):** 602.1a/b are flagged at ±1 mag in both bands, and at +0.75 mag
  in F444W (F150W stays `consistent`, at the threshold). 602.1c is flagged at −1 mag in both bands (brightening
  also lifts it over the F150W concentration gate) but not at +1 mag: its −0.27 mag offset leaves +0.73. So the null
  for 602.1 is: no image deviates by more than 0.75 mag from its siblings beyond the measured offsets, in F444W.
  600.1 and 602.1d stay untested at every amplitude. A Gaussian subtracted at the catalogue position failed as a
  dimming injection (every target left `untested`: it does not match the real profile).
- **Failed approach:** concentration on the median-filtered image let the spiral's nuclei pass (0.63–0.81); the
  filter strips extended light. It is now measured on the unfiltered light.
- **Final review (takeover session 0117Bja4):** each stamp is filtered once for both routes and the blank
  apertures, each injected ring stamp once; ring checks skip images the gates drop; all measurements, injections
  included, run in one process pool (one BLAS thread per worker; base + three amplitudes 47 s on 4 cores, was
  6.5 min); fluxes are divided by the recovery, and a route keeping < 50 % of an injected image is dropped; the
  error adds the whole halo correction, since the ring 1″ out can misjudge the leftover halo at the cusp; injection
  records keep the class before and after; `classify()` is tested; `--systems` is stripped and unknown ids fail.
  Injection caveat: scaling the filtered light also scales the pixel noise and any neighbour within 0.45″. Kept on purpose: the fixed 0.75 mag threshold (as D-032) and
  a NaN policy stricter than `lc.aperture_snr` (a masked pixel cannot be halo-filtered).
- **Limits:** one system tested; one UNCOVER epoch and reduction. Stamps are read in sequence, then measured in
  parallel. NaN pixels are filled with the stamp median before filtering (none here).
- **Next:** run `halo_phot.py` over every compact image of Abell 2744, El Gordo and SMACS (SMACS 1.1, 6.x), then
  fold the halo-subtracted fluxes into `fluxratios` as a photometry route so `--mu-samples` refits σ_sys.

## 2026-10-13: X1 closure scope corrected; S0 screen finds no qualifying unit; routine prompt 2026-10-13.1
- Owner review. X1's closure separates three things:
  - the cross-checked tool, within its shared premises (point spot, primary + secondary images, bolometric g⁴,
    common emission assumption);
  - the exploratory, assumption-dependent position comparison;
  - the S2 gate observable (flux contrast), which no data tested.
  No candidate, no new-physics evidence. Gates and numbers are unchanged.
- S0 screen (`docs/state/units/S0-2026-10-13.md`, about 1.2 h):
  - throat transmission is already published, and mapping LVK echo results needs injections beyond the 20 h cap;
  - a far-side mass is invisible to S2-like probes: monopole degenerate with M, quadrupole ≤ 1.1e-4, suppressed
    ~1e-10 in the orbit;
  - the lensing arrival order is settled by theorem and mimicked by substructure.
  None qualifies; the high-risk share idles.
- Rules trial-2026-10-13.2:
  - T1 outranks a stale routine-search claim when an authorized unit has an open stage;
  - T7 sets the S0 screen format;
  - "ordinary physics cannot mimic" now means comparison with explicit ordinary models over plausible ranges.
- Routine prompt 2026-10-13.1: one saveable unit step per run (tool, theory or data); the lens-only restriction
  removed. **Repo updated; the routine's own prompt awaits the owner's paste.**

## 2026-10-13: `fluxratios` with `bayes.dat` μ errors: model statistics do not explain the flux scatter
- `lens_consistency.py fluxratios --mu-samples N`: μ at N random chain rows (`chain_magnifications`, family
  redshifts included); each image's model error is half the 16–84 % range of its leave-one-out residual. `resid_z`
  adds a scatter floor (median |z| = 0.6745, a pair counted once) fitted on the *other* systems, so an anomaly
  cannot raise its own floor; `flux_tension` = a system's highest-|z| image with |z| > 3 (ASSUMPTION);
  `mu_unstable` (whole system) where > 16 % of rows exceed |μ| = 20 (none here). `--inject-mag` measures recovery
  by making each consistent image fainter in turn (flux and S/N scaled together). Tests: synthetic chain, μ spread, critical-curve rows, floor.
- **Hypothesis before running:** chain μ errors are ≪ the 0.5–0.6 mag rms, so the scatter is photometric
  (halo light, faint counterparts) and the flags do not change. If instead the model error were ≳ 0.3 mag, the
  fixed 0.75 mag threshold would be too strict near critical curves and the next step would be model systematics.
- **Result (derived; 100 rows each, seed 1; DJA files sha256-matched, downloaded to the session disk and deleted):**
  model error median / max 0.04 / 0.14 mag (Abell 2744, 34 images) and 0.07 / 0.21 mag (El Gordo, 23); scatter
  floor σ_sys 0.36 and 0.32 mag. The `flux_tension`s are exactly the old `flux_outlier`s: Abell 2744 42.1a/c,
  600.1b, 602.1c (|z| 6.2–8.5; halo light, Lyα counterpart) and El Gordo 18b/c (|z| 4.6; faint counterpart), all
  explained on the contact sheets (D-032). **No anomaly; the hypothesis holds.**
- **Injection-recovery (simulated, 30 / 21 target images; flux and S/N scaled together, so a faint image can drop
  below S/N 10 and count as missed):** an image made Δ mag fainter is flagged in 17 / 27 / 60 / 93 % (Abell 2744)
  and 24 / 24 / 52 / 62 % (El Gordo) of cases at Δ = 0.5 / 1 / 1.5 / 2 mag. A demagnification by ≳ 4 (Δ ≥ 1.5)
  is found in about half to most tested images; Δ ≲ 1 mag hides in the scatter. S/N losses at Δ = 2: 2 / 30
  (Abell 2744) and 8 / 21 (El Gordo). 14 / 30 and 18 / 21 targets are pair members, where a hit detects the system
  but cannot say which image is faint.
- SMACS 6.3 cannot be rechecked this way: the Mahler+22 release pins no chain.
- **Limits:** chain errors are statistical within one model; model-to-model differences are larger (D-044).
- **Next:** photometry, not the model, limits this test: ICL-aware totals (DJA `_phot_apcorr`, local-background
  Kron) for images on halos, then re-run with `--mu-samples`.

## 2026-10-13: Abell 2744 flux-ratio and colour test on DJA v7.2: no anomaly
- `lens_consistency.py --model abell2744-bergamini23 fluxratios` on DJA v7.2 `fix_phot` + `eazypy.zout` (233.5 +
  63.6 MB, sha256 matched; downloaded to the cloud session disk and deleted after use; reason in D-032 addendum).
- **Hypothesis before running:** no image deviates beyond the D-032 thresholds (0.75 mag flux, 0.3 mag colour;
  ASSUMPTIONs) once instrument, blending and counterpart explanations are tested; a flag that survives the contact
  sheet and a second photometry route would go to `/vet-candidate`.
- **Result (derived):** frame offset negligible (−0.010″, −0.010″). 65 / 149 images matched; 34 flux-tested (median
  |r| 0.17 mag, rms 0.60), 35 colour-tested (median 0.06, rms 0.28). 7 flags, all ordinary on the contact sheet:
  BCG/ICL halo light (600.1b, 602.1c), a faint Lyα counterpart whose sign flips between DJA and forced i2d
  photometry (42.1a/c), a resolved giant-arc aperture (3.1b/c colour) and a near-blend (34.1c). **No anomaly.**
  Details: docs/fields/abell2744.md.
- **Failed approach:** forced photometry on one UNCOVER tile (2561 t003) cannot settle continuum-faint Lyα images.
- **Next:** an ICL-aware total (local-background Kron or the DJA `_phot_apcorr` columns) for images on cluster-galaxy
  halos in all three fields; `bayes.dat` μ errors in `fluxratios` (then a χ² in place of fixed thresholds).

## 2026-10-13: X1 S4b: the tracer's image weights pass an independent check; X1 closed
- New `scripts/x1_s4b.py` → `results/x1/s4b_image_weights.json`; `tests/test_x1_s4b.py`; `x1_tracer.image_mag`
  extracted (no numeric change). Gate written in docs/state/units/X1.md before the run (commit 75bd7b7). Hours count
  as verification under T1.
- **Hypothesis before running:** the tracer's weight b / (|dΦ/db| cos α sin γ) is the point-source magnification.
  If not, S2/S3 weights are wrong and S3 is not reported as a finding.
- **Method:** the magnification by another route: 1/|det J| of the screen → perpendicular-offset map, built in 3-D
  from Hamilton-integrated swept angles and the photon direction at the emitter (cos α from p_r).
- **Result (derived):** far side a = 2.1 and 5 M (the gate): ≤ 5.0e-7 relative (tol 5e-3); a = 3, 7 M ≤ 4.9e-6; ordinary
  a = 0 near side (primary and secondary) ≤ 3.4e-5, the largest at the fold. Weak-field control: magnification 1 to
  1.5e-7. The tracer's weight is per unit source solid angle, i.e. R² × per unit cross-section. This constant cancels
  at fixed R, so no S1–S4 number changes.
- **X1 closed** (3.7 / 20 h). Conditional results and the reopen inputs: docs/state/units/X1.md "Closure". Both
  trial slots are now empty; a new unit needs an S0-passed direction (T3).
- **Next:** routine searches are under their weekly share (T1), but MOA-II has no field left except gb13 (waits on
  the owner, #145). Pick the next routine unit from TASKS.md "Continuing" item 1 and the `w3-survey` skill (which
  notes the KMTNet/OGLE EWS limits; `scripts/w3_gaia.py` covers only `vari_microlensing`).

## 2026-10-13: X1 S4: the model-free disk bound is consistent with S3, but S3's Δχ² rests on the traced centroid
- New `scripts/x1_s4.py` → `results/x1/s4_disk_bound.json`; `tests/test_x1_s4.py`. Gate written in
  docs/state/units/X1.md before the run. The S4 hours count as verification under T1.
- **Hypothesis before running:** if S3's far-side disfavour follows from b < b_c alone, a lower bound with each
  epoch's centroid free in the b_c disk keeps Δχ² ≥ 9 (ASSUMPTION). If it does not, S3 depends on the tracer and
  orbit model.
- **Result (derived; same flare as S3 and #172, exploratory):** the convex SOCP bound is ≤ S3's far χ² for every
  a and offset cap (consistent). The model-free Δχ² against S3's best ordinary fit (18.6) is +6.8 (a = 2.1, 3 M),
  0.0 (5 M), −7.5 (7 M) and −12.9 (9 M). No a reaches 9. S3's +23 to +37 therefore needs the traced far-side
  centroid (max 1.6–2.7 M, far inside b_c ≈ 5.2 M).
- A second route for the far-side swept angle (Hamilton's equations, DOP853) matches the tracer to ≤ 3.3e-11 on 12
  rays.
- **Failed approach:** einsteinpy 0.4.0 FANTASY works in Schwarzschild (≤ 1.2e-6) but its fixed step is unstable
  at the SV throat (H → 10⁴; Δφ not converged at step 0.0025).
- **Next:** the far-side image-weight check (magnification by finite differences vs the tracer), then close X1.

## 2026-10-13: W3 MOA-II gb14 (twenty-first field): 0 survivors; combined limit over twenty-one fields
- **Result:** 103 flags, 0 survive; combined Γ₉₅ ≈ 1.2 × 10⁻⁸–7.4 × 10⁻⁸ W3 events per star per year (was
  1.4–7.8 × 10⁻⁸; gb14 tightens every cell by 5–10 %). Details: docs/exotic_limits.md "gb14" and the combined table.
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections. Plan: stream the tar in tracked pre-screen chunks across routine slots,
  then fit, vet, inject (6 chunks), limit, combine.
- Run 1 (cloud, 22:29–22:47Z, `prescreen --procs 4`, `timeout 1080`): chunks 1–16 of 50 tracked (0 errors, CPU 99 %;
  streamed, nothing stored; 16 chunks in 18 min). Per-chunk `wall_time_s` rose 70 → 159 s within the run, the
  overlapping-window artifact noted in TASKS.md.
- Run 2 (cloud, 2026-10-13 00:09–00:46Z, two `prescreen --procs 4` calls, `timeout 1560` then `600`): chunks 17–45
  tracked (0 errors, CPU 99 % until the last minutes). The archive throughput fell from ~65 MB/s to ~0–4 MB/s with
  4 retries near 00:44Z, so chunk 46 did not finish before the timeout. **Next:** `prescreen --procs 4 --chunks 46-50`,
  then merge-prescreen, fit (4 chunks; `.[dev,cloud,mulens]`), merge-chunks, vet, inject (6 chunks), limit, combine.
- Run 3 (cloud, 01:09–01:13Z, `prescreen --procs 4 --chunks 46-50`, `timeout 1500`): throughput back at 68–89 MB/s;
  chunks 46–50 tracked, 0 errors. **Pre-screen complete: 182,302 light curves, 2,066 shape passes, 109 not at a
  shared epoch** (merge ran automatically). Fits (`fit --procs 4 --chunk K/4`, sequential, detached, 01:14–01:42Z):
  **109 fits, 0 errors, 103 flags** (28/24/25/26 per chunk; 317–552 s each). `vet --procs 4` (01:42–01:45Z):
  **0 of 103 survive** (`results/w3_moa/vetting_gb14.json`). Quiet χ²/dof 95th percentile 3.37; CDS XMatch worked
  (Gaia DR3 RP for 55 / 109). Leading failures: exotic_in_domain 97, feature_bracketed 88, exotic_chi2_cap 78,
  repeated_deficit 47. Contact sheet inspected: box and eclipse dips, slow variables, noisy flat curves; caustic
  spikes only in the models. **Next:** `inject --procs 4 --chunk K/6` (6 chunks, ~18 min each), `merge-inject --n 6`,
  `limit`, `combine`, then docs/exotic_limits.md and the PR.
- Run 4 (cloud, 02:08Z–, session 01BiV92m): fresh clone, so `merge-prescreen` and `merge-chunks --n 4` first
  (the first `inject` calls failed in 2 s on the missing `prescreen_gb14.ecsv`; no output written). Injection chunks
  (`inject --procs 4 --chunk K/6`, sequential, detached): 1/6 367 in 641 s, 0 errors, W3 333 → 48 flagged → 22
  recovered, PSPL 0 / 34; 2/6 367 in 479 s, 0 errors, W3 333 → 28 → 17, PSPL 0 / 34.
  3/6 367 in 497 s, 0 errors, W3 334 → 28 → 10, PSPL 0 / 33; 4/6 367 in 617 s, 0 errors, W3 334 → 41 → 23,
  PSPL 0 / 33. Chunks 1–4 together: W3 1,334 → 145 flagged → 72 recovered; PSPL 0 / 134 flagged. Chunk 5 was
  stopped at the 40-min mark (nothing written). **Next:** `merge-prescreen`, `merge-chunks --n 4` (fresh clone),
  `inject --procs 4 --chunk 5/6` and `6/6`, `merge-inject --n 6`, `limit`, `combine`, docs/exotic_limits.md, PR ready.
- Run 5 (cloud, 04:10–04:45Z, session 01B15J5c): `merge-prescreen`, `merge-chunks --n 4`, injection chunks 5/6 (366 in
  496 s, 0 errors, W3 333 → 31 flagged → 12 recovered, PSPL 0 / 33) and 6/6 (366 in 449 s, 0 errors, W3 333 → 30 → 13,
  PSPL 0 / 33). All six: W3 2,000 → 206 flagged → 97 recovered (47 %); PSPL 0 / 200 flagged. `limit` first failed:
  the tracked `results/w3_moa/vetting_gb14.json` is the summary, without the `chain` stamp `limit` checks, and the
  full record lived only in run 3's `data/derived/`. Re-ran `vet --procs 4` (~3 min): 0 survivors, funnel identical
  to run 3. Contact sheet re-inspected: same picture. gb14 limits 1.3 × 10⁻⁷–1.4 × 10⁻⁶ per cell; `combine` over 21
  fields. MOA-II is now complete except gb13 (#145, owner). **Next (W3):** gb13 after the owner's decision; another
  MOA-II-like field moves the combined limit by ≲ 10 %, so new W3 coverage should come from a new survey.

## 2026-10-13: Trial tally covers every run (trial-2026-10-13.1)
- Acceptance check of D-083:
  - The cloud routine run of 23:10Z claimed X1 with `rules: trial-2026-10-12.1 prompt: none`. The routine's own
    prompt text is not updated yet; the owner pastes it.
  - That run passed S1 (#176) and opened S2 (#177).
  - The 00:09Z run worked W3 gb14 and did not log hours, so T1 shares could not be computed.
- Fix: every run appends a tally line, routine searches included; gb14's run back-filled.

## 2026-10-13: X1 S3: the 2018-07-22 GRAVITY flare disfavours the far-side spot under the premises (exploratory)
- New `scripts/x1_s3.py` → `results/x1/s3_avg_fit.json`; `tests/test_x1_s3.py` (exact recovery of injected
  tracks). Input: CDS J/A+A/618/L10 `avg.dat`.
- Astrometric χ² on 20 values (grid then bounded Powell; far side also given η 0.6–1): ordinary 18.6–28.4 (best
  p ≈ 0.14); far a = 2.1–7 M 45–57; a = 9 M 33–37. Δχ² far − ordinary: +23 to +37 (a ≤ 7), +14 (a = 9).
- Static offsets beyond the pre-written 20 µas lower the far χ² slowly (not bracketed); Δχ² ≥ 26 up to 400 µas.
- Input: `data/manifests/x1_gravity_flare.ecsv` (sha256 pinned). Downloaded to `$JWST_ANOMALY_DATA/raw/x1/`
  and deleted after use in cloud sessions.
- Same flare as #172, so this is not independent of the S0 bound. Flux contrast was not testable (one flare, half
  an orbit). Details: `docs/state/units/X1.md`.
- **Next:** X1 S4, a model-free disk-bound fit as an independent check.

## 2026-10-13: X1 S2: no astrometric far-side discriminant; a fragile flux-contrast one at a = 2.1 M (gate passed formally)
- `scripts/x1_tracer.py`: `spot_track` takes sub-Keplerian η and light-travel delays per image. Validated: primary
  delay = Roemer 2R sin i to < 1 % at R = 400 M.
- New `scripts/x1_s2.py` → `results/x1/s2_discriminant.json` (derived, conditional geometry). i = 155°, P = 60 ± 3 min.
  Ordinary: a = 0, η 0.6–1. Far: a ∈ {2.1, 3, 5, 7, 9} M. Both get static light 0–0.5 at 0–20 µas.
- Loop radius: far 2–27 µas vs ordinary 14.5–48 µas. The gaps are ≤ 0.92 × the 9 µas precision (ASSUMPTION), so
  **astrometry does not discriminate.**
- Flux contrast ln(F_max/F_min): far ≤ 0.33 at a = 2.1 vs ordinary ≥ 0.43, i.e. 1.98 × the assumed 0.05 precision;
  0.43 × at a = 3; none above. Peak count: 1 everywhere.
- The pass is fragile. It closes at static fraction 0.56, needs orbital modulation separated from intrinsic flare
  evolution, and holds for a point spot only. Details and the frozen S3 prediction: `docs/state/units/X1.md`.
- Design choice: L is measured about the track's own mean (free centre), because GRAVITY's centre is degenerate
  with the orbit radius.
- **Next:** X1 S3 on `avg.dat` against the frozen prediction, then S4 (independent check of the a = 2.1 contrast).

## 2026-10-12: X1 S1: Simpson–Visser ray tracer validated (gate passed)
- New `scripts/x1_tracer.py` (quadrature in u = 1/R with regularised turning-point and throat endpoints, plus an
  independent ODE route) and `tests/test_x1_tracer.py`; `scripts/wh_farside.py` and its tests copied from #172.
- Checks (`results/x1/s1_checks.json`, derived): Schwarzschild deflection vs Darwin ≤ 4e-15; b_c(a) by ODE rays 4.8e-7;
  swept angles (far side, and near side above b_c) quadrature vs ODE ≤ 8e-11. Numbers and limits: `docs/state/units/X1.md`.
- Finding for S2: GRAVITY 2023 App. A's r_o = R + 1 M is the primary image (−0.05 M face-on in our tracer); the
  all-light centroid is ~0.6 M smaller, so the ordinary model must be traced, not (R + 1) θ_g. Far-side spots at
  R = 9 M give centroid radii ≈ 4–14 µas and 2.6–17 % of the near-side flux (a = 2.1–7 M).
- Failed approaches: weighting images by b|db/dΦ|/sin γ alone (it omits 1/|cos α_e| and zeroes the image at the
  fold where the ray is tangent at the emitter); a uniform b grid misses roots next to the fold (now refined).
- **Next:** X1 S2 (state file "Next action").

## 2026-10-12: Exploration trial adopted (D-083): split WIP counters, pending index, unit state files; X1 F0 done
- The owner approved #174. New files: `docs/state/trial.md` (rules T1–T6, version trial-2026-10-12.1, weekly
  tally, ledger), `docs/state/pending.md` (provisional conclusions of open needs-human PRs) and
  `docs/state/units/X1.md`.
- Changed: research-cycle step 1 (trial dispatch) and step 3 (two WIP counters), the CLAUDE.md WIP paragraph,
  TASKS.md (trial section; S1 "done; do not redo") and `docs/cloud-routine-prompt.md` (prompt version 2026-10-12.1).
- **The routine's own prompt text is not updated from a session.** The repository files above take effect on the
  routine's next run, because it reads them on every run.
- X1 F0 feasibility: see the unit file.

## 2026-10-12: W3 MOA-II gb10 (twentieth field): 0 survivors; combined limit over twenty fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections. gb10 is a 220.9 GB tar, streamed (nothing stored) in 52 tracked
  pre-screen chunks over three cloud runs (16:10–18:13Z), then fits, vetting and injections over four more.
- Pre-screen: **181,820 light curves, 1,469 shape passes, 108 not at a shared epoch**; 0 errors. Run 2 did 20 chunks
  in ~30 min, but CPU fell from 99 % to 51–88 % for chunks 42–49 (below the 70 % rule: an I/O stall, recovered at the
  next run). The tracked per-chunk `wall_time_s` / `mb_per_s` overstate the stall: each chunk's clock starts at its
  first finished segment, so the windows overlap (follow-up in TASKS.md).
- Fits: 108, 0 errors, **101 flags**. `vet --procs 4`: **0 of 101 survive** (`results/w3_moa/vetting_gb10.json`;
  reproduced exactly by run 7). Quiet χ²/dof 95th percentile 3.73; CDS XMatch worked (Gaia DR3 RP for 63 / 108).
  Contact sheet inspected: box and eclipse dips, variables, noisy flat curves; caustic spikes only in the models.
- Injections (six tracked chunks, 0 errors): **W3 2,000 → 209 flagged → 99 recovered** (47 % of flagged kept by
  vetting); PSPL controls 0 / 200 flagged. gb10 limits (`results/w3_moa/limits_gb10.ecsv`; N_s = 2.15 × 10⁷,
  Nunota et al. 2024 Table 1, 70/80 subfields): Γ₉₅ ≈ 1.7 × 10⁻⁷–3.3 × 10⁻⁶ per star per year; both t_E = 300 d
  cells rest on 1 recovery, t_E = 3 d, ρ = 0.01 on 2.
- **Combined over twenty fields:** Γ₉₅ ≈ 1.4 × 10⁻⁸–7.8 × 10⁻⁸ per star per year (nineteen fields: 1.5 × 10⁻⁸–
  8.0 × 10⁻⁸); gb10 holds 6.4 % of the stars and tightens the cells by 2–9 %; counting uncertainty 6–15 %; max field
  share 0.204 (gb9, t_E = 300 d, ρ = 0.01). Details: docs/exotic_limits.md "W3 in MOA-II".
- Failed approaches: a `while pgrep -f "chunk 3/4"` wait loop matches its own command line and never exits (wait on a
  PID or an output file); a fresh venv needs the `mulens` extra before `fit`; run 7 ran `vet --procs 4` beside
  `inject --procs 4` on 4 cores (oversubscribed, against scripts/CLAUDE.md; both finished, avoid it).
- **Next:** gb13 waits on the owner (#145); then gb14, the last large Nunota et al. 2024 field (TASKS.md).

## 2026-10-12: W3 MOA-II gb9 (nineteenth field): 0 survivors; combined limit over nineteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections. Run 1 (cloud, 07:35Z): tracked pre-screen chunks only.
- Run 1 (cloud, 07:35–07:47Z): pre-screen chunks 1–13 of 101 tracked (~65–120 s per chunk on 4 procs, CPU 99 %,
  35–64 MB/s; streamed, nothing stored). The run hit its time limit during chunk 14, which reruns.
- Run 2 (cloud, 08:12–08:44Z, `prescreen --procs 4 --chunks 14-101`): chunks 14–50 tracked (37 chunks, 0 errors,
  0 retries, mean 117 s per chunk wall, 30–82 MB/s); stopped by PID at the slot's end (chunk 51 reruns).
- Run 3 (cloud, 09:10–09:40Z, `prescreen --procs 4 --chunks 51-101`): chunks 51–70 tracked (20 chunks, 0 errors,
  at most 1 retry, mean 141 s per chunk wall, ~40–50 MB/s, CPU 99 %); stopped by `timeout` at the slot's end
  (chunk 71 reruns).
- Run 4 (cloud, 10:10–10:39Z, `prescreen --procs 4 --chunks 71-101`): chunks 71–89 tracked (19 chunks, 0 errors,
  at most 1 retry, mean 131 s per chunk wall, ~45–50 MB/s, CPU 99 %); stopped by `timeout` at the slot's end
  (chunk 90 reruns).
- Run 5 (cloud, 11:13–11:24Z, `prescreen --procs 4 --chunks 90-101`): chunks 90–101 tracked (12 chunks, 0 errors,
  0 retries, mean 60 s per chunk wall, ~65–78 MB/s, CPU 99 %); the pre-screen is complete: **237,123 light curves,
  2,363 shape passes, 111 not at a shared epoch** (to fit; gb5 had 126). Fits (`fit --procs 4 --chunk K/4`):
  chunk 1/4 28 fits, 0 errors, 28 flags, 466 s; chunk 2/4 28 / 0 / 28, 547 s; chunk 3/4 28 / 0 / 28, 585 s (run 5 ended 11:53Z).
- Run 6 (cloud, 12:20–13:25Z): `merge-prescreen` (a fresh clone needs it before `fit`), fit chunk 4/4: 27 fits,
  0 errors, 25 flags, 1,074 s; `merge-chunks --n 4`: 111 fits, **109 flags**. `vet --procs 4`: **0 of 109 flags
  survive** (`results/w3_moa/vetting_gb9.json`); 100 / 109 took 21 s, the last 9 held one worker for ~20 min.
  Quiet χ²/dof 95th percentile 3.42 (1,927 quiet curves); CDS XMatch worked (Gaia DR3 RP for 61 / 111). Contact sheet
  inspected: box and eclipse dips, variables, noisy flat curves; caustic spikes only in the models.
  Failed approach: `photometry.fetch_catalog` (urllib) got the 97 MB MOA `metadata.ipac.tar.gz` truncated twice
  (different sha256 each time); `curl -C - --retry 3` into `$JWST_ANOMALY_DATA/cache/external/b339ec176933_metadata.ipac.tar.gz`
  fetched it intact on the first try.
- Run 7 (cloud, 13:24–14:10Z; started before run 6's late push): `vet --procs 4` reproduced the tracked record
  exactly (same funnel, 0 / 109). The slow flag is gb9-R-10-3-499239 (ΔBIC −413, PSPL t_E ≈ 888 d, 25k epochs):
  ~16 min in the binary-lens fit (py-spy: VBBL over every epoch, since the ±3 t_E window spans the whole light
  curve); it passes binary source and binary lens (ΔBIC −378) and fails `exotic_feature_sampled` (11 epochs on
  2 nights inside the feature). `vet` now logs each flag's id, so a stall names its flag.
- Injection chunk 1/6 (`--procs 3` beside the slow vet): 367 in 1,234 s, 0 errors; W3 333 → 35 flagged →
  **18 recovered**; PSPL 0 / 34 flagged. Chunk 2/6 (`--procs 4`): 367 in 502 s, 0 errors; W3 333 → 23 → **8**;
  PSPL 0 / 34.
- Run 8 (cloud, 14:19Z–): `merge-prescreen`, `merge-chunks --n 4` (111 fits). Injection chunk 3/6 (`--procs 4`):
  367 in 1,097 s, 0 errors; W3 334 → 33 → **16**; PSPL 0 / 33. Chunk 4/6: 367 in 681 s, 0 errors; W3 334 → 29 →
  **12**; PSPL 0 / 33. Chunk 5/6 was started at 14:51Z and stopped at the slot's end (reruns). Chunks 1–4 so far:
  W3 1,334 → 120 flagged → 54 recovered; PSPL 0 / 134.
- Run 9 (cloud, 15:10–15:50Z): `merge-prescreen`, `merge-chunks --n 4`. Injection chunk 5/6: 366 in 768 s, 0 errors;
  W3 333 → 29 → **12**; PSPL 0 / 33. Chunk 6/6: 366 in 556 s, 0 errors. All six: **W3 2,000 → 178 flagged → 81
  recovered** (46 % of flagged kept by vetting); PSPL controls 0 / 200 flagged. `limit` needs the full derived
  vetting record, which a fresh clone lacks, so `vet --procs 4` ran a third time (770 s, the slow flag last):
  identical record, 0 / 109.
- gb9 limits (`results/w3_moa/limits_gb9.ecsv`; N_s = 3.33 × 10⁷, Nunota et al. 2024 Table 1): Γ₉₅ ≈ 1.4 × 10⁻⁷–
  1.05 × 10⁻⁶ per star per year; the t_E = 300 d, ρ = 0.1 cell rests on 2 recoveries.
- **Combined over nineteen fields:** Γ₉₅ ≈ 1.5 × 10⁻⁸–8.0 × 10⁻⁸ per star per year (eighteen fields:
  1.5 × 10⁻⁸–8.6 × 10⁻⁸); gb9 holds 11 % of the stars and tightens the cells by 6–21 %; max field share 0.21 (gb9,
  t_E = 300 d, ρ = 0.01, 8 recoveries) (`results/w3_moa/limits_combined.ecsv`, docs/exotic_limits.md).
- Failed approach: `limit` on a fresh clone stops on the missing derived `vetting_gb9.json`; the tracked record
  lacks the `chain` and `fit_errors` keys `limit` checks, so a field finished across runs re-runs `vet` before `limit`
  (budget ~15 min here for gb9's slow binary-lens flag).
- **Next:** gb13 after the owner decides #145; then gb10, gb14.
## 2026-10-12: W3 MOA-II gb6 (eighteenth field): 0 survivors; combined limit over eighteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections. gb6 is small (7.7 GB tar). Stacked on `claude/w3-moa-gb5` (#168).
- Run 1 (cloud, 05:35–05:42Z): pre-screen 2 tracked chunks in 111 s (0 errors): **35,948 light curves, 800 shape
  passes, 32 not at a shared epoch**. Fit chunk 1/1: 32 fits, 0 errors, 32 flags, 118 s. `vet`: **0 of 32 flags
  survive** (`results/w3_moa/vetting_gb6.json`); CDS XMatch worked (Gaia DR3 RP for 29 / 32). The quiet χ²/dof 95th
  percentile is 5.5, against 2.1–2.6 in gb4 and gb5 (a noisier small field; the χ² cap scales with it). Contact sheet
  inspected: box and eclipse dips, single low points, variables; caustic spikes only in the models.
- Run 2 (cloud, 06:13–06:40Z): `merge-prescreen`, `merge-chunks --n 1`, `vet` reproduced the tracked record (0 / 32,
  identical funnel). Injections in four tracked chunks of 550 (0 errors, ~270–355 s each, ~2 per s: gb6's small
  carrier set is fast): W3 2,000 → 135 flagged → **80 recovered** (59 %); PSPL controls 0 / 200 flagged.
- gb6 limits (`results/w3_moa/limits_gb6.ecsv`): Γ₉₅ ≈ 8.0 × 10⁻⁷–1.0 × 10⁻⁵ per star per year. gb6 is not in
  Nunota et al. 2024 Table 1, so N_s = 6.76 × 10⁶ comes from the Cut-0 object model (ASSUMPTION, as for gb22). The
  t_E = 3 d, ρ = 0.01 cell rests on 1 recovery.
- **Combined over eighteen fields:** Γ₉₅ ≈ 1.5 × 10⁻⁸–8.6 × 10⁻⁸ per star per year (seventeen fields:
  1.6 × 10⁻⁸–9.0 × 10⁻⁸); gb6 holds 2.4 % of the stars and moves the cells by 0–5 %; max field share 0.17
  (`results/w3_moa/limits_combined.ecsv`, docs/exotic_limits.md).
- Failed approach: a `setsid nohup ... &` queue started from a cloud Bash call died when the call returned (after
  `merge-chunks`, during `vet`). Use the harness's background task (`run_in_background`) for long queues there.
- **Next:** gb13 after the owner decides #145; then gb9, gb10, gb14. This PR is stacked on #168, #165 and #160:
  merge those first.

## 2026-10-11: W3 MOA-II gb5 (seventeenth field): 0 survivors; combined limit over seventeen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections.
- gb5 is the largest field so far: **119 pre-screen chunks** of 4 GiB (~485 GB streamed, never stored; gb4 had 66).
  Run 1 (cloud, 22:11–22:41Z, `prescreen --procs 4`): chunks 1–21 tracked in `results/w3_moa/prescreen/`
  (46,883 tar members, 0 errors), ~80–90 s per chunk CPU-bound at 99 % (chunk 21: 216 s, slower archive reads).
  At this rate the pre-screen needs ~3 more routine runs; then fit (chunked by hand if > ~60 passes), vet, inject
  in chunks (`inject --chunk K/N`, from #165), limit, combine.
- Run 2 (cloud, 23:13–23:46Z, same command, `--chunks 22-119`): chunks 22–61 tracked (40 chunks, 0 errors,
  mean 120 s per chunk wall, 78 s when archive reads are fast); stopped by PID at the slot's end.
- Run 3 (cloud, 00:10–00:44Z, `--chunks 62-119`): chunks 62–93 tracked (32 chunks, 0 errors, mean 101 s per
  chunk wall); stopped by PID at the slot's end.
- Run 4 (cloud, 01:09–01:34Z, `--chunks 94-119`): chunks 94–119 tracked (26 chunks, 0 errors, ~60–90 s per chunk);
  the pre-screen is complete: **259,556 light curves, 1,802 shape passes, 126 not at a shared epoch** (to fit; gb4
  had 118). A fresh clone needs `pip install -e '.[mulens]'` for `fit`.
- Fit chunk 1/4 (cloud, 01:35–01:47Z): 32 fits, 0 errors, 31 flags, 699 s (`results/w3_moa/fits_gb5_chunk1of4.ecsv.gz`).
- Fit chunk 2/4 (cloud, 02:11–02:30Z): 32 fits, 0 errors, 27 flags, 1,131 s (`results/w3_moa/fits_gb5_chunk2of4.ecsv.gz`).
- Fit chunk 3/4 (cloud, 02:30–02:48Z): 31 fits, 0 errors, 27 flags, 1,060 s (`results/w3_moa/fits_gb5_chunk3of4.ecsv.gz`);
  chunk 4/4 was started and stopped unfinished at the slot's end.
- Fit chunk 4/4 (cloud, 03:10–03:27Z): 31 fits, 0 errors, 27 flags, 1,014 s. `merge-chunks --n 4` (126 fits),
  `vet`: **0 of 112 flags survive** (`results/w3_moa/vetting_gb5.json`); CDS XMatch worked (Gaia DR3 RP for 67 / 126).
  Contact sheet inspected: variables, box and eclipse dips, slow trends; caustic spikes only in the models.
- Merged `claude/w3-moa-gb4` (#165, itself stacked on #160) into this branch for `inject --chunk K/N`, so `combine`
  will cover seventeen fields. gb5 injections use 6 chunks (~370 each, fits one routine slot).
- Injection chunk 1/6 (cloud, 03:32–03:43Z): 367 in 612 s (0.60 per s), 0 errors; W3 333 → 25 flagged → 8 recovered;
  PSPL controls 0 / 34 flagged.
- Injection chunk 2/6 (cloud, 03:44–04:00Z): 367 in 985 s, 0 errors; W3 333 → 21 flagged → 11 recovered; PSPL 0 / 34.
- Injection chunk 3/6 (cloud, 04:16–04:34Z): 367 in 955 s, 0 errors; W3 334 → 26 flagged → 13 recovered; PSPL 0 / 33.
- Injection chunk 4/6 (cloud, 04:34–04:49Z): 367 in 881 s, 0 errors; W3 334 → 23 flagged → 12 recovered; PSPL 0 / 33.
- Injection chunks 5/6 and 6/6 (cloud, 05:10–05:31Z): 366 each in 485 s and 659 s, 0 errors; W3 333 → 26 → 9 and
  333 → 32 → 14 recovered; PSPL 0 / 33 each. Total: W3 2,000 → 153 flagged → 67 recovered (44 %); PSPL 0 / 200.
- `vet` re-run on the fresh clone reproduced the tracked record (0 / 112 survive, identical funnel).
- gb5 limits (`results/w3_moa/limits_gb5.ecsv`): Γ₉₅ ≈ 1.8 × 10⁻⁷–1.2 × 10⁻⁶ per star per year
  (N_s = 2.91 × 10⁷, 65 / 80 subfields); the weakest cells (t_E = 3 d, ρ = 0.01 and t_E = 300 d, ρ = 0.1) rest on
  2 recoveries each.
- **Combined over seventeen fields:** Γ₉₅ ≈ 1.6 × 10⁻⁸–9.0 × 10⁻⁸ per star per year (sixteen fields:
  1.7 × 10⁻⁸–9.8 × 10⁻⁸); max field share 0.17 (`results/w3_moa/limits_combined.ecsv`, docs/exotic_limits.md).
- **Next:** gb13 after the owner decides #145; then gb6, gb9, gb10, gb14 (chunked fits and injections). This PR is
  stacked on #165 and #160: merge those first.

## 2026-10-11: W3 MOA-II gb4 (sixteenth field): 0 survivors; combined limit over sixteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1; a survivor with caustic spikes in the data
  goes to `/vet-candidate` before injections.
- gb4 is the largest field so far: 66 pre-screen chunks of 4 GiB (~265 GB streamed, never stored). Run 1 (cloud,
  15:08–15:43Z, `prescreen --procs 4`): chunks 1–35 tracked in `results/w3_moa/prescreen/` (~112k light curves,
  ~57 per s, ~1 chunk per min, CPU-bound at 99 %).
- Run 2 (cloud, 16:10–16:50Z, `prescreen --procs 4 --chunks 36-66`): chunks 36–66 tracked (94,639 light curves in
  2,252 s, ~42 per s). Pre-screen complete: **205,886 light curves, 2,350 shape passes, 118 not at a shared epoch**
  (gb3: 75 of 167k), so the fit stage has ~1.6× gb3's work (~55 min at 4 procs).
- Run 3 (cloud, 17:12–17:45Z): `fit --procs 4 --chunk 1/2` tracked (`results/w3_moa/fits_gb4_chunk1of2.ecsv.gz`):
  59 fits in 1,727 s, 0 errors, 57 flags. `run-field` would fit all 118 passes as one chunk (`FITS_PER_CHUNK` = 120,
  ~55 min, past a routine slot), so the fit is split in two by hand.
- Run 4 (cloud, 18:08–18:31Z): `fit --procs 4 --chunk 2/2` tracked (`results/w3_moa/fits_gb4_chunk2of2.ecsv.gz`):
  59 fits in 932 s, 0 errors, 57 flags; `merge-chunks --n 2` (118 fits), `vet`: **0 of 114 flags survive**
  (`results/w3_moa/vetting_gb4.json`). CDS XMatch worked (Gaia DR3 RP for 67 / 118). Contact sheet inspected: box and
  eclipse dips, variables and slow trends; caustic spikes only in the models. The first fit attempt stopped on a
  truncated `metadata.ipac.tar.gz` download (sha256 mismatch, same content-length upstream); the retry was clean.
- Run 5 (cloud, 19:07–19:45Z): `inject` is now chunked and resumable (`inject --chunk K/N`, `merge-inject --n N`;
  tracked `results/w3_moa/injections_<F>_chunkKofN.ecsv.gz`, each carrying a SHA-256 of the seeded job list, so a
  re-merged pre-screen cannot mix runs; `run-field` resumes the chunks; a chunk reads only its own carriers, 240 of
  287). The seeded job list and the outcome per injection are unchanged; only the row order (now by job index) and the
  new `inj` column differ. Chunk 1/4 tracked: 550 injections in 1,352 s (0.41 per s), 0 errors; W3 500 → 47 flagged
  → 28 recovered; PSPL controls 0 / 50 flagged.
- Failed approach: `pkill -f` on the injection also killed the harness shell that ran it (scripts/CLAUDE.md warns);
  the first chunk-1 start was lost, ~3 min.
- Run 6 (cloud, 20:08–20:58Z): chunk 2/4 tracked: 550 injections on 246 carriers in 878 s (0.63 per s), 0 errors;
  W3 500 → 51 flagged → 23 recovered; PSPL controls 0 / 50 flagged. A fresh clone needs `merge-prescreen` before
  `inject` (it reads `data/derived/w3_moa/prescreen_gb4.ecsv`), and the `metadata.ipac.tar.gz` download was truncated
  once more (sha256 mismatch; the retry was clean).
- Failed approach: a wait loop `while pgrep -f "<inject command>"` never ends, because the pattern also matches the
  waiting shell's own command line; it held the run ~25 min past the chunk's end. Wait on the PID (`wait` or
  `kill -0 <pid>`) instead.
- Run 7 (cloud, 21:08–22:25Z): chunks 3/4 (1,746 s) and 4/4 (1,828 s), 0 errors; W3 500 → 52 / 57 flagged → 28 / 28
  recovered; PSPL controls 0 / 50 flagged each. `merge-inject --n 4` (2,200 injections on 287 carriers). `limit` needs
  the full `vetting_gb4.json`, which a fresh clone lacks (only the compact record is tracked), so `merge-chunks --n 2`
  and `vet` were re-run: **0 of 114 survive** again, and the regenerated compact record is byte-identical.
- gb4 limits (`results/w3_moa/limits_gb4.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 1.7 × 10⁻⁷–9.0 × 10⁻⁷ per star per year
  (N_s = 2.60 × 10⁷); vetting keeps 107 / 207 flagged W3 injections; the t_E = 300 d cells rest on 3 / 4 recoveries.
  **Combined, sixteen fields: Γ₉₅ ≈ 1.7 × 10⁻⁸–9.8 × 10⁻⁸** (was 1.9 × 10⁻⁸–1.1 × 10⁻⁷ over fifteen; max field share
  0.19). This branch merges `claude/w3-moa-gb3` (#160) so the combine includes gb3: merge #160 first.
- Failed approach: the venv lacked the `mulens` extra, so the first `inject` exited at once; install
  `.[dev,cloud,mulens]` on a fresh clone.
- `/code-review` (2026-10-12) fixes in the chunk resume: a tracked chunk is reused or merged only if it has no
  failed injection and matches the current job list (SHA-256) and baseline χ² calibration; `merge-inject` now checks
  the current pre-screen too, and `run-field` resumes with the chunks' own seed, sampling and carrier count instead
  of the defaults. The tracked gb4 chunks pass the new checks (`merge-inject --n 4`: 2,200 injections).
- **Next:** gb13 after the owner decides #145; then gb5, gb6, gb9, gb10, gb14 with chunked fits and injections
  (a fresh clone needs `merge-prescreen` and, before `limit`, `merge-chunks` + `vet`).

## 2026-10-11: W3 MOA-II gb3 (fifteenth field): 0 survivors; combined limit over fifteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1. A survivor with caustic spikes in the data
  would have gone to `/vet-candidate` before injections.
- Four cloud runs. Pre-screen (`prescreen --procs 4`, chunks 1–30, then 31–50): 167,431 light curves, 1,797 shape
  passes, 75 not at a shared epoch. `run-field --procs 4` (takeover 12:11Z) reused the pre-screen chunks, refit the 75
  passes in 2,070 s (0 errors, 72 flags), vetted (**0 survive**, `results/w3_moa/vetting_gb3.json`, same as the
  earlier vet) and ran 2,200 injections in 6,430 s (~0.34 per s; chain 8,885 s). CDS XMatch worked (Gaia DR3 RP for
  52 / 72). Contact sheet inspected: box and eclipse dips, variables, slow trends; caustic spikes only in the models.
- Limits (`results/w3_moa/limits_gb3.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 1.5 × 10⁻⁷–1.5 × 10⁻⁶ per star per year
  (N_s = 2.27 × 10⁷); the t_E = 300 d cells rest on 2 recoveries each. **Combined, fifteen fields: Γ₉₅ ≈ 1.9 × 10⁻⁸–
  1.1 × 10⁻⁷** (was 2.1 × 10⁻⁸–1.2 × 10⁻⁷; max field share 0.19).
- Failed approach: the earlier run's tracked fit chunk (98a6aac) carried the default `w3_microlensing` bounds
  (t_E ≤ 5,000 d, log ρ ≤ 0) in its header, not `MOA_FIT_BOUNDS`, so `run-field` did not reuse it and refit (1a4689c).
  Vetting is unchanged. Run fits through the `w3_moa.py` CLI, which sets the MOA bounds in `main`.
- Timing: injections ran at ~0.34 per s on 4 procs (gb8: 0.77 per s), so a 167k-curve field needs ~110 min for
  injections alone. `inject` still writes only at the end (gb8 entry).
- **Next:** gb13 after the owner decides #145; then gb4–gb6, gb9, gb10, gb14.

## 2026-10-11: W3 MOA-II gb8 (fourteenth field): 0 survivors; combined limit over fourteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1. A survivor with caustic spikes in the data
  would have gone to `/vet-candidate` before injections.
- `run-field --procs 4` (cloud), split across three runs: 120,726 light curves streamed in 1,068 s (19 tracked
  pre-screen chunks; 2,256 shape passes, 77 off shared epochs); 77 fits in 675 s, 0 errors, 73 flags; **0 survive**
  (`results/w3_moa/vetting_gb8.json`, reproduced by the third run's re-vet). CDS XMatch worked (Gaia DR3 RP for
  43 / 73). Contact sheet inspected: variables, box and eclipse dips, slow trends; caustic spikes only in the models.
- Injections (2,200 on 267 carriers) in 2,876 s (third run; the second run's were lost when it ended mid-run). Limits
  (`results/w3_moa/limits_gb8.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 1.7 × 10⁻⁷–1.0 × 10⁻⁶ per star per year
  (N_s = 2.23 × 10⁷); the t_E = 300 d cells rest on 3 recoveries each. **Combined, fourteen fields: Γ₉₅ ≈ 2.1 × 10⁻⁸–
  1.2 × 10⁻⁷** (was 2.4 × 10⁻⁸–1.4 × 10⁻⁷; max field share 0.19).
- Failed approach: a takeover run that starts injections near the end of its slot loses them, because `inject`
  writes only at the end. Start injections at the top of a run, or make `inject` chunked and resumable like `fit`.
- **Next:** gb13 after the owner decides #145; then gb3–gb6, gb9, gb10, gb14.

## 2026-10-11: W3 MOA-II gb1 (thirteenth field): 0 survivors; combined limit over thirteen fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1 and a finite limit in every cell. A
  survivor with caustic spikes in the data would have stopped injections and gone to `/vet-candidate`.
- `run-field --procs 4` (cloud): 70.1 GB streamed in 1,249 s (109,715 light curves; 1,619 shape passes, 51 off shared
  epochs); 51 fits in 590 s, 48 flags; **0 survive**; 2,200 injections in 2,982 s; chain 4,932 s. Contact sheet
  inspected: variables, box dips, one long trend; caustic spikes only in the models. CDS XMatch worked (RP for 30 / 48).
- Limits (`results/w3_moa/limits_gb1.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 1.7 × 10⁻⁷–1.7 × 10⁻⁶ per star per year
  (N_s = 2.10 × 10⁷); the t_E = 300 d cells rest on 2 recoveries each. **Combined, thirteen fields: Γ₉₅ ≈ 2.4 × 10⁻⁸–
  1.4 × 10⁻⁷** (was 2.8 × 10⁻⁸–1.5 × 10⁻⁷; max field share 0.21, gb1 at t_E = 3 d, ρ = 0.01).
- Timing: injections ran at ~0.5–1 per s (gb2: ~1.3 per s), so a 70-GB field needs ~85 min, past one routine slot.
- **Next:** gb8 (78 GB; start it at the top of a run or split stages across runs: pre-screen chunks and fits are
  tracked and reused), `combine`; gb13 waits on the owner (#145).

## 2026-10-11: W3 short events (t_E = 3 d): `eclipse_dip` losses are unsampled spikes; the `jackknife_nights` share is undecided (D-082)
- Hypothesis: sparse sampling leaves the caustic spikes on few nights, so genuine peak-dip-peak signals fail as
  ordinary dips. If failed injections had well-sampled spikes, the rule would be the loss.
- Frozen sample: 2,000 t_E = 3 d W3 injections, production chain, gb12 carriers, seed 3003 (846 s on 4 cores).
  dev / validation are assigned by a SHA-256 of each injection's inputs. Flagged → recovered: dev 57 → 21
  (0.37, 95 % 0.24–0.51); validation 61 → 27 (0.44), read for the baseline only.
- Dev: 11 / 12 `eclipse_dip` losses have ≤ 1 spike night, so they are indistinguishable from a flat dip in the
  data. The `jackknife_nights` losses (14) and the recoveries (21) overlap in spike nights, so the proxy cannot
  attribute that loss. Stage 2 must record the jackknife's own feature nights.
- **Failed approach (rule):** a split keyed on the row index is not frozen. `run_inject` writes rows in pool
  completion order, so slow (flagged) injections collect late (`/code-review`; flagged 72/46, p ≈ 0.02). Key a
  split on each injection's inputs. The first draft's "≤ 8 % rule-attributable" bound is withdrawn.
- Injection profile (`docs/audits/2026-10-10-acceleration-v2.md`, V2.1 priority 2): 97 % of injection CPU is
  fitting and vetting of the pre-screen passes (median 18.6 s each); the finite-source integrand is 46 % of that.
  Data reuse, vectorized injection and caching cannot gain more than ~3 %.
- **Next:** stage 2 of the short-event study (re-vet the dev flags with the jackknife details recorded; then a
  night-robust likelihood term; FP check on real flags and PSPL controls; one validation run); a compiled W3
  finite-source integrand with an identical-outcome test on fixed injections.

## 2026-10-10: W3 MOA-II gb2 (twelfth field): 0 survivors; combined limit over twelve fields
- Hypothesis before running: 0 survivors under CHAIN_VERSION 2026-10-10.1 and a finite limit in every cell. A
  survivor that held up on the contact sheet would have stopped injections and gone to `/vet-candidate`.
- `run-field --procs 4` (cloud): 60.5 GB streamed in 774 s (95,624 light curves; 2,189 shape passes, 61 off shared
  epochs); 61 fits in 291 s, 60 flags; **0 survive**; 2,200 injections; chain 1,754 s. Contact sheet inspected: box
  dips, variables, sparse few-night dips, caustic spikes only in the models. CDS XMatch worked (RP for 43 / 60).
- Limits (`results/w3_moa/limits_gb2.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.1 × 10⁻⁷–9.9 × 10⁻⁷ per star per
  year (N_s = 1.76 × 10⁷); every cell has ≥ 4 recoveries. **Combined, twelve fields: Γ₉₅ ≈ 2.8 × 10⁻⁸–1.5 × 10⁻⁷**
  (was 3.2 × 10⁻⁸–1.8 × 10⁻⁷; max field share ≤ 0.20).
- Failed approach (cloud I/O): `metadata.ipac.tar.gz` (97 MB) came back truncated twice through `urllib` (two
  different wrong sha256 values); one `curl -C - --retry 3` into `data/raw/moa/b339ec176933_metadata.ipac.tar.gz`
  gave the pinned file. Pre-fetch it that way before `run-field` in a fresh cloud session.
- **Next:** gb1 (70 GB) and gb8 (78 GB), `combine` after each; gb13 waits on the owner (#145).

## 2026-10-10: Neutrino Frontier benchmark 1 reproduced: SkyLLH TXS 0506+056 2014–15 box on IceTracks-DR2
- Hypothesis before running: SkyLLH 26.1.0 on IC86_IV with the Table 6 box gives n̂s ≈ 12.7, γ̂ ≈ 2.3
  (arXiv:2605.19040 section 5). A miss by > 1 event or > 0.1 in γ (ASSUMPTION) would mean our DR2 handling is wrong.
- `scripts/nf_txs_benchmark.py` (D-080): the printed window (MJD 56927.5–57112.5) gives n̂s = 11.1, γ̂ = 2.22, TS = 20.3
  under both IRF versions, 1.6 events short. Table 6 rounds T0 and ΔT to whole days, and an on-source event
  (MJD 57112.653, 0.38° from TXS, σ = 0.20°) lies 0.15 d past the printed stop. With both edges snapped to the
  on-source events (56927.860–57112.653: T0 = 57020.26, ΔT = 184.8 d) the fit gives **n̂s = 12.72, γ̂ = 2.26, TS = 23.0**
  (Dataverse 1.0 IRFs, as in the paper), or 12.75 / 2.26 with the ≥ 2.0 IRFs. Paper: 12.7 / 2.3 (SkyLLH), 12.56 / 2.26
  (internal tools). **Reproduced**, with a post hoc window rule (D-080): it shows the paper's box ends on these
  events; it is not a blind test.
- Fixed-window background (v2 IRFs, SkyLLH scrambles, 50,000 trials per window): 0 trials reach the observed TS, p < 2 × 10⁻⁵
  (half-χ²₂ Wilks: 2 × 10⁻⁵ / 5 × 10⁻⁶). This is a p-value for a fixed window, not the paper's free-window pre-trial
  p (4.18 × 10⁻³). It is not a new result.
- Failed approaches: multi-season time-dependent fits (SkyLLH supports one dataset only; the box is inside IC86_IV
  anyway). `pkill -f <script>` killed the waiting shell itself, as scripts/CLAUDE.md warns.
- Disk: about 1.4 GB of IRFs streamed, sha256-checked (`data/manifests/nf_skyllh_dr2.ecsv`) and deleted (`--cleanup`).
- **Next:** time-integrated benchmark (Table 8: TXS 8.8 / 2.0, NGC 1068 80.1 / 3.2; all 14 seasons, 3.4 GB of IRFs,
  cloud only). It is the first SkyLLH check without a free window choice.

## 2026-10-10: W3 MOA-II cloud re-vet of the lenient-reference fields: 0 survivors
- Hypothesis before running: a working Gaia DR3 RP reference only tightens `exotic_in_domain`, so 0 survivors stays.
  A new survivor would have reopened the combined limit.
- `merge-prescreen`, `merge-chunks --n 1`, `vet --procs 4` and `summary` for gb7, gb11, gb16 and gb19–gb22 (41–127 s
  per field; no injections needed: they never used the reference). CDS XMatch worked for every field (RP for
  192 / 276 flags). **0 survivors.** 274 flags fail the same first test as before. gb19-R-1-0-51315 and
  gb20-R-5-5-38429 fail a different ordinary test (another in-domain exotic solution); contact sheets inspected,
  no caustic spikes in the data. The combined limit (below) stands.
- **Next:** gb13 (stopped at 25 / 78 fits), then more Nunota et al. 2024 Table 1 fields, `combine` after each.

## 2026-10-10: W3 MOA-II combined limit over the eleven re-run fields
- Hypothesis before running: `combine` gives a finite limit in every cell, and no single field's few recoveries
  carry a cell (the gb18 t_E = 300 d, ρ = 0.1 cell has 0 / 200). A cell with share near 1 would have meant more
  injections before quoting it.
- `w3_moa.py combine` (`results/w3_moa/limits_combined.ecsv`, docs/exotic_limits.md "Combined limit"): 11 fields,
  0 survivors, Σ N_s ≈ 1.37 × 10⁸ stars, 1.18 × 10⁹ star-years. **Γ₉₅ ≈ 3.2 × 10⁻⁸–1.8 × 10⁻⁷ W3 events per star
  per year** (t_E 3–300 d, ρ 0.01/0.1); best 3.2 × 10⁻⁸ at t_E = 30 d, ρ = 0.01. Injection-counting uncertainty
  8–18 %. New column `max_field_share` (≤ 0.19 everywhere); a zero-efficiency field cell adds no exposure (test).
- Failed approach (coordination): a 60-min-stale claim (#142, no heartbeat during a ~32-min run) was taken over
  while its session was still alive; it merged 5 min later and the duplicate run was stopped. Heartbeat during
  long runs, and re-check the PR before starting a takeover run.
- **Next:** the cloud re-vet of the lenient-reference fields (gb7, gb11, gb16, gb19–gb22); then gb13 and more
  Nunota et al. 2024 fields (re-run `combine` after each).


## 2026-10-10: W3 MOA-II gb18 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors; gb18-R-9-4-24509 (the D-068 chain survivor, a red giant's slow dimming)
  should now fail inside the chain. A survivor that held up on the contact sheet would have changed the plan.
- `run-field --procs 4` in 1,890 s: all 10 pre-screen chunks reused (83,855 light curves, 1,497 shape passes, 70 off
  shared epochs); 70 fits 400 s, 67 flags; 2,200 injections 1,126 s. **0 survive.** gb18-R-9-4-24509 fails
  `slow_dip_seasons` (ΔBIC 8.6). Contact sheet inspected: box dips, slow dimmings, variables; caustic spikes only
  in the models. CDS XMatch worked from the cloud (Gaia DR3 RP for 39 / 67 flags).
- Limits (`results/w3_moa/limits_gb18.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.8 × 10⁻⁷–2.3 × 10⁻⁶ per star per year
  (N_s = 1.55 × 10⁷, 78 / 80 subfields); the t_E = 300 d, ρ = 0.1 cell recovered 0 / 200 (no limit there).
  Vetting keeps 83 / 162 flagged W3 injections (51 %); PSPL controls: 0 false W3 calls.
- All eleven D-068 fields are now re-run under the new chain: 0 survivors in each.
- Failed approach (tooling): a `pgrep -f "<pattern>"` wait loop matches its own shell command line and never exits;
  wait on the PID instead.
- **Next:** `combine` (check it handles an infinite-Γ cell), the cloud re-vet of the lenient-reference fields
  (gb7, gb11, gb16, gb19–gb22), then gb13.

## 2026-10-10: W3 MOA-II gb17 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors; gb17-R-6-1-3829 (the D-068 chain survivor, a ~30-d periodic variable)
  should now fail inside the chain. A survivor that held up on the contact sheet would have changed the plan.
- `run-field --procs 4` in 1,797 s: all 13 pre-screen chunks reused (D-078 addendum 3, 0 s instead of ~8 min;
  100,448 light curves, 1,437 shape passes, 85 off shared epochs); 85 fits 479 s (fit chunks still key on the whole
  `Params`), 75 flags; 2,200 injections 1,175 s. **0 survive.** gb17-R-6-1-3829 fails `exotic_chi2_cap`
  (6.67 > 5.46), as the D-068 addendum intended. Contact sheet inspected: box dips, slow dimmings, variables;
  caustic spikes only in the models.
- CDS XMatch worked from the cloud again (Gaia DR3 RP for 53 / 75 flags).
- Limits (`results/w3_moa/limits_gb17.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.3 × 10⁻⁷–1.9 × 10⁻⁶ per star per year
  (N_s = 1.80 × 10⁷, Nunota et al. 2024, 79 / 80 subfields; the 300-d cells rest on 2 recoveries). Vetting keeps
  86 / 156 flagged W3 injections (55 %); PSPL controls: 0 false W3 calls.
- **Next:** gb18 (the last re-run field), then `combine`; the fit-chunk reuse fix (D-078 audit) would save ~8 min here.

## 2026-10-10: W3 MOA-II gb15 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068; a survivor that held up on the contact sheet would have
  changed the plan (vetting record, owner notified).
- `run-field --procs 4` in 2,686 s (pre-screen re-streamed ~810 s, 8 chunks, 56–200 light curves/s as archive
  throughput fell from 78 to 22 MB/s; 83,145 light curves, 4,936 shape passes, 122 off shared epochs; fits 2 chunks,
  118 flags; 2,200 injections 1,182 s). **0 survive.** First failing test: repeated deficit 30, residual deficit 24,
  eclipse dip 18, bracketing 14, fit domain 12, χ² cap 10, other 11. Contact sheet inspected: smooth U/V dimmings,
  eclipse-like boxes, variables; caustic spikes only in the models.
- CDS XMatch worked from the cloud again (Gaia DR3 RP reference for 88 / 118 flags).
- Limits (`results/w3_moa/limits_gb15.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 3.2 × 10⁻⁷–3.4 × 10⁻⁶ per star per year
  (N_s = 1.04 × 10⁷, Nunota et al. 2024, only 62 / 80 subfields: the low end of 1.04–1.34 × 10⁷; both t_E = 300 d
  cells rest on 2 recoveries). Vetting keeps 114 / 171 flagged W3 injections (67 %); PSPL controls: 0 false W3 calls.
- The re-streamed gb15 pre-screen rows equal the tracked ones row for row (only header metadata differs), a third
  check of D-078 addendum 3; the tracked chunks are kept unchanged.
- **Next:** gb17, gb18 (pre-screen now reused, D-078 addendum 3), then `combine`.

## 2026-10-10: Acceleration V2 audit, first pass: MOA pre-screen chunks reused across vetting changes; injection-loss map
- Owner brief "Autonomous research acceleration V2": measured audit in `docs/audits/2026-10-10-acceleration-v2.md`
  (what the repository already covers, the gb12 injection-loss funnel, ranked next units).
- **Redundancy removed:** a vetting-only `Params` change invalidated every streamed MOA pre-screen chunk; gb12
  (342 s) and gb7 (487 s) re-streamed rows byte-identical to the tracked ones. Chunk validity now depends only on
  the pre-screen parameters, the tracked-row constants and `PRESCREEN_CODE` (D-078 addendum 3). gb15, gb17, gb18:
  all 31 tracked chunks are reused (0 s instead of ~6–8 min each).
- **Where W3 injections are lost (gb12):** Cut-0 45 % kept, shape cut 23 %, shared-epoch test 75 %, vetting 63 %.
  Faint sources (I_s > 19.5) carry most of the loss (near the noise). Testable design losses: the shared-epoch veto
  (25 % of shape passes) and short / long t_E vetting (`jackknife_nights` at 3 d, `feature_bracketed` at 300 d).
  Sparse sampling does make real peak-dip-peak signals fail as ordinary dips at t_E = 3 d.
- **Next:** gb15, gb17, gb18 with the reuse fix, then `combine`; a shared-epoch masking study on a dev/validation
  injection split with the real flags as the false-positive check.

## 2026-10-10: W3 MOA-II gb12 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068; a survivor that held up on the contact sheet would have
  changed the plan (vetting record, owner notified).
- `run-field --procs 4` in 1,528 s (pre-screen re-streamed 342 s at ~215 light curves/s, CPU 99 %; 73,386 light
  curves, 5,532 shape passes, 51 left after the shared-epoch test; 51 fits 203 s, 46 flags; 2,200 injections). **0 survive.**
  First failing test: repeated deficit 17, residual deficit 9, eclipse dip 9, bracketing 4, χ² cap 3, other 4.
  Contact sheet inspected: box dips, quasi-periodic variables, caustic spikes only in the models.
- The batched CDS XMatch (cat2 `vizier:I/355/gaiadr3`, 1″) worked from the cloud this time: Gaia DR3 RP reference
  for 32 / 46 flags, so the source-flux bound used real references, unlike the earlier cloud runs.
- Limits (`results/w3_moa/limits_gb12.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.3 × 10⁻⁷–1.5 × 10⁻⁶ per star per year
  (N_s = 1.61 × 10⁷, Nunota et al. 2024, 79 / 80 subfields). Vetting keeps 99 / 156 flagged W3 injections (63 %);
  PSPL controls: 0 false W3 calls.
- **Next:** gb15, gb17, gb18, then `combine`; audit which vetting tests remove injected W3 signals
  (37 % loss per field).

## 2026-10-10: W3 MOA-II gb7 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068 (gb7-R-8-6-94052 was the known jackknife case); a survivor
  that held up on the contact sheet would have changed the plan (vetting record, CDS-dependent tests where CDS works).
- `run-field --procs 4` in 2,670 s (pre-screen re-streamed 487 s at ~150 light curves/s, CPU 99 %; 75,328 light
  curves, 1,450 shape passes, 44 off shared epochs; 44 fits 289 s, 42 flags; 2,200 injections 1,297 s).
  **0 survive**; gb7-R-8-6-94052 still fails `jackknife_nights`. Contact sheet inspected.
- Limits (`results/w3_moa/limits_gb7.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.7 × 10⁻⁷–1.4 × 10⁻⁶ per star per
  year (N_s = 1.63 × 10⁷, Nunota et al. 2024, 78 / 80 subfields; the t_E = 300 d, ρ = 0.1 cell rests on 3
  recoveries). Vetting keeps 100 / 169 flagged W3 injections (59 %); pre-screen pass 6–12.5 %. PSPL controls: 0
  false W3 calls. Quiet χ²/dof 95th percentile 6.1.
- CDS XMatch failed again from the cloud ("Too many jobs", recorded in `vetting_gb7.json`): lenient default
  source-flux bound; 0 survivors stands.
- **Next:** gb12, gb15, gb17, gb18, then `combine`.

## 2026-10-10: W3 MOA-II gb11 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068; a survivor that held up on the contact sheet would have
  changed the plan (vetting record, CDS-dependent tests where CDS works).
- `run-field --procs 4` in 1,981 s (pre-screen re-streamed 334 s at ~190 light curves/s, CPU 99 %; 64,090 light
  curves, 1,579 shape passes, 44 off shared epochs; 44 fits 238 s, 41 flags; 2,200 injections 973 s). **0 survive**.
  First failing test: eclipse dip 13, repeated deficit 12, residual deficit 6, bracketing 4, robust errors 2,
  χ² cap 1, neighbour 1, smooth dip 1, slow dip seasons 1. Contact sheet inspected (eclipse-like few-day boxes, slow
  dimmings, a deep V-shaped ~15-d dip in gb11-R-2-7-83307 that the box model misfits; caustic spikes only in models).
- Limits (`results/w3_moa/limits_gb11.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 4.0 × 10⁻⁷–1.1 × 10⁻⁶ per star per
  year (N_s = 1.09 × 10⁷ from Nunota et al. 2024, 76 / 80 subfields; every cell ≥ 6 recoveries). Vetting keeps
  103 / 163 flagged W3 injections (63 %); pre-screen pass 5.5–11 %. PSPL controls: 0 false W3 calls. Quiet χ²/dof
  95th percentile 6.1.
- CDS XMatch failed again from the cloud ("Too many jobs"; recorded in `vetting_gb11.json`): lenient default
  source-flux bound; 0 survivors stands.
- **Next:** `run-field` for gb7, gb12, gb15, gb17, gb18, then `combine`.

## 2026-10-10: W3 MOA-II gb16 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068; a survivor that held up on the contact sheet would have
  changed the plan (vetting record, CDS-dependent tests where CDS works).
- `run-field --procs 4` in 2,148 s (pre-screen re-streamed 381 s at ~170 light curves/s, CPU 99 %; 64,353 light
  curves, 1,427 shape passes, 32 off shared epochs; 32 fits, 31 flags; 2,200 injections 929 s). **0 survive**.
  First failing test: repeated deficit 10, neighbour 6, residual deficit 4, exotic domain 3, eclipse dip 3,
  bracketing 2, feature sampled 1, χ² cap 1, jackknife 1. Contact sheet inspected (slow dimmings, short few-point
  dips, a deep ~20-d dip in gb16-R-9-6-97939 that the box model misfits; caustic spikes only in the models).
- Limits (`results/w3_moa/limits_gb16.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 2.9 × 10⁻⁷–2.3 × 10⁻⁶ per star per
  year (N_s = 1.50 × 10⁷ from Nunota et al. 2024, 79 / 80 subfields; both t_E = 300 d cells rest on 2 recoveries).
  Vetting keeps 71 / 122 flagged W3 injections (58 %); pre-screen pass 3–11 %. PSPL controls: 0 false W3 calls.
  Quiet χ²/dof 95th percentile 6.2.
- CDS XMatch failed again from the cloud (non-VOTable reply): lenient default source-flux bound; 0 survivors stands.
  `summary` now keeps this `gaia_rp_xmatch` status in the tracked `vetting_gbN.json` (TASKS follow-up).
- **Next:** `run-field` for gb11, gb7, gb12, gb15, gb17, gb18, then `combine`.

## 2026-10-10: W3 MOA-II gb19 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- Hypothesis before running: 0 survivors as in D-068; a survivor that held up on the contact sheet would have
  changed the plan (vetting record, CDS-dependent tests where CDS works).
- `run-field --procs 4` in 1,596 s (pre-screen re-streamed, rows identical to the tracked tables; 51 fits; 2,200
  injections 686 s). 48 flags, **0 survive**; gb19-R-4-4-31159 now fails `feature_bracketed`. Contact sheet
  inspected (variables, slow dimmings, season steps, eclipse-like boxes; no caustic spikes in the data).
- Limits (`results/w3_moa/limits_gb19.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 4.1 × 10⁻⁷–2.9 × 10⁻⁶ per star per
  year (t_E 3–300 d, N_s = 1.21 × 10⁷ from Nunota et al. 2024; the 2.9 × 10⁻⁶ at t_E = 300 d, ρ = 0.01 rests on 2
  recoveries). Vetting keeps 78 / 112 flagged W3 injections (70 %); pre-screen pass 2–8.5 % stays the limiting
  factor. PSPL controls: 0 false W3 calls. Quiet χ²/dof 95th percentile 6.4.
- CDS XMatch failed again from the cloud ("Too many jobs"): lenient default source-flux bound; 0 survivors stands.
- **Next:** `run-field` for gb16, gb11, gb7, gb12, gb15, gb17, gb18, then `combine`.

## 2026-10-10: E1 re-pinned to one GBM snapshot (8cc2…, 4,392 bursts): every E1 conclusion unchanged (D-078 addendum 2)
- Hypothesis before running: only bursts added or revised after the old pins differ, so every E1 channel stays
  null; a family p below 0.01 would have changed the plan.
- Fresh fetch: only `fermigbrst.vot` changed (sha256 8cc2823f…, 424,672 B, 4,392 rows; D-078 lists 4,391 rows for
  this digest). ICECAT-1, GWTC and CHIME Cat 2 match their pins. `data/manifests/e1_gw_events.ecsv` is removed:
  every E1 script (GW ones included) now reads the single `e1_events.ecsv`, so the pins cannot diverge again.
- Like-for-like check (observed counts only): the new snapshot minus bn261008763 and bn261007236 (triggered
  2026-10-07/08, last modified 2026-10-09) reproduces all 75 tracked D-074 observed counts. The other revision
  after 2026-10-09 (bn260930833) changes no cell. No trigger is later than 2026-10-08, so a trigger-date cut is a
  no-op. With the new bursts, 5 GBM–GBM cells gain 1–10 pairs (1d–7d all 17,523 → 17,533).
- Re-runs (same seeds and scramble counts as tracked; 4 cores): `e1_events.py` 456 s, antipodal (`--n 2000`),
  signed lag, CHIME flag, GW directional, GW signed (15–51 s each).

  | Result | old pin | new pin |
  |---|---|---|
  | D-074 five requested channels, family p (jit) | 0.278 | 0.273 |
  | D-074 wide + GW cells, pooled p (jit / jitday) | 0.0058 / 0.0033 | 0.0053 / 0.0029 |
  | D-074 all 75 cells, global p (perm / jit / jitday) | 0.0021 / 0.0036 / 0.0047 | 0.0020 / 0.0043 / 0.0041 |
  | Antipodal global p (addendum 2) | 0.557 | 0.531 |
  | Signed-lag global p (addendum 3) | 0.676 | 0.568 |
  | GW sky-map channels global p (addendum 4) | 0.829 | 0.833 |
  | Signed-lag GW cells global p (addendum 5) | 0.555 | 0.551 |
  | CHIME flag tests (CHIME only) | — | identical |

  The wide + GW driver is still CHIME–CHIME 1 h–1 d wide, which the calibrated rate-modulated null explains
  (D-074 addendum; CHIME-only, not re-run). Changes outside GBM cells are Monte Carlo noise from shifted
  random streams: one RNG per scramble serves all catalogues in order, so two extra GBM bursts reshuffle the
  CHIME and ICECAT draws too (|Δz| ≤ 0.36, |Δp| ≤ 0.01 in counts.ecsv). Injection outputs in limits.ecsv move more
  (40 trials per cell): `ul95_rate_per_anchor` ≤ 24 %, `eff` up to 19 % (CHIME–CHIME 1d–7d wide 0.999 → 0.806),
  `n50_detect` GBM–ICECAT 0s–10s wide 3 → 5.
- Fixed after `/code-review`: the null-ensemble cache name now carries the input digests (an old-snapshot cache
  was silently reused without `--refresh`); `e1_gw_events.ecsv` and its override removed (see above).
- Not done (follow-up): per-catalogue random streams in the nulls (`SeedSequence` keyed by catalogue) would make
  re-pins like-for-like outside the changed catalogue, but they change every tracked number, so they need their
  own PR.
- **Open risk / next (local session):** `main` pins a snapshot that only this ephemeral session held (cloud
  sessions cannot create releases, D-078). HEASARC serves 8cc2… until its next GBM update, so a local session
  should fetch it right away, check the digest, publish it to the derived-data store and wire `e1_events.fetch`
  to it. If the digest has moved on, run `e1_events.py --refresh` there and publish that snapshot instead.

## 2026-10-10: W3 MOA-II gb20 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, limits tracked
- `run-field --procs 4` in 2,144 s (pre-screen re-streamed 299 s, rows identical to the tracked tables; 51 fits;
  2,200 injections 1,075 s). 48 flags (as in D-068), **0 survive**; contact sheet inspected (eclipse-like boxes,
  slow dimmings, season steps, variables; no caustic spikes in the data).
- Limits (`results/w3_moa/limits_gb20.ecsv`, docs/exotic_limits.md): Γ₉₅ ≈ 5.0 × 10⁻⁷–6.5 × 10⁻⁶ per star per
  year (t_E 3–300 d, published N_s; the 6.5 × 10⁻⁶ at t_E = 300 d, ρ = 0.1 rests on 1 recovered injection).
  Quiet χ²/dof 95th percentile 6.7 (gb22 5.3, gb21 6.3; D-068 revisits above ~10). Vetting keeps 73 / 124 flagged W3 injections (59 %); the four new tests cost
  8. Pre-screen pass 2.5–11 % stays the limiting factor. PSPL controls: 0 false W3 calls.
- Failed approach (env): CDS XMatch from the cloud failed (gb22/gb21 too), so the source-flux bound used the lenient
  default; 0 survivors stands (docs/exotic_limits.md, note under the gb20 table).
- gb19 was planned in the same run but not started (40-min run budget).
- **Next:** `run-field` for gb19, gb16, gb11, gb7, gb12, gb15, gb17, gb18, then `combine`.

## 2026-10-10: First derived-data release `derived-data-20261010` (GW sky maps); pinned GBM snapshot not recoverable (D-078 addendum)
- Local session on the owner's machine (cloud sessions cannot create releases); details in the D-078 addendum.
  Asset `gw_skymaps_nside32.npz`, 4,337,802 B, sha256 ab0330588b9a380f2f49b0d4dae809ea6cd1ed6ac1d99718e23f66d00c8e1ad5
  (pre-release, not latest), pinned in `data/manifests/derived_data.ecsv`.
- 200 MB rule: the 704 MB of tarballs were streamed into memory and never saved; only reduced products stay in the
  data root (the 4.3 MB npz and four per-tarball caches, 28 MB). The re-reduction reproduces every pin.
- Fresh session (empty data root): 2.7 s wall instead of streaming (row added to the Part 0 speed table below).
- GBM: neither pinned `fermigbrst.vot` is on this machine; nothing downloaded or invented.
- Fixed after `/code-review` (8 findings, 8 addressed): `derived_publish.py` creates the tag at the recorded code commit
  (`--target`; this release's tag sits on c92249c, its code commit is 67fffba); the TASKS re-pin item now names
  the procedure (one snapshot, a copy for the GW manifest, maps first, a like-for-like window).
- **Next (cloud routine):** E1 GBM re-pin (TASKS "Part 0"); TXS SkyLLH benchmark; round 2. Next local session:
  publish the new GBM snapshot and wire `e1_events.fetch` to the durable copy.

## 2026-10-10: W3 MOA-II gb22 and gb21 re-run under CHAIN_VERSION 2026-10-10.1: 0 survivors, first new-chain limits
- `w3_moa.py --field gbN run-field` (~20 min per field on 4 cores). gb22: 30 flags, gb21: 36 flags, **0 survive**;
  contact sheets inspected (dips, season steps, scatter; no caustic spikes in the data). Pre-screen rows identical to
  the tracked tables (only the `Params` header changed).
- Limits (`results/w3_moa/limits_gb22.ecsv`, `limits_gb21.ecsv`; docs/exotic_limits.md "Re-run under
  CHAIN_VERSION 2026-10-10.1"): gb22 Γ₉₅ ≈ 1.4–10 × 10⁻⁶, gb21 5.3 × 10⁻⁷–2.8 × 10⁻⁶ per star per year
  (t_E 3–300 d; gb21 has a published N_s). The efficiency is
  pre-screen-limited (3–12 % pass); vetting keeps 62 % (gb22) / 56 % (gb21) of flagged injections, and the four
  new tests cost ~5 %. PSPL controls: 0 false W3 calls.
- Failed approach (ops): `pkill -f q.sh` in a watcher killed the watcher itself (its own command line matched); kill
  queue processes by PID.
- **Next:** `run-field` for gb20, gb19, gb16, gb11, gb7, gb12, gb15, gb17, gb18 (gb17/gb18 have the most light
  curves, ~35 min each), then `combine`; the pre-screen dominates the efficiency loss, so a better pre-screen is the
  lever for deeper limits.

## 2026-10-10: E-NF1b IceTracks-DR2 short-lag ghost pairs: null; DR2 cannot reach R_g ~ 10⁻³ (D-079)
- Streamed IceTracks-DR2 v3.1 (28 files, ~210 MB, 3 s, sha256 pinned; raw not kept): 1,643,355 events, 4,963.4 d
  good-run union, no duplicates. Known case: TXS 0506+056 2014–15 box 6 on vs 1.11 expected (p = 1.0 × 10⁻³).
- Forecast first (most optimistic: every event astrophysical): reachable R ≥ 0.055 (1 h–1 d), 0.14 (1–7 d),
  0.27 (7–30 d), 0.64 (30–180 d) for every northern cut, so DR2 cannot improve ICECAT-1 beyond 1 h and R_g ~ 10⁻³ is
  out of reach at every lag (TASKS target withdrawn).
- Pre-registered short-lag test (6 cells, 5,000 uptime-aware scrambles; 33 s wall on 4 cores: null 12.4 s,
  injections 3.8 s): **null**, min Bonferroni
  p = 0.48. 95 % CLs limits per northern track: R ≤ 0.002 (log10 E ≥ 4, ≤ 100 s), ≤ 0.005 (≥ 4.5, ≤ 100 s),
  ≤ 0.01–0.02 (100 s–1 h); R_g per astrophysical neutrino is R / f_astro (not estimated).
- Found: the 9 pairs at 0–10 s (log10 E ≥ 4) are all from IC40/IC59, where the northern rate above the cut is
  ×7–18 the IC79/IC86 rate (the energy proxy differs by configuration); the jitter null absorbs it (p = 0.08).
  Post hoc IC86-only: 0 pairs at ≤ 100 s. Any future DR2 energy cut must be per season.
- `/code-review` (10 findings, 9 fixed): good-run union instead of a sum; cache tied to the manifest digest;
  `--mjd-min` also restricts the null's uptime and labels full-release fields; (run, event) group by unique
  index; retry with back-off; injections on the process pool (×4); shared `empirical_p`/`DETECT_P`/floor;
  `wide_pair_counts` reuses `wide_pair_stats`.
- Failed approach: urllib gets 403 from Dataverse (use requests/curl); Dataverse md5 is of the original CSV, so the
  manifest pins the sha256 of the served `.tab`.
- **Next:** NF-H04 needs a quantitative prediction before more compute (TASKS); TXS SkyLLH benchmark stays
  open for other DR2 uses.

## 2026-10-10: Owner brief: Neutrino Frontier round 1 (E-NF1 ghost pairs: null) and Part 0 speed-ups (D-077, D-078)
- **Neutrino Frontier** (new program, `docs/neutrino_frontier/`). N-A (literature-blind) wrote four frameworks;
  N-B (adversarial, checked references) judged three KNOWN-REDUNDANT: stochastic distance (NF-H01), pseudo-Dirac
  partners (NF-H02; N-A's δm² window is already excluded, arXiv:2406.06476), and the ν–γ Shapiro-delay test
  (NF-H03). Only NF-H04, delayed "ghost" copies at unrelated positions, is CONDITIONALLY VIABLE, as phenomenology
  (ladder B). The data audit confirms IceTracks-DR2 (doi:10.7910/DVN/MMIIZA, 1.64 M tracks, CC0) and that every
  audited host is reachable; track catalogs carry no flavor.
- **E-NF1 (NF-H04), ICECAT-1 v4, 340 alerts:** wide pairs in 7 lag bins out to 180 d, counts and signalness
  products (14 cells), 20,000 scrambles. It reproduces D-074 exactly (36 and 138). **Null:** pooled global
  p = 0.058; the largest cell is 1 h–1 d weighted, z = 2.7, Bonferroni p = 0.094. The 36 pairs were inspected:
  they span all 13 years, 6 are same-run and two are alert triplets (ordinary day-scale clustering). 95 % CLs
  limits on R_g per astrophysical alert: ≤ 0.02 (Δt ≤ 10 s), ≤ 0.05 (10 s–1 h), ≤ 0.2 (1 h–1 d), ≤ 0.1
  (1–7 d), ≤ 0.5 (7–30 d); at 30–180 d only R_g = 1 is excluded. Label: statistical null; a parameter limit on an ad-hoc model.
- `/code-review` (10 findings, 9 fixed): manifest written only after a successful release; deterministic pin
  choice; refusal of an underpowered `--n`; CLs limit needs every larger R_g to pass; durable copy accepted by
  content digest; NaN distance maps for unmapped GW events; unused masks removed; ghost Dec and error from one
  event. Not changed: `wide_pair_stats` duplicates `count_channel`'s binning (it adds weights; D-074 counts
  reproduce exactly).
- Failed approaches (E-NF1): classical limits excluded R_g = 0 on a low fluctuation, so CLs replaced them.
  Injections tested against the observation plus ghosts gave limits that were too tight; they now use a null draw
  plus the ghost excess. Without subtracting the random pairs that extra ghost events add, sensitivity at large R_g
  was overstated.
- **Speed-ups (Part 0)**, measured on this 4-core cloud machine:

  | Item | Before | After | Gain |
  |---|---|---|---|
  | S-2 `classify_gw_gw` per scramble (≈ 644 real GW–GW pairs, 30 seeds, identical classes) | 808 ms | 1.79 ms (numba); 28 ms (numpy fallback) | ×452; ×29 |
  | S-2 GW–GW pairs/s | 797 | 360,419 | ×452 |
  | E1 GW `count_all` per scramble (4 channels) | ≈ 0.8 s | 8.1 ms | ≈ ×100 |
  | `GWMaps` build (skip the 109 unmapped events' distance maps) | 150 s (36 maps + 355 uniform) | 27–29 s (282 maps) | ×5 |
  | E1 GW directional, full run (`--n 1000` null + injections + map build, same inputs, 60 cells identical, global p 0.833) | 333 s | 52 s | ×6.4 |
  | S-4 GW sky-map tarballs (704 MB, parallel ranges into memory, per-tarball cache) | > 40 min, unfinished (2026-10-09) | 159 s + 122 s for GWTC-4.1/5.0 (1.7–2.2 MB/s); cached re-run 1 s | — |
  | E-NF1 null (ICECAT, 14 cells; jit pass counted only to 7 d after review) | 1,375 scrambles/s | 1,982 scrambles/s (4 cores) | ×1.4 |
  | S-1 GW sky maps in a fresh session (owner's machine, empty data root, `derived-data-20261010`) | ~5 min to > 40 min of streaming (675 s on the owner's machine) | 2.7 s wall | ≈ ×250 |
- S-1: the store (`derived_store.py`, `derived_publish.py`, durable-first fetch in `e1_gw_skymaps.py`) is built and
  tested. **Release creation from cloud sessions is refused** (HTTP 403, "not permitted for this session type"),
  so the first asset waits for the owner or a local session. Today's re-reduction reproduces the pinned maps
  digest exactly (c5c2e4ff…).
- Found: the live HEASARC GBM table (8cc2…, 4,391 rows) matches neither pinned snapshot (D-074 5b42…, #122
  0cb3…), so both GBM-dependent E1 scripts stop in a fresh session until the snapshot is in the durable store or
  re-pinned. `nf_ghost.py` now fetches only ICECAT-1.
- S-5: the claim rule is now a 10-minute heartbeat and a takeover only after 60 minutes with no commit and no
  heartbeat (docs/cloud-routine-prompt.md, research-cycle skill, docs/operations.md).
- **Next:** publish `derived-data-20261010` (GW maps plus the GBM snapshot) from a session that may create
  releases; E-NF1 on IceTracks-DR2 (stream per-season files, good-run null); TXS 2014–15 SkyLLH benchmark first.

## 2026-10-10: W3 MOA-II: the four D-068 chain gaps closed as one post-hoc change (D-068 addendum, CHAIN_VERSION 2026-10-10.1)
- Hypothesis tested: the chain's survivors gb17-R-6-1-3829 (periodic variable) and gb18-R-9-4-24509 (slow dip with
  season levels) got through four gaps; new tests `exotic_chi2_cap`, `residual_deficit`, `periodic_variable`,
  `slow_dip_seasons` (thresholds in `Params`, ASSUMPTIONs).
- Validation: 6 synthetic W3 events in white noise pass every new test; unit tests for each model.
- Real-data controls (`vet` re-run, local only; tracked summaries wait for `run-field`): gb17 75 flags, gb18 67
  flags, **0 survivors**. gb17-R-6-1-3829 now fails `exotic_chi2_cap` (6.67 > 5.46); gb18-R-9-4-24509 fails
  `slow_dip_seasons` (ΔBIC +8.6, σ 415 d, p 5.2: the vetting note's model, found independently). First failures
  at the new tests: `residual_deficit` 13 + 11, `exotic_chi2_cap` 6 + 3, `slow_dip_seasons` 0 + 2.
- Failed approach: residual tests over every epoch failed a synthetic W3 event fitted at another u0 optimum
  (χ²/dof 1.69 vs 1.06, all on the spike nights): caustic-spike epochs are now left out. `/code-review` fixes:
  bright-source wings not spikes, whole-curve residual scan (window-only scans lost the red-noise normalisation),
  F-test error scale, P ≥ 2.5 d (nightly Nyquist), untestable cases named, no duplicate season refit.
  Not changed: `fit_slow_dip_seasons` duplicates `fit_smooth_dip`'s optimiser loop.
- **Next:** `run-field` for every field under the new chain (injections + limits; ~20 min per field), then `combine`.
  Every 2026-10-09.1 vetting record is stale; no limit may be quoted until then.

## 2026-10-10: D1 kinematic D_s/D_ds on 76 lenses: null, max 2.49σ vs 5.78σ (D-073 addendum 4)
- Hypothesis: one lens's kinematics demand a D_s/D_ds no FLRW model gives its redshifts. Data: the hierArc
  kinematic likelihood pickles in TDCOSMO 2025 (TDCOSMO 8, SLACS KCWI 13, SLACS SDSS 41, SL2S 14), read numpy-only.
- `d1_distance.py kinematic` (~1 min): LOO pull vs the others' offset and intrinsic scatter (τ = 0.15 in ln). Max
  SDSSJ2302−0840 −2.49σ; shuffled-z null median 2.71σ (p = 0.79); upper prior bound ×10 changes nothing.
  Detectable ×0.21 / ×5.6 (median lens; KCWI ×0.30–0.45 / ×1.6–2.9). Plot `results/d1_distance/kinematic_lenses.png` checked: SL2S sits low as a sample
  (δ −0.36 ± 0.15), KCWI vs SDSS differ by 0.2 on the same lenses; sample systematics, no single-lens outlier.
- Failed approach: mean/sd summaries and a grid-edge refusal; the hierArc term has a power-law upper tail
  (error ∝ prediction), so quantiles and a stated grid bound (D_s/D_ds ≤ 40) replace them. `/code-review`: γ_pl grid
  0.1 → 0.025 steps (moved SDSSJ1538 2.56σ → 2.48σ), axes by name, ASSUMPTIONs into `Params.kin_*`, τ-bound flag.
  `_ZGRID` now reaches z = 5 (SL2S sources to z 3.35).
- **Next:** W3 MOA-II chain gaps and re-injection (D-068); D1 is exhausted on public data until per-lens λ_int-free
  kinematics (JWST/KCWI IFU) or new time-delay lenses appear.

## 2026-10-10: D1 handoff: hierArc kinematic pickles are readable with the existing safe unpickler
- RXJ1131's `*_const_processed.pkl` is a `DdtHistKin` dict with numpy-only globals; details and next step in TASKS
  "Now" 0 (D1). Not yet used for any result.

## 2026-10-10: D1 composite model on SDSS1206: null; model choice moves its pull 0.61σ → 0.54σ (D-073 addendum 3)
- Hypothesis: the D-073 null depends on the power-law mass model; a composite (stars + NFW) model could shift one lens
  out of line. Only SDSS1206 has a public composite D_dt chain in TDCOSMO 2025.
- `d1_distance.py tdcosmo --j1206 final_composite` (κ_ext included in the chain): J1206 0.54σ, max |pull| 1.14σ vs
  5.39σ, null. Validation first: TDCOSMO's final power-law chain gives 0.606σ vs this pipeline's 0.608σ.
- Failed approach: the pre-LOS composite pickle cannot be paired per sample (κ_pert 20,000 vs 400,000 rows).
- **Next:** new per-lens D_d via a numpy-only reader for the hierArc `*_const_processed.pkl`; W3 MOA-II chain gaps
  and re-injection (D-068).

## 2026-10-10: W3 MOA-II eleven fields: 582 flags, 0 candidates; limits withdrawn pending the corrected chain (D-068, #95)
- Lands the streamed MOA-II work: gb7, gb11, gb12, gb15–gb22 (712,780 Cut-0 light curves, 582 flags). Nine fields
  have 0 chain survivors; gb17-R-6-1-3829 (periodic variable) and gb18-R-9-4-24509 (red-giant slow dimming) passed
  the chain and are explained only by vetting notes (docs/candidates/). `derived`. No W3 candidate.
- Merged `claude/w3-moa-fields-alt2` (injections vetted against the injected source flux, `CHAIN_VERSION`, refusal
  without MulensModel, truncated-tar and size-pin fixes). Every old-chain `limits_*` and `efficiency_*` table is
  deleted: none may be quoted.
- `/code-review` fixes: the vetting record carries `CHAIN_VERSION` and `limit` refuses a mismatch (the eleven
  tracked records predate the stamp, so every field is re-vetted before a limit); a non-finite night-jackknife refit
  now fails the test (it returned −inf and passed; this could only have kept flags, so 0 survivors stands);
  `fit_step_ramp` without an admissible step time; ragged rows go to the line parser; chunk ranges are checked.
  Not changed (follow-ups): duplicate check over all streamed ids, `prefetch` floor above `--conns`, repeated chunk
  reads, per-field metadata pass, unnamed quiet-carrier thresholds in `is_quiet`.
- **Handoff / next:** add the four chain gaps in D-068 as one post-hoc change, re-inject every field, `combine`;
  gb13 stopped at 25 / 78 fits (run died 2026-10-09 13:02Z); then more Nunota Table 1 fields.

## 2026-10-10: E1 signed-lag GW cells with sky-map classes: null, global p = 0.56 (D-074 addendum 5)
- Hypothesis: GW events lead (or follow) GBM, ICECAT-1 or CHIME events in a given sky-map class (same, wide,
  antipodal) at lags no ordinary path explains: D = N_after − N_before.
- `scripts/e1_gw_signed.py --n 1000` (71 s): 45 cells (3 channels × 5 lags × 3 classes; GW–GW left out because D
  is antisymmetric there). Pooled global p = 0.56, min analytic p × 45 = 0.78. Largest: GW–CHIME 1 h–1 d antipodal,
  D = 10 vs −0.3 ± 4.3 (z = 2.4; it was z = 3.1 with 40 scrambles: the smoke-run null sd was too small).
- Control GW170817 → GRB 170817A gives D = +1 at 0–10 s same; it is left out of the family.
- Sensitivity: 3 one-sided pairs at ≤ 10 s, 3–10 at 10–100 s, 10–30 at 100 s–1 h, mostly > 30 at 1 h–7 d. Per-cell 95 %
  upper limits on extra after-pairs are in `results/e1_events/gw_signed.json`. Cells are tested against the null mean
  (catalogue edges make it non-zero, e.g. GW–CHIME 1–7 d wide −66.5 ± 52.7).
- **Next:** D1 composite-model D_dt chains; E1 IceTracks-DR2 / Swift / Einstein Probe when they can be fetched.

## 2026-10-10: E1 GW channels with sky maps: null, global p = 0.83 (D-074 addendum 4)
- Hypothesis: GW events have same-direction, wide or antipodal partners (GBM, ICECAT-1, CHIME, GW) at lags no
  ordinary path explains. Until now the GW channels were lag-only.
- `scripts/e1_gw_skymaps.py` streamed the four GWTC PE sky-map tarballs (704 MB, about 3.5 min, one process per `--tar` then a merge run; the
  2026-10-09 run got 0.15–1 MB/s and did not finish) into 282 nside-32 maps. The 109 unmapped GWTC-4.1 / 5.0 entries
  have no PE parameters in the GWOSC CSV either.
- `scripts/e1_gw_directional.py --n 1000` (266 s, 4 cores): 60 cells, pooled global p = 0.83, min analytic p × 60 = 1.
  Largest z: GW–ICECAT 1–7 d antipodal (14 vs 8.3 ± 2.9). Control GW170817 × GRB 170817A is `same` at 0–10 s; it
  is left out of the family and reported apart.
- Sensitivity: 3 injected pairs at ≤ 10 s, 3–10 at 10–100 s, 10–30 at 100 s–1 h, mostly > 30 at 1 h–7 d.
- Catalogue snapshot pinned separately (`data/manifests/e1_gw_events.ecsv`): the GBM TAP table grew since the
  D-074 pin, so `e1_events.fetch` refuses the old one. Rerunning older E1 scripts needs `--refresh` or that pin.
- **Next:** signed-lag GW cells with same/wide classes; then D1 composite-model chains.

## 2026-10-09: E1 signed-lag ("which event comes first") channels: null, global p = 0.68 (D-074 addendum 3)
- Hypothesis: one catalogue leads another at lags no ordinary path explains (sign asymmetry D = N_after − N_before).
- `scripts/e1_signed_lag.py`: 45 cells (6 cross channels × 5 lags × class), `jit` null (2,000 scrambles, 52 s).
  Pooled global p = 0.68. The largest |z| is GW170817 → GRB 170817A (D = −1, Skellam p = 0.05), the known ordinary
  ordering.
- Failed approach: a Gaussian tail on one-pair cells (z = −4.4 for GW170817 alone, Bonferroni 6 × 10⁻⁴). Replaced by a
  Skellam tail where the null sd < 1. The empirical p could not be used instead: its floor (1/2001 × 45) makes
  injections undetectable.
- Sensitivity: 3–10 one-sided injected pairs at ≤ 100 s.
- **Next:** E1 GW sky maps (GW cells get directions; redo antipodal and signed lags), then D1 composite-model chains.

## 2026-10-09: E1 antipodal lag channels: null, global p = 0.56 (D-074 addendum 2)
- Hypothesis: a dependent event appears near the antipode of a first event, at 0 s–7 d lags. Ordinary: the D-074
  observer-side common causes.
- `scripts/e1_antipodal.py`: 180° − sep ≤ max(10°, 3σ_comb); 30 cells (6 localized channels × 5 lag bins); `jit` null
  (2,000 scrambles, 19 s on 4 cores). Pooled global p = 0.56. Max z = 1.7 (CHIME–GBM 1 h–1 d, 258 vs 230 ± 16).
- Injection-calibrated: 3 pairs at ≤ 100 s detected at family-wise 3σ in most channels, 3–30 at 100 s–1 h, 10–100 at 1 h–7 d.
- Fixed before the run: a same-catalogue channel must count the injected sample with itself (`pairs_within`
  assumes ta is tb); counting the original against the injected copy undercounted.
- **Next:** E1 GW sky maps (GW–X same/wide/antipodal channels), signed-lag ("which comes first") channels.

## 2026-10-09: E1 CHIME 100 s–1 h wide cell under the calibrated rate-modulated null: z 3.7 → 2.5, family-wise null (D-074 addendum)
- Hypothesis: the 100 s–1 h CHIME–CHIME wide excess (396 vs 330, z = 3.7 `jit`) is lag dependence beyond a smooth
  detection-rate modulation. Ordinary: week-scale rate modulation, daily duty cycle, sub-day outages.
- `scripts/e1_chime_flag.py --cell 100s-1h` (2,000 scrambles, 30 s): 7-day null z = 2.52 (analytic p × 45 = 0.26);
  time of day kept z = 2.42; 3-day z = 0.48 (not primary, D-074 (d)). The 7-day null keeps ≥ 97 % of 300 injected pairs.
- Result: null at the family level; a local 2.5σ residual remains that only hour-scale uptime could decide.
- Failed approach (not run, reasoned): an hour-resolved running mean of the catalogue's own counts would absorb the
  tested pairs, as the in-day null did.
- **Next:** E1 GW sky maps (GW channels get directions), then "which event comes first" / antipodal channels.

## 2026-10-09: Hypothesis round 3: derived small effects in large-N data; no testable survivor; new rounds paused (D-076)
- Brief: a derived small amplitude in a large-N public quantity never analysed for it. **Results:**
  - R3-A (same-exposure pair correlation, about 2.4 × 10⁻⁵): fails as written (axiom A5 gives zero). The Holometer
    disfavours it at about 67 % (reviewer estimate).
  - R3-B (condensate scalar charge in neutron stars): upper half (s ≥ 8 × 10⁻³) excluded at 6.7σ by J1738+0333; self-consistent
    minimum disfavoured at about 2σ; only the no-feedback corner survives. α_NS < 2.2 × 10⁻³ (95 %, reviewer's combination).
  - R3-C (SN Ia rate vs "clock depth"): not excluded but untestable. About 5 × 10³ public SNe Ia give 0.5–2σ, and
    environment systematics are 10–40× the signal (reviewer estimates).
- **Rule:** three rounds (9 worlds) produced survivors only in round 1, and those were null in data. New rounds are
  paused; compute goes to data-limited open searches (D-076).

## 2026-10-09: D1 on TDCOSMO 2025 power-law chains: 8 lenses null with κ_ext; without it RXJ1131 is 5.7σ off (D-073 addendum 2)
- Hypothesis: one lens's D_dt disagrees with the H0 + Ωm of the others (a sightline-specific distance anomaly).
  Ordinary explanations: κ_ext, internal mass sheet / model choice, time-delay systematics. A flag with κ_ext applied
  would have gone to composite models and κ_ext vetting.
- `scripts/d1_distance.py tdcosmo`: power-law D_dt^model chains (6 H0LiCOW lenses + DES0408 + WGD2038), each lens's
  own TDCOSMO κ_ext PDF applied identically, H0 + Ωm LOO; 100 shuffled-z nulls; injections.
- **With κ_ext: max |pull| 1.12σ (RXJ1131), threshold 5.39σ; null.** Reach ×0.41–0.78 / ×1.36–1.85 (WGD2038 ×0.26 /
  ×3.2). LOO H0 72.2–74.4. κ_ext files checked uncorrelated with their chains (|r| < 0.003).
- **Without κ_ext: RXJ1131 −5.67σ, DES0408 +3.9σ**, both removed by the measured κ_ext (positive control: the test
  sees a ~7 % line-of-sight convergence).
- Safety: SDSS1206's pre-LOS file is a pickle; read with a numpy-only unpickler (arbitrary classes refused, tested).
- Data: whole TDCOSMO2025_public checkout (661 MB, cloud) streamed by git, used, deleted; 16 files pinned in
  `data/manifests/d1_distance.ecsv`. Failed approach: `git clone --no-checkout` then `git checkout <sha>` fetches the
  whole tree; check out paths only.
- **Next:** composite-model chains (TDCOSMO SDSS1206 `final_composite_*`, others where released) for a model-choice
  check; per-lens D_d needs a data-only reader for `*_const_processed.pkl`.

## 2026-10-09: Hypothesis round 2: three worlds with derived Lorentz invariance; nothing testable here survives (D-075)
- System A (no literature) was bound by the round-1 failure modes:
  - derive Lorentz invariance;
  - no long-range links;
  - no achromatic dimming;
  - only derived amplitudes.
- **Results:**
  - R2-A (every two records share a future, so horizons re-emit everything): **excluded**. Ergoregion instability;
    GWTC-4.0 null; supporting: GW250114 reflectivity < 0.35 % (preprint).
  - R2-B (gravity as phase inference, so saddle images mirror polarisation): internally inconsistent; B0218+357
    polarisation variations correlate with the wrong sign.
  - R2-C (four axioms; massless lightest neutrino, so Σm_ν = 58.8 meV): not novel (minimal seesaw). 2.2–3.4σ
    tension with DESI DR2 + CMB (reviewer estimates; DESI quotes 3.0σ); tracked externally.
- **Lesson (rule):** deriving Lorentz invariance from a symmetric primitive is easy. The theory's risk then sits in
  one precision-measured sector, where O(1) effects are already excluded. Round 3 should look for derived small
  effects in large-N quantities that nobody has analysed for them.

## 2026-10-09: E1 causal event network: no wide-separation dependence between GRBs, neutrinos, GW events and FRBs (D-074)
- Hypothesis (owner idea 4): events in different directions that depend on each other at lags no ordinary path
  explains. Ordinary explanations: observer-side common causes (uptime, exposure, Sun, follow-up chains, shared
  triggers, duplicates).
- Data (4.7 MB, pinned): Fermi GBM 4,390; ICECAT-1 340; GWTC 391 (no sky positions, so lag only); CHIME/FRB Cat 2
  3,641 sources. Lag × separation pair counts in 75 cells. Nulls keep declination and hour angle; GBM is shifted in
  whole orbits.
- **Five requested channels: family p = 0.28.** All wide/GW cells: pooled family p = 0.0058 (jit) / 0.0033 (jitday).
  The driver, CHIME–CHIME 1 h–1 d wide (z ≈ 3.9; 5.8 per cell in the post-hoc nominal-flag subset), disappears
  under a calibrated rate-modulated null (7-day running mean of daily counts, keeps 87 % of an injected signal):
  z = −0.86. Same-direction CHIME excess: one unflagged six-burst episode (FRB20230825D–I).
- Positive controls: GBM re-triggers recovered. GW170817 × GRB 170817A is the only GBM–GW pair within 10 s, but
  blind lag counting gives only p = 0.058 without GW sky maps.
- Limits (95 %, family-wise 3σ detection, anchors inside the partner's live time) in `results/e1_events/limits.ecsv`.
- **Failed approaches (rules):**
  - Observed and scrambled p computed with different rank formulas lost the trials factor beyond the ensemble.
    Pool the observation with the scrambles.
  - A "keep each event's day" null removes ~85 % of an injected dependent signal, so it is not a vetting test.
  - Resampling times with replacement self-pairs events.
  - The CHIME Cat 2 exposure file (216 MB, downloaded and deleted) has no time axis, so it cannot model uptime.

## 2026-10-09: D1 handoff: TDCOSMO 2025 per-lens files listed
- File names in TDCOSMO2025_public d7f38db recorded in SOURCES.md: D_dt chains for the 6 D-073 lenses plus DES0408 and
  WGD2038; new per-lens D_d only inside hierArc likelihoods. Next: TASKS "Now" 0.
- An equal-weight NE2001/YMW16 mixture cannot flag more than the per-model runs (its tail is their average); a wider
  ISM error only lowers the pulls. Neither can turn the FRB null into a flag, so both wait.

## 2026-10-09: D1 FRBs with YMW16 beside NE2001: still null (D-073 addendum)
- Question: is the D-073 FRB null (and its 3.26σ extreme) an artefact of NE2001? Ordinary explanation for any
  low-side outlier: Galactic-model error at low latitude. A flag under YMW16 alone would have needed vetting.
- `scripts/d1_distance.py frb --ism ymw16`: YMW16 to 30 kpc per RA/Dec, same chain and 5.81σ threshold. Known case
  FRB 20121102A: 287 pc cm⁻³ (published YMW16 value). NE2001 path re-run: identical pulls and flags.
- **Result: no flag under YMW16 or under either model.** Max low pull FRB 20220319D 4.09σ (NE2001: 3.26σ;
  DM_obs 111 below both models, 127 and 211); max high 20190520B 2.37σ; injections 94/94 per side.
  YMW16/NE2001 median 0.84, range 0.36–1.91; > 20 % apart for 54/94 bursts. Outputs `results/d1_distance/*_ymw16*`,
  `frb_ism_compare.ecsv`.
- **Failed route:** `pip install pygedm` fails in the cloud image (its NE2001 extension needs libf2c) and the
  package import fails on current SciPy (`integrate.simps`); built without `ne21c`, `ymw16` imported directly.
- **Next:** TASKS "Now" 0 (per-lens TDCOSMO D_d; a model-marginalised ISM term).

## 2026-10-09: S2 on DES-SN5YR: no flat-kernel term; γ < 0.019 mag per unit T/⟨T⟩ (D-070 addendum)
- Same chain as D-070 (`scripts/s2_flat_kernel.py --sample des`, `results/s2_flat_kernel/fit_des_*.json`) on the
  DES-SN5YR Dovekie Hubble diagram: DES-discovered SNe only, MU/MUERR (BEAMS-renormalised), P(Ia) ≥ 0.5 (ASSUMPTION),
  0.1 < z < 1.3: 1,518 SNe, 1,414 fitted after coverage and 5σ cuts; LS DR9 galaxies (47.2 k) as before.
- **α = 2: γ_F = +0.0009 ± 0.0025 (scramble p = 0.68); trimmed −0.0012 ± 0.0044; colour term +0.0008 ± 0.0018.**
  λ_F = 0.86 (0.81 trimmed); whole-chain recovery 0.57 (limit divided by it). **One-sided 95 %: γ < 0.019 mag per
  unit T/⟨T⟩** (Pantheon+: 0.025). Still above A3's kill threshold 0.005; excludes the upper half of its 0.01–0.04
  fiducial only if the galaxy-to-matter bias is ~1 (ASSUMPTION).
- α = 1: kernel-degenerate again (corr(X_L, X_F) = 0.99), no limit, as in D-070.
- **Positive control:** γ_L = −0.018 ± 0.011 (lensing sign, scramble p = 0.095; λ_L = 0.60). Pantheon+ gave
  −0.017 ± 0.013; naively combined −0.018 ± 0.008 (~2σ), but the samples overlap (DES 3YR spectroscopic SNe are in
  Pantheon+), so this is indicative only. The control is still not a detection with z < 21 LS DR9 galaxies.
- Not done (failed route): the DES Y3 Gold / deeper-galaxy column the D-070 revisit asked for; LS DR9 at z < 21 was
  kept so that the two samples share one calibrated chain.
- **Next:** a deeper galaxy column (DES Y3 Gold or LS DR10 z < 22 with photo-z quality cuts) so the lensing control
  detects; the full DES-SN5YR STAT+SYS covariance (inverse matrices in the repo) instead of diagonal errors.

## 2026-10-09: D1 distance self-consistency: no inconsistent sightline in strong lenses or localized FRBs (D-073)
- Hypothesis (owner idea 1): one sightline whose independent distance measures no ordinary model reconciles.
  Ordinary explanations: mass-sheet degeneracy, line-of-sight convergence, kinematic anisotropy, substructure, wrong
  redshifts; for FRBs, Galactic ISM model error and host DM.
- Lenses: H0LiCOW public posteriors. The H0-free R = D_dt/((1+z_d)D_d) = D_s/D_ds for B1608, RXJ1131, PG1115, J1206
  (prior-predictive ΛCDM / wCDM and leave-one-out), plus leave-one-out D_dt for those and HE0435, WFI2033. **Max pull
  1.29σ** against 5.53σ (18 trials). Shuffled redshifts give a median max pull of 3.8σ (C) / 15σ (D).
- Injection-calibrated reach (|z| crossing the threshold, baseline pull included): R tests ×2–8 up / ×0.2–0.4 down;
  D_dt ×1.3–1.85 / ×0.54–0.78. A ≲ 30 % mismatch on one sightline is not excluded.
- FRBs: 94 localized FRBs (FRBs/FRB repo) against the Macquart predictive distribution (grid convolution, tails to
  ≪ 1e-10). Nothing flagged at the one-sided 5.81σ; the lowest is FRB 20220319D at 3.26σ (DM below its NE2001 DM_ISM,
  a known low-latitude case). Injections flag 94/94 low and 94/94 high.
- **Failed approaches (rules):**
  - A Monte Carlo predictive tail floored at 1/N capped z at 4.26σ below a 5.93σ threshold, so the screen could
    never flag (found by review). Tails must reach past the threshold: test it.
  - Sensitivity factors from a Gaussian extrapolation ignored baseline pulls. Read them from injections.
  - TDCOSMO 2025's SDSS1206 D_d file duplicates H0LiCOW's samples and adds no lens.
- **Next:** see TASKS "Now" 0.

## 2026-10-09: S3 hybrid images: no copies in 6 COSMOGRAIL doubles; sensitivity only r ≈ 0.4–2.4 (D-072)
- Hypothesis (A1 P2): image j carries a faint copy at lag s_i − s_j; the copy into the trailing image can precede the
  leading image. Ordinary mimics: quasar red noise (correlates at all lags), delay errors, microlensing.
- Data: COSMOGRAIL XIX (CDS J/A+A/640/A105), 7 doubles with secure delays. SIS lag window for f ∈ [0, 1]
  (D_ls/D_s = 0.46–0.68). `scripts/s3_hybrid.py`, `results/s3_hybrid/`.
- Known-case gate: the main-term fit recovers the published delay (sign, ≠ 0, within 3σ + 4 d) in 6 of 7. J1620 fails
  with a wrong-sign minimum at τ_BA = −206 d (published +171.5 d) and is not screened.
- **Result:** no copy. Window maxima against same-width off-model windows (|lag| < 10 d excluded from both): lowest
  p = 0.02 (J1226 into-trail, a window on the visible main-image wing) of 12 windows; the windows overlap, so p is
  approximate and the run-wide chance of p ≤ 0.02 is ~0.2. Sensitivity r95 ≈ 0.38 (J1455 into-trail) to 2.4: only
  copies comparable to the main image are excluded, far from B-on-A1's ~10⁻². Not quoted as limits: the
  window-maximum injection efficiency is 0.67–4.7 (> 1 is the copy–main degeneracy; capped at 1 in r95), the
  null windows are not matched in |lag| (windows next to the wing get low p), and for HE0047 the delay gate
  (±14.5 d around 10.4 d) is weak.
- **Failed approaches (rules):** microlensing splines with 120–730-d knots absorb the quasar variability and fit any
  delay (6 of 7 published delays missed); use the delay recovery as the gate for every setting. Quasar variability
  is too slow for copies at lags ≲ 100 d: the copy is collinear with the main image (a synthetic 20-d DRW recovers
  r = 0.1 ± 0.03, so the loss is the data). /code-review: inject through the window maximum, not the fit at the
  injected lag; hold the observed window to the null's wing rule; inject a smoothed copy (the template's noise
  otherwise rides along); fit the main term at the validated delay.
- **Next:** S3 needs a sharp template: SN Refsdal / SN H0pe pre-explosion and post-peak HST/JWST imaging at the
  model lags (B-on-A1: a few × 10⁻²). Low priority; S1 and S2 (DES-SN5YR) first.

## 2026-10-09: S1 burst twins in Fermi GBM: null; < 7.2 × 10⁻³ twin pairs per eligible burst (D-071)
- Hypothesis (D-069 S1, from A2 P1): pairs of GRBs far apart on the sky whose light curves match at any delay.
  Ordinary mimics: single-envelope look-alikes, re-triggers, ordinary lensing (excluded by the position cut).
- Data: HEASARC `fermigbrst` (4,390 bursts) and bcat HDU 2 light curves (4,389; streamed, sha256 recorded).
  `scripts/s1_ingest.py`, `scripts/s1_twins.py`, `results/s1_twins/`.
- 1,414 multi-pulse bursts; 510,294 pairs with inconsistent positions (sep > 3·√(σ₁² + σ₂² + 2·3.7²) deg).
  Pulse-shuffle null ρ* = 0.964 (a pre-screen: the surrogates under-predict the real high-ρ tail ~12×). 6 pairs
  flagged, all bright single-envelope look-alikes failing the χ² twin test (p < 10⁻¹⁰⁰). **0 survivors.**
- Injections with a 15 % per-band mismatch measured from the data: ratio-1 efficiency 29.5 %. **95 %: < 7.2 × 10⁻³
  twin pairs per eligible burst (1.4 % of bursts have a twin) at flux ratio 1, 1.6 × 10⁻² averaged over ratios 1–0.1.**
  Sensitivity: 5.1–9.4 × 10⁻³ for 5–20 % mismatch.
- **Failed approaches (rules):**
  - bcat HDU 1 `PHTCNTS` fill values made 84 % of bursts look multi-pulse.
  - Self-copy injections shared the target's noise (recovery 83 % vs 37 %).
  - Injections whose noise matches the χ² errors exactly pass χ² by construction: inject a measured band mismatch.
  - A ρ threshold chosen so that k = 0 (ρ > 0.90) is post hoc and illustrative, not a limit.
- **Next:** CHIME/FRB Catalog 2 (the proxy resets CANFAR downloads); TTE light curves for short and faint bursts; an
  s ≠ 1 chain with energy-channel mapping; a generative pulse-model null.

## 2026-10-09: S2 flat-kernel SN residuals: no flat-kernel term; γ < 0.025 mag per unit T/⟨T⟩ at α = 2 (D-070)
- Hypothesis (A3 P2b): SN Ia residuals track a flat-kernel foreground column ∫(1+δ)^α dχ, with sign +γ (fainter),
  after the lensing-kernel column is fitted. Ordinary mimics: lensing magnification, grey dust (colour), host-group
  overlap, leverage of a few sightlines, disc coverage, shot noise in the column (regression dilution).
- Data: Pantheon+ (944 unique Hubble-flow SNe, z 0.1–1.3) and LS DR9 photo-z galaxies (countmap selection, dereddened
  z < 21 mag, 2′ discs, 32.3 k galaxies). `scripts/s2_flat_kernel.py`, `results/s2_flat_kernel/`.
- **α = 2 (A3's fiducial), 505 SNe** (shells expecting ≥ 1 galaxy, so z_s ≳ 0.2; coverage and 5σ cuts remove 15):
  γ_F = −0.0003 ± 0.0018 per unit X (scramble p = 0.83); 1 % trimmed +0.0024 ± 0.0043; no colour term
  (−0.0017 ± 0.0012). Dilution λ = 0.92 (0.75 trimmed). Whole-chain injection (γ = 0.01 on full counts, measured on
  half-thinned counts, 20 trials) recovers 1.04 (full) / 0.78 (trimmed) of the input; the limit is divided by 0.78.
  **One-sided 95 %: γ < 0.025 mag per unit galaxy-traced T/⟨T⟩.** A3's fiducial is 0.01–0.04 (B-on-A3 expected a
  ~0.015 reach), and its kill threshold is 0.005. Converting to a matter column (bias b ~ 1–2, ASSUMPTION) weakens the
  limit by up to ~b².
- Lensing column: γ_L = −0.017 ± 0.013 (the lensing sign, p = 0.21). The positive control is not detected, as
  expected at this N (Smith+2014: 1.4σ with 608 SNe).
- **Failed approaches (rules):**
  - The linear (α = 1) flat column is 0.996-correlated with the lensing column in 2′ disc counts. It cannot separate
    the kernels: the chain injection is not recovered, so it sets no limit.
  - N(N−1)/E in shells with E ≪ 1 (z_g ≈ 0.045 in a 2′ disc) gave X ≈ 20–54 from 3–5 galaxies. These sightlines
    drove a spurious "γ < 0.0093" in the first pass. Require E ≥ 1 per shell.
  - Scrambled-column injections recover γ exactly but cannot see regression dilution. Use the Poisson-only λ and the
    thinned-count chain injection. λ on a trimmed sample must trim the simulations too (found by /code-review).
  - Raw `mag_z` with no maskbits/brick_primary/DUP cuts was the first query; use the repository's countmap selection.
- **Next:** DES-SN5YR + DES Y3 Gold (Shah+2024's setup: lensing detected at 6σ, the positive control; deeper
  galaxies give more shells with E ≥ 1); the full Pantheon+ covariance in place of the diagonal errors.

## 2026-10-09: Owner direction: System A/B hypothesis rounds; round 1 (3 worlds, 3 reviews, 3 conditional survivors) (D-069)
- Owner ideas (distance self-consistency, missing light with paired excess, transient connectivity, causal event
  network, Ontological Reset). Distance self-consistency was never tested here; the deficit half of missing light is
  W3/W5.
- System A (no literature): A1 states + transitions; A2 no identity, one quantity "carry"; A3 bridged Markov
  substrate with a fixed pattern of distance disagreement. System B (verified references) failed 14 of 17
  predictions (plus A2's foundations). All three link mechanisms are disordered locality (arXiv:0903.5303) renamed, and achromatic dimming
  is the known cosmic-opacity test.
- **Survivors (conditional):** S1 burst twins (GRB/FRB, wide separation, any delay: untested by 2006.07095 and
  2204.06014); S2 flat-kernel SN residuals (new ~0.015 mag limit reachable); S3 hybrid images (limit only).
- B corrected A1's "blindness theorem": a timing dependence between events ≳ 0.1° apart is provably spacelike at Gpc distances with spectroscopic redshifts (B-est); the
  obstacle is chance coincidences and common causes.
- **Next:** S1 on the Fermi GBM catalogue and CHIME/FRB Catalog 2, with time-scrambled nulls and lensing/duplicates as
  positive controls (docs/hypotheses/round-1/summary.md).
## 2026-10-09: W3 MOA-II six fields null; limits withdrawn after review (D-068, #95)
- Cloud runs streamed gb11, gb16, gb19, gb20, gb21 and gb22 (296,618 Cut-0 light curves; no tar on disk): 234 flags,
  **0 survive** (vetting records for gb20-R-4-0-49379 and gb19-R-4-4-31159; gb11 contact sheet inspected: eclipse
  dips, repeated deficits, unsampled features). New tests: `exotic_in_domain`, `smooth_dip`, `feature_bracketed`,
  `step_ramp`. `derived`.
- **Limits withdrawn:** `/code-review` found that injections were vetted against the lenient 14.2 mag default
  reference flux, while real flags used their own magnitude, so efficiencies were biased high. Injections now use
  I_s; `CHAIN_VERSION` makes `limit`/`combine` refuse old tables. Other fixes: a truncated tar looped forever in
  `read_segment`; a 200 reply skipped the size pin; the Gaia XMatch is retried, and a failure marks flags incomplete.
- **Failed approaches (rules):** a fresh cloud venv without the `mulens` extra skipped the parallax and binary-lens
  tests silently (the stages now refuse to run); `pkill -f` killed the calling shell again (kill by PID).
- **Handoff / next:** a run that died at 03:16 left gb11's injections unfinished; it was taken over at 05:12. Re-run
  `w3_moa.py --field gbN run-field` for the six fields (injections + limit, ~20 min each), then `combine`, in a new
  `[field: W3 MOA-II limits]` PR; then more Nunota Table 1 fields.

## 2026-10-09: W5/W1 Euclid Q1 radial-shear survey: all Deep Fields (60 deg²) null; R calibrated (D-067)
- Hypothesis as D-066 (negative mass shears background galaxies radially). Ordinary radial patterns: PSF-anisotropy
  gradients, blends, tile edges; known clusters must give the opposite (tangential) sign.
- **R = 0.56 ± 0.16** (z_s = 1, scaled by √(χ²/dof); 0.50–0.67 for z_s = 0.8–1.2) from the 4 SZ clusters against
  NFW haloes of their M500: the assumed R = 0.5 is consistent.
- **All 344 Q1 tiles of EDF-F/S/N** fetched by `tileid` (4.78 M rows, 4.60 M of them galaxies; 25 min) and screened at θ_E = 1′, 2′, 4′:
  **0 flags** (field maxima S = 3.3–4.4 against thresholds 4.3–5.1); known clusters 8/9 negative (EDF-S minimum is
  ACT-CL J0405.9-4915). Injection efficiency 0.43–0.58 at 1′ (no limit: below the 0.5 gate), 1.0 at 2′–4′.
  **n₉₅ ≈ 0.049 / 0.051 deg⁻²** at θ_E = 2′ / 4′. With D-063, negative point masses are limited from 2′ to 32′.
- **Failed approaches (rules):** injecting into the observed moments before the PSF deconvolution boosted the
  injected shear ~1.6× over the calibrated R (found by /code-review before merge; the first run's 1′ limit 0.062 deg⁻²
  is withdrawn and the D-066 pilot efficiencies are optimistic): inject where R is calibrated. 16 IRSA threads → 504s,
  no gain; killing a fetch truncated a cache file (writes
  are atomic now); `pgrep -f`/`pkill -f` waiters matched their own shell again (wait on the log file).
- **Next:** per-tile star-ellipticity gradient test (data in `survey.json`); θ_E ≤ 1′ needs fainter or better shapes
  (Euclid DR1); DR1 scale-up when public; θ_E ≈ 1° needs a larger contiguous area than Q1.

## 2026-10-09: J0728+2607 decided with an empirical PSF: no light between the images to F814W ≈ 23 (D-064 addendum)
- The PSF is the median of 6 unsaturated Gaia stars in the same HST F814W cutout. The control lens J2308+3201 is
  detected (S/N 49). J0728's residual is centred on its images, and after the halo correction there is no light
  between them (S/N 1.6). Whole-chain injections are recovered to F814W = 23, ≥ 1.8 mag below any ordinary lens.
  J0130+0725 has 1 usable star, so it has no empirical-PSF result.
- Both D-064 HST pairs therefore have no visible deflector; binary quasars remain the untested ordinary explanation
  (spectra of both images, or time delays, are needed).
- **Failed approach:** the lens-vs-mirror aperture test. The control gives only 3.1σ, because real lens positions
  depart from the SIS flux-ratio rule.
## 2026-10-09: W5/W1 radial-shear screen on Euclid Q1 MER shapes: pilot null, first limits at θ_E = 1–2′ (D-066)
- Hypothesis: a negative-mass lens shears background galaxies radially; ordinary mass gives tangential shear.
- **Convention found wrong in the archive docs:** MER `position_angle` is PA east of north (25 VIS cutouts, median
  |Δ| 0.78°), not THETA_IMAGE "CCW/x". Four SZ clusters in EDF-S then show tangential shear (S = −1.5 to −5.0).
- Pilot: 0.3° discs in EDF-F and EDF-S, θ_E = 30″/1′/2′: **0 flags** (field-max p_random 0.07–0.99); off-grid,
  whole-chain injections (R = 0.5 ASSUMPTION) 0.88–1.0 at 1′, 1.0 at 2′, ≤ 0.18 at 30″. n₉₅ ≈ 8.1 deg⁻² (1′),
  12 deg⁻² (2′).
  The DR10 count floor was 6′.
- **Failed approaches (rules):** unquoted `position_angle` breaks IRSA's ADQL parser (quote it); IRSA returns query
  errors as a VOTable with HTTP 200 (check the body); the EDF-N 0.3° row query hung > 15 min; IBE cutouts come
  gzip-compressed; `pkill -f` on a pattern in your own command kills your shell.
- **Next:** calibrate R on the SZ clusters (shear vs. their M500 NFW prediction); scale to all Q1 (63 deg²; fetch
  in ≤ 0.2° discs in parallel, EDF-N too); star-ellipticity maps for PSF gradients; flag vetting via `/vet-candidate`.

## 2026-10-09: Efficiency rules 8–13 for routine cycles (owner text)
- docs/cloud-routine-prompt.md "EFFICIENCY RULES" gets the owner's rules 8–13: merge main before the final review;
  state-file conflict handling (own CHANGELOG block first, both entries kept); one CI wait per head SHA; verify
  outcomes on GitHub; agents and the owner share the DD-Ching account; stop when the next unit needs a human.
- **Owner action:** paste the updated prompt into the routine (`trig_01PNAmgcfqef8CvhPAY8ggbP`).

## 2026-10-09: D-064 addendum: archival HST of the untestable rejected pairs; J0130+0725 has no lens light to F814W ≈ 23
- Coverage: 2 of the 11 untestable pairs have HST F814W imaging (program 17308), and so do 2 controls.
- Method: a two-PSF fit, halo correction, and the residual flux between the images, with empirical sky-aperture
  errors. Validated on both controls (S/N 42, 16) and on whole-chain injections (recovered to F814W = 23).
- **J0130+0725:** no residual (S/N 0.45). The limit F814W ≈ 23.0 is ≈ 3.5 mag below a typical ordinary lens and
  ≥ 0.7 mag below a 2σ under-luminous one. A binary quasar remains the untested ordinary explanation; it needs
  spectra of both images. Not a candidate.
- **J0728+2607:** inconclusive (residuals at the image cores); it needs an empirical PSF.
- **Failed approaches:**
  - the HAP "combined_skycells" product has a WCS that does not describe its pixels;
  - without the halo correction, PSF mismatch alone gives S/N 18–24;
  - white-noise errors on drizzled pixels overstate S/N by ~3.5;
  - a 60-px cutout cannot hold the pair, because the catalogue position is one image.
- **Next:** spectra or two-epoch flux ratios for J0130+0725 (binary vs lens); an empirical PSF for J0728+2607;
  Euclid DR1 when public for the 9 pairs without HST imaging.
## 2026-10-09: W5 in Euclid Q1: deeper counts cannot open θ_E < 6′; shapes could (D-065)
- Hypothesis: Euclid Q1's deeper counts lower the D-063 floor (blind below θ_E ≈ 6′). Measured (IRSA TAP counts,
  three deep fields): VIS < 24.5 extended galaxies 6.8 × 10⁴ deg⁻², 1.81× DR10, same count slope. With the
  clustering-inflated scatter measured in DR10, the count S/N gains only ×1.0–1.4 (Z scatter at 4′ is 1.6× Poisson
  and clustering does not shrink with depth), on 63 instead of 340 deg². Count screen not built.
- Forecast (model_prediction): a radial-shear test on the same galaxies reaches θ_E ≈ 26″ (1.5–3 θ_E annulus, S/N ≥ 6,
  σ_γ = 0.3, ASSUMPTIONs); the shear sign separates a negative-mass lens from ordinary foreground mass.
- **Failed approach (rule):** IRSA TAP does not index plain RA/Dec ranges (0.25 deg² box > 5 min); use
  `CONTAINS(POINT, CIRCLE)` (40 s for 12 k rows).
- **Next:** Euclid Q1 radial-shear screen: PSF-anisotropy check on stars, synthetic shear injections, trial centres
  on a grid, cross-field null (EDF-N/F/S).

## 2026-10-08: D-056 amendment — the LS pair must be the catalogued pair; one entry per lens (W1/W2)
- `lenscats.pair_match` (moved from D-064's `w12_niq`) now gates the D-056 quasar pair test: a status from an LS image
  pair whose separation differs from the catalogued 2θ_E by > 0.5″ is undecided. Only 115252+004733 changed (LS pair
  4.18″ vs 3.34″ expected; the cutout shows an 18.1 mag lens galaxy with an unrelated faint pair). None of the 15
  pair-decided systems has a catalogued θ_E, so the pipeline checks 0 of 15; a one-off manual check of the 3 also in
  SQLS matches (1.88/2.99/2.03″ vs LS 2.00/3.01/2.01″). For quads (≥ 3 LS images) only a pair wider than 2θ_E + 0.5″
  is a mismatch (a fold/cusp pair is closer than 2θ_E); the check applies only to "deflector"/"none" statuses.
- Same lens listed twice beyond the 3″ merge (MG0414+0534, B2114+022, B2319+052; ~11″ apart): decided systems are
  grouped by designation within 30″ (ASSUMPTION; decimal-degree names give no key) over all covered sensitive
  systems, and a deflector at any copy (decided or not) explains the lens. Each had counted once as
  "deflector" and once as "none".
- New limits (typical, `derived`): quasar 3/15 < 0.52, radio 0/10 < 0.30, all **3/25 < 0.31**; conservative 0/5 < 0.60
  (were 0.48 / 0.23 / 0.27 / 0.50). No new unexplained system; the 3 CHITAH pairs stay open as before.
- **Rules:** a pair test must check that its pair is the catalogued one; name-match decided systems before counting N.

## 2026-10-08: Efficiency rules for routine cycles (owner text)
- docs/cloud-routine-prompt.md gets the owner's "EFFICIENCY RULES" after "MOVE FAST, SAFELY": result first, a review
  stopping rule (fix only result/provenance/reproducibility/guarded-file findings, list the rest, ≤ 3 rounds), verify
  the branch after forked skills (they can leave HEAD detached, which stranded two commits on #98), fail fast on
  data access, calibrate before flagging, a 35-minute time box, one unit per cycle.
- **Owner action:** paste the updated prompt into the routine (`trig_01PNAmgcfqef8CvhPAY8ggbP`).

## 2026-10-08: W5 count deficits in Legacy Surveys DR10: 340.5 deg² null, first W5 limit (D-063, #94)
- Two sessions (a cloud run's 10° pilot, then a worktree worker on the full 20° × 10° regions; see the coordination
  entry below). DR10 Tractor galaxies (r < 23.5) counted per `nest4096` HEALPix pixel on the Data Lab server
  (~170 MB, not a catalogue download); predicted deficit profile from `exotic_sim.count_ratio` with the measured
  number-count slope (`model_prediction`): ~10 % of galaxies inside θ_E missing, ratio 0.02 at θ/θ_E = 0.1.
- Screen: matched filter at θ_E = 2–32′ over desA (RA 20–40°) and desB (RA 50–70°), Dec −30 to −20; cross-region
  null calibrated on vetted peaks (galaxy clustering makes Poisson errors 1.1–5.8× too small). 247,361 peaks →
  **40 flags → 0 survivors** (NGC 1398 sky over-subtraction ×3, bright stars, depth/tile edges; the rest consistent
  with the null). Contact sheet inspected by the worker and the coordinator. `derived`.
- 5,232 injections through screen + vetting: efficiency 0.50–0.73 for θ_E = 8–32′, 0 below 4′. **95 % limit on the
  sky density of W5 lenses n₉₅ ≈ 0.012–0.018 deg⁻² at θ_E = 8–32′** (≈ 3 × 10¹⁰–5 × 10¹¹ M☉ at 1 kpc, 3 × 10¹³–5 ×
  10¹⁴ M☉ at 1 Mpc; geometry ASSUMPTION). Untestable below θ_E ≈ 6′ with DR10 counts.
- **Failed approaches (rules):** Data Lab ADQL rejects sub-selects, CASE, SIGN and GROUP BY on expressions (group by
  `nest4096` only); RA/Dec chunks split edge pixels — sum them, or every chunk border looks like a deficit; an
  unbounded bright-end count slope makes the profile blow up at x → 0 (fix 0.6); a null from the other region's raw
  peaks inherits its artefacts (vet them first); veto radii growing with θ_E removed 90 % of random positions at 32′
  (veto only mimics that can empty ≥ 10 % of the core); HyperLEDA returns sexagesimal unless `_RAJ2000`/`_DEJ2000`
  are requested; a large-galaxy veto is needed (sky over-subtraction around NGC 1398); `pkill -f` killed the calling
  shell; JSON writers must end the file with a newline (pre-commit end-of-file-fixer failed CI twice).
- **Next:** deeper counts (HSC, Euclid) for θ_E < 6′; larger contiguous area for θ_E ≈ 1°; review leftovers: number
  counts divided by the full box area (small bias), per-job rebuild of region state in `inject`.

## 2026-10-08: W1/W2 in rejected lensed-quasar pairs: LS DR10 cannot decide them (D-064)
- Hypothesis: a dark deflector hides among pairs rejected as lenses for lack of a lens galaxy (Lemon 2023 UQP/QSO
  pair; SQLS "no lensing object", "QSO pair", "binary"). 123 rejected and 106 control lenses (≤ 3″) went through the
  D-056 chain.
- **Control efficiency 0 / 5** (1.9–2.6″; lens light blended into the images, fitted as PSFs): an LS "none" at these
  separations carries no information. Rejected: 24 "none". Of these, 10 are colour-mismatched, 2 are catalogued
  binaries and 1 has two redshifts; 11 are untestable. No limit, no candidate.
- **Failed approaches:** several input-format traps (sexagesimal Hennawi coordinates, SQLS two-row pairs, Lemon
  `z2` semantics, time-stamped VizieR headers) and sample-definition bugs were caught in review and fixed; the list is
  in D-064 "Evidence".
- **Next:** HST/Euclid/HSC image models or spectra for the 11 colour-matched pairs; the LaTeX-only NIQ tables.

## 2026-10-08: W3 MOA-II: calibrated baseline test, LF-drawn injections, streaming pipeline; gb22 re-run null (D-068)
- Cloud runs (session that opened #95, taken over at 23:12 UTC after 35 min idle to land it). The variable-baseline
  threshold is now the 95th percentile of the field's quiet χ²/dof (5.31 in gb22; ASSUMPTION), injections are drawn
  from the luminosity function, 200 per cell.
- gb22: same 30 flags as D-062 (event IDs identical; contact sheet inspected in D-062), **0 survivors**.
  **Γ₉₅ ≈ 1.1–3.3 × 10⁻⁶ per star per year for t_E = 10–300 d, 4–7 × 10⁻⁶ at 3 d** (103 / 2,000 recovered,
  0 / 400 PSPL controls; `derived`, N_s ASSUMPTION). Supersedes D-062's numbers.
- Streaming per-field pipeline (`moa_stream`, `w3_moa.py --field`): no tar on disk; gb22 by HTTP in 81 s;
  258 light curves/s on gb21 (test only, no gb21 result yet).
- **Failed approach:** a parent process reading ranges for its workers was OOM-killed on gb21.
- **Handoff / next:** `w3_moa.py --field gbN run-field` for the Nunota et al. 2024 Table 1 fields, smallest first
  (gb21 12.3 GB, gb20 15.2 GB, gb19 16.3 GB …; sizes in docs/exotic_limits.md), then `combine`.

## 2026-10-08: Coordination and dispatch rules for concurrent sessions (owner text)
- Two sessions worked PR #94 (W5) at once: a cloud run started from its 20:39 skeleton, another session pushed the full
  screen at 21:14, and the run's push was rejected (its pilot is parked on `claude/w5-clustered-null`, findings on #94).
  Commit-age heuristics cannot see a session that is coding but has not pushed.
- docs/cloud-routine-prompt.md gets the owner's "COORDINATION AND DISPATCH" section (dispatch first; `claimed` label +
  claim comment with a 10-minute heartbeat, stale after 20; re-check before every push, `-alt` branch on collision;
  "D-069" until merge). It replaces the 15-minute commit-age rule; docs/operations.md and its label table follow.
- **Owner action:** paste the new prompt into the routine (`trig_01PNAmgcfqef8CvhPAY8ggbP`); this file is only the copy.

## 2026-10-08: Governance — owner decisions on scope, parallelism, cloud disk and layout
- Owner direction (2026-10-08, given by the owner in the session that opened this PR) with a one-time
  authorisation to edit CLAUDE.md, including "Owner decisions", in this single PR and to merge it once CI is green
  and `/code-review` findings are fixed: four owner-decision bullets added verbatim (scope: any public dataset; smart
  parallelism and `[field: <unit>]` claim PRs; cloud disk streaming; layout). "Prefer single-thread work" removed
  from Budget. Later edits to "Owner decisions" again need the owner.
- Layout: root CLAUDE.md keeps owner decisions, merge policy, budget and pointers; module rules moved to
  `src/jwst_anomaly/CLAUDE.md` (stage contracts, signature layer), `scripts/CLAUDE.md` (screen / vet / inject /
  limit conventions, parallel topology) and `data/manifests/CLAUDE.md` (data, manifests, cloud disk). New
  directory-scoped skills `scripts/.claude/skills/w3-survey` and `w12-lenscats` carry the recipes and every
  failed-approach rule recorded for those searches; a `w5-counts` skill follows when W5 (#94) lands.
- Inventory before the change: one CLAUDE.md (root, 97 lines) and three root skills (`research-cycle`,
  `reuse-check`, `vet-candidate`), kept at the root; `research-cycle` now points to the new files and the claim rule.

## 2026-10-08: W3 MOA-II gb22 limit corrected: injections re-run after the `s_min` review fix (D-062)
- #92's limit (Γ₉₅ ≈ 0.5–5 × 10⁻⁶, 171 / 600 recovered) came from injections run before the review fix that made
  the pre-screen `s_min` the weaker of the two significances; the merged code already has the fix. Re-run of the whole
  chain on that code: **101 / 600** W3 injections recovered, 0 / 100 PSPL controls; **Γ₉₅ ≈ 1.2–4.4 × 10⁻⁶ per star per
  year for t_E = 10–300 d, 0.6–1.1 × 10⁻⁵ at 3 d** (`derived`; N_s ASSUMPTION unchanged). The real-data result is
  unchanged and reproduced with main's code: 30 flags, 0 survivors. Tracked fit table regenerated.
- Largest efficiency loss: the variable-baseline test (73 of 188 vetted injections; 35 % of quiet carriers have
  χ²/dof > 2 alone). **Rule:** re-run injections after any pre-screen change before quoting a limit.

## 2026-10-08: W3 in MOA-II Cut-0 light curves (gb22): 30 flags, 0 survivors, first W3 rate limit (D-062)
- Cloud runs (two sessions merged on `claude/w3-moa`). Hypothesis: the MOA-II 9-year release publishes every Cut-0
  object (positive *or negative* difference-image detections) before any bump cut, so unlike OGLE (0 / 600) and
  Gaia (0 / 240) its selection should keep W3 dimming events. `gb22.tar` (3.5 GB, smallest field, sha256 pinned).
- Pre-screen on all 18,599 light curves: 1,058 shape passes, **30** after the shared-epoch tests (1,022 removed at
  field-wide shared epochs, 6 at chip-wide ones); 0 / 100 PSPL controls pass. 30 flags (ΔBIC < −10), **0 survive
  vetting** (funnel and the three eclipse-like dips in docs/exotic_limits.md "W3 in MOA-II"). `derived`.
- Injection-recovery through Cut-0 emulation, pre-screen, fit and vetting (600 W3, 100 PSPL): recovered 8–53 % of
  injections per cell. **Γ₉₅ ≈ 0.5–5 × 10⁻⁶ per monitored star per year** for t_E = 3–300 d, strongest at ~30 d
  (N_s = 3.5 × 10⁶ is an ASSUMPTION from Nunota et al.'s N_s-per-object ratio; 1.43× weaker at its low end).
- **Failed approaches:** fitting all 1,058 shape passes (chunk 1/8 flagged 131 / 133: dip-shaped variables at
  shared epochs prefer negative-flux models; superseded by the shared-epoch cut, table kept as
  `fits_gb22_chunk1of8.ecsv.gz`). The first vetting chain left 9 survivors; the contact sheet showed one- or
  two-night drops and flat dips without caustic spikes, so the eclipse model, chip-level shared-epoch test and
  ≥ 3-night rule were added (their cost to W3 is in the injection numbers). Waiting with `pgrep -f`/`pkill -f`
  matches the waiting shell itself; wait on a log line or output file.
- Reproduced in a later cloud run from the tracked fit table (`prescreen`, `merge-chunks --n 1`, `vet`, `sheet`).
- Final `/code-review` fixes: Pool workers get the MOA fit bounds and shared-epoch populations through an
  initializer (spawned workers on Windows inherited neither, so the shared-epoch cut was silently skipped there);
  `fit --chunk` writes its own file instead of replacing the table `vet` reads; `merge-chunks` also checks the
  pre-screen `Params`; the sheet labels a PAR winner's PSPL curve as such.
- **Next:** a field with a published N_s (Nunota et al. 2024 Table 1) to make the limit model-light; the Cut-0
  spurious-detection filters are not emulated, so ε (and the limit) are optimistic by an unknown factor.

## 2026-10-08: W3 in the Gaia DR3 microlensing candidates: the published selection rejects W3 too (D-061)
- Cloud run. Hypothesis: the Gaia DR3 candidates (363; Wyrzykowski et al. 2023) are selected less PSPL-shaped than
  Mróz et al., so they could limit W3. Tested the selection before fitting, as D-057 requires.
- New `gaia_mulens.GaiaDR3Microlensing` adapter (TAP + DataLink epoch photometry, 8 parallel batches of 12 ids,
  ~3 s per source on the server; Table D.1 sample labels from the pinned arXiv source) and `scripts/w3_gaia.py`.
- Emulated Sample A cuts pass 143 / 163 real Sample A events. W3 injections: **2 / 240 selected, 0 / 240 selected
  and flagged**; PSPL controls 17 / 120. W3 dimming fails skewness < 0 and the skew–Abbe cut, as designed for
  brightenings. The fits of all 363 give one flag (4053892503992268288, ΔBIC −40.3). It is an event truncated at the
  window end on a variable baseline (light curve inspected), not a candidate.
- **Failed approaches (rules):** the Extractor cuts (n points, duration > 135 d, max σ > 50) cannot be emulated from
  the paper. The guessed definitions fail 126 / 163 real events, so they are left out. A single-id DataLink request
  answers with bare CSV, not a zip. Truncated chunked replies happen, so retry them.
- **Next:** W3 needs light curves taken before any microlensing selection. Gaia DR3 has epoch photometry only for
  its variable sources (vari_summary; ~11.7 M per the DR3 release, recheck), selected by variability, not shape. Next, check whether W3 survives that
  classifier (`vari_classifier_result`) by injection, and whether a sky-region subset is small enough to screen.
  Other options: KMTNet public seasons; OGLE EWS (owner decision, terms).

## 2026-10-08: W2 deflector test at HST resolution from the Hubble Source Catalog: not decisive (D-060)
- Cloud run. Hypothesis: HST resolution decides the lensed quasars that Legacy Surveys left blended or too close
  (D-056). `scripts/w12_hsc_probe.py`: HSC v3 summary sources within 4″ of each of the 444 galaxy-scale quasar/radio
  systems (MAST catalogs API, 58 s); ≥ 2 point sources (CI < 1.3) are the images, an extended source (CI ≥ 1.5)
  near their centroid and > 0.2″ from an image is the deflector; sources in < 2 HSC images are dropped as likely
  artifacts (MAST's recommendation; #90 review) (ASSUMPTIONs in `Params`).
- 71 of 444 systems have HSC sources in ≥ 2 HSC images (91 with any). Validation on systems with a published lens redshift (a lens galaxy is known
  to exist): 13 deflector, 15 none, 38 undecided → **efficiency 13/28 = 0.46** (`derived`; 15/35 = 0.43 without the
  artifact cut). Misses include quads and doubles (13 of 16 "none" have 2 point images). In four inspected misses (H1413+117, HE1104−1805, SBS0909+532,
  HE2149−2745) the HSC rows within 4″ are only the quasar images: the lens galaxy is absent from the catalogue, not
  mis-typed (likely lost in the quasar PSF; hypothesis, no cutouts inspected). Without a lens redshift: 1 none
  (HS0810+2554), 4 undecided. The 3 open SuGOHI IX pairs (D-056) have no HSC sources.
- **Failed approach (rule):** HST *catalogue* photometry cannot decide a dark deflector in lensed quasars — a
  "none" is more likely a missed lens (0.54) than a dark one. No limit, no candidate; HS0810+2554 is not flagged.
- **Next:** PSF-subtracted HST image modelling (e.g. drizzled frames from MAST, quasar PSF + Sérsic fit) validated
  on the same known-lens set, or HSC PDR3 photometry; until then W2 in wide imaging stays at D-056.

## 2026-10-08: Warp literature check: still nothing testable
- Subagent search (arXiv API 2023–2026, INSPIRE citations of Clough et al. 2024): no imaging or lensing prediction
  for a distant observer; Lentz & Felton 2024 give order-of-magnitude EM fluxes for a bubble 100 lyr away but no
  template that separates it from ordinary transients (found by review); the collapse-burst waveform is not public; an O3 search for superluminal-source GW
  bursts (Kuwahara & Cannon 2023) is already null. D-047 stands; recorded in SOURCES.md and docs/exotic_lensing.md.

## 2026-10-08: W3 OGLE bulge (all 5,790 events): no candidate; the published selection rejects every W3 event (D-057)
- Worktree worker, unbounded π_E (predates D-058; bounding can only add flags). Bulge: 0 fit failures; best ordinary
  PSPL 5,377 / PAR 401 / FSPL 12; ΔBIC(best exotic) 5/50/95 % = −3.6 / 5.7 / 12.0; 127 flags < −10 (`derived`).
- Vetting, cumulative: 127 → 113 refit all ordinary → 80 robust errors → 73 variable baseline → 14 season offsets →
  9 season drifts → 7 binary source/lens, VSX/Gaia, arXiv → 1 `feature_coverage` → 1 jackknife → **0** two unrelated
  events (new `revet` tests: ≥ 3 epochs where the models differ by > 3σ; drop up to 3 influential epochs keeping ≥ 3 in
  the feature; two independent PSPL bumps). BLG519.21.110304's exotic spikes sat on the 2011 event and a 1-day bump in
  2015 (two PSPL bumps better by ΔBIC 24.4). Disk: 6 → 0.
  Contact sheet of the 7 late survivors inspected. The D-059 chunk survivors fail `feature_coverage` here.
- Injections: 600 W3 events (n = 1, ε < 0; t_E 3–300 d, ρ 0.01/0.1) on real bulge cadences + 300 PSPL controls. The
  fitter flags 42–97 %, but **0 / 600 pass the emulated Mróz selection** (controls 15–43 %; cuts failed most: one
  bump, PSPL χ², χ₃₊). The emulation passes 63.9 % of the real selected events (somewhat stricter). No rate limit is
  derivable; ε_W3/ε_PSPL < 0.12–0.33 (95 %). Wall time ≈ 5 CPU h (bulge fit 10.4 ks, vet 6.6 ks, inject 2.0 ks).
- **Failed approaches (rules):** exotic fits started only from the PSPL solution miss the W3 geometry — start with
  caustic spikes on pairs of maxima and on absolute t_E; ΔBIC alone is not a candidate test (season blends and
  feature coverage remove 120 of 127); a jackknife must keep ≥ 3 epochs in the exotic feature or it kills real short
  events; an exotic fit whose spikes sit on two bumps years apart needs the two-unrelated-events test; pin BLAS threads (`OMP_NUM_THREADS=1`) with process pools; a published
  PSPL-selected sample cannot constrain a non-PSPL signal — inject through its selection before fitting it.

## 2026-10-08: W3 OGLE bulge, chunks 2–3/12: 20 flags, no candidate; chunk tables tracked (D-059)
- Cloud run. Chunk 1/12's fit table lived only in the ephemeral session and is lost. `fit --chunk K/N` now also
  writes a deterministic gzipped copy to `results/w3_ogle/` (~0.22 MB per chunk); `merge-chunks --n 12` joins
  chunks 1..12 into the table `vet` reads and marks it the whole sample only when every chunk is present, fitted
  with the current `Params` and holds exactly its own events (none skipped) (D-059). A chunk takes ~9 min on 4 cores (not ~17).
- Chunk 2/12 (483 events, 0 errors): best ordinary PSPL 454 / PAR 28 / FSPL 1; ΔBIC(min exotic) 5/25/50/75/95 % =
  −4.7 / 3.8 / 5.8 / 6.6 / 11.2; 49 below 0, 9 flags below −10 (`derived`). `vet`: 8 fail; **BLG624.18.69573**
  (no EWS name; t_E ≈ 180–240 d, best ordinary PAR) passes every automated test (N1neg ΔBIC −19.0 vs PAR; season
  offsets −15.0, drifts −15.5; binary source / lens −10.1; 0 VSX / Gaia matches). Contact sheet and residuals
  inspected: the N1neg model puts its first caustic spike inside a season gap (no data at t − t0 ∈ [−50, 0] d; the
  models differ by > 5 % over [−89, −7] d); its Δχ² comes from 2 peak points (−9.4) and 16 post-peak points (−6.7).
  An unsampled caustic plus a sparsely sampled peak is not evidence: not a candidate (ASSUMPTION-level judgement).
- Chunk 3/12 (483 events, 0 errors): PSPL 447 / PAR 36 / FSPL 0; ΔBIC(min) 5/50/95 % = −2.6 / 5.7 / 11.1; 39 below
  0, 11 flags; **0 survive** `vet` (season offsets/drifts remove 10, the refit of all ordinary models the 11th; one
  VSX match). Contact sheet inspected; in several flags the exotic and ordinary curves also differ mainly in gaps
  (e.g. BLG597.28.9837 has no peak data).
- **Failed approach:** chaining chunk runs with `while pgrep -f 'chunk 2/12'` — the waiting shell matches its own
  pattern and never starts the next chunk.
- **Next:** a `gap_coverage` vetting test (require data where the exotic and best ordinary models differ, else the
  flag fails); refit chunk 1 and fit chunks 4–12 (two or three per run); `merge-chunks`, `vet`, `sheet`; the
  empirical ΔBIC null and xallarap fit for BLG667.04.62161 (scratch null-simulation design: PSPL best fit plus white
  noise, and plus season-wise circularly shifted residuals); then `inject` / `limit`.

## 2026-10-08: W3 OGLE bulge, chunk 1/12 (483 events): one marginal flag survives automated vetting
- Cloud run. `w3_microlensing.py fit --chunk K/N` fits events K−1, K−1+N, … so sessions fit disjoint, field-balanced
  parts of the bulge sample (measured ~10 s CPU per bulge event, ~4 h for all 5,790 on 4 cores; one chunk of 12 is
  ~17 min wall). Chunk 1/12: 483 events, 0 errors; best ordinary PSPL 449 / PAR 32 / FSPL 2; ΔBIC(min exotic)
  5/25/50/75/95 % = −3.5 / 3.7 / 5.6 / 6.5 / 12.4; 41 below 0, 12 flags below −10 (`derived`).
- `vet`: 11 of 12 fail; **BLG667.04.62161 (OGLE-2015-BLG-1250) passes every automated test**: E2neg ΔBIC −12.1 vs
  PSPL; season offsets −12.7, season drifts −12.4, binary source / binary lens no better than PSPL, 0 outliers,
  baseline χ²/dof 0.87, 0 arXiv records, no VSX / Gaia variable within 1″. Contact sheet inspected: faint source
  (peak flux ~2× baseline), large scatter, a flattened peak and a few low points ~+20…+50 d; the E2neg plateau fits
  those. ASSUMPTION-level judgement: marginal, not a candidate — with 483 trials and 12 flags below −10 from a
  heavy-tailed ΔBIC distribution, one −12 survivor is expected without any exotic lens; untested ordinary
  explanations: xallarap, per-season error underestimation near the peak, blending/difference-imaging systematics
  of a faint source, and a calibrated null (the injection/limit stage).
- **Next:** chunks 2–12 (one per run: `fit --chunk K/12`, then `vet` / `sheet`); for BLG667.04.62161, an
  empirical ΔBIC null from the same chunk's PSPL-simulated light curves (does −12 occur at rate ≥ 1/483?) and an
  xallarap fit before any further attention; then `inject` / `limit`. `limit` refuses vetting of a single chunk
  (#86 Codex), so a `merge-chunks` step (concatenate `fits_bulge2019_chunk*of12.ecsv`, then `vet`) comes first.

## 2026-10-08: W3 OGLE disk re-fit with bounded parallax: still null (D-058)
- Cloud run. ASSUMPTION `Params.pie_max = 5`: PAR fits with |π_E| > 5 are rejected in every fit and vetting refit
  (the unbounded fits reached π_E ~ 30–1,400). Disk (460 events, 376 s): best ordinary PSPL 408 / PAR 52 / FSPL 0;
  36 of 368 PAR fits sit on the bound; ΔBIC(min exotic) 5/50/95 % = −4.0 / 3.6 / 6.9.
- 7 flags (was 6; new GD1217.10.8703 at ΔBIC −10.0, `E2pos`), **0 survive** `vet` (all tests complete). The new flag
  is four post-peak points 0.15–0.35 below baseline that neither model fits; per-season offsets remove it (ΔBIC 0.9).
  Contact sheet inspected.
- Absorption check (simulated: 40 E2pos/N1neg injections, 700 uniform epochs, white noise σ = 0.05–0.3): flags 25
  bounded vs 25 unbounded; ΔBIC shifts ≤ 0.46. On this cadence unbounded parallax does not absorb exotic signals,
  so the bound is a physical prior, not a sensitivity gain. Not tested: seasonal gaps and correlated systematics.
- Environment: install the `mulens` extra (`-e ".[dev,cloud,mulens]"`); without MulensModel `fit` silently skips PAR.
- Follow-up (#84 Codex): checkpoint rows carry a `Params` hash; `fit` refits rows from other Params, so a chunked
  bulge run never mixes bounded and unbounded parallax fits.
- **Next:** bulge `fit` in chunks or locally, then `vet` / `sheet`; `inject` / `limit` with season-drift vetting.

## 2026-10-08: W1/W2 in published lens catalogues: no dark deflector; weak limits (D-056)
- Worktree worker: lenscat (32,838), Euclid Q1 Discovery Engine (2,584) and SuGOHI (3,961) merged into 35,862 systems
  (`src/jwst_anomaly/lenscats.py`, `scripts/w12_lenscats.py`; pinned by sha256). Deflector test in Legacy Surveys
  DR10 Tractor; footprint and depth from the DR10 brick summary, not from detected sources.
- 17,555 galaxy-scale systems in the footprint. Galaxy-finder (17,102) and sub-mm (110) systems cannot show a dark lens
  and give no limit; only lensed-quasar (325) and radio-interferometric (18) systems are tested (pair test: two point
  images, nothing bright enough near the expected deflector). Blended, too-close and faint-galaxy cases are undecided.
- 29 decided (13 with a deflector, 16 without); 13 of the 16 have a literature lens galaxy, and 3 SuGOHI IX CHITAH
  pairs (090434−005328, 091517+040747, 104122−005618) are open only in the typical variant — a lens below the local
  LS depth explains them conservatively. Not candidates. Cutout sheets inspected.
- 95 % limits on the dark-deflector fraction, test completeness assumed (not measured): typical f_dark < 0.48
  (quasar, k = 3, N = 16), < 0.23 (radio, k = 0, N = 13), < 0.27 (all, k = 3, N = 29); conservative < 0.50 (quasar,
  N = 6). Earlier 1.5 × 10⁻⁴ / 8.2 × 10⁻³ / 0.13 are withdrawn (PR #81 reviews). No W1 geometry (no image positions).
- **Failed approaches (rules):** a limit is valid only over systems where the test could have found the signal —
  prove it by injection; a recovery factor from deleting deflectors and re-running the same code is 1 by
  construction; coverage must come from footprint/depth products, never from "a source nearby"; evaluate exclusion
  flags on every system; Data Lab TAP takes no table uploads or q3c (batch box ORs); lenscat types cluster-survey
  entries as "galaxy", has AGEL declination and SPT position errors and rounded positions, and keeps rejected
  candidates; "no lens redshift" ≠ "no lens".

## 2026-10-08: W3 OGLE-IV disk sample: null (D-057)
- Cloud run. `jwst_anomaly.ogle` (Mróz et al. 2019/2020 adapter) and `scripts/w3_microlensing.py`
  (`fit` / `vet` / `sheet` / `inject` / `audit` / `limit` / `manifest` / `summary`). Manifest
  `data/manifests/ogle_mroz.ecsv`. `www.astrouw.edu.pl` reachable from the cloud (2026-10-08).
- **Disk (Mróz 2020, all 460 Table B1 events; 525 s on 4 cores):** best ordinary PSPL 406 / PAR 54 / FSPL 0.
  ΔBIC(min exotic) quantiles 5/50/95 % = −3.9 / 3.6 / 6.9; 6 flags below −10, all `E2pos`. `vet`: 0 survivors;
  every flag loses the exotic preference under per-season baseline offsets and/or drifts (ΔBIC −4.6 … +8.0), and
  BLG568.12.9169 is already −5.1 on refit. arXiv 0 mentions, no VSX / Gaia DR3 variable within 1″. Contact sheet
  inspected: two flags have sparse peak coverage; two have post-peak points below baseline (the Ellis
  demagnification shape) that one season's drift absorbs.
- **Limits:** none yet (injections use bulge light curves); the disk null is a flag count, not a rate limit.
- Review follow-up (#82 Codex): binary-lens α starts were passed in radians to MulensModel (degrees), so only
  0.5–5.8° was searched; fixed and disk re-vetted: still 0 survivors (BL BICs move by ≤ 18). Injection vetting now
  refits PAR with season trends as `vet` does; failed XMatch queries leave a flag unvetted; `limit` refuses a
  zero-event limit unless the bulge vetting is a complete null.
- **Caveats:** unbounded parallax fits reach π_E ~ 30–1,400 (unphysical); they can absorb an exotic signal and cut
  sensitivity. The season-drift test may also absorb real W3 dips: calibrate both with injections.
- Timing: the bulge fit is ~1.1 s/event on 4 cores (~1.8 h for 5,790); `fit` checkpoints to
  `fits_<key>.partial.jsonl`, but cloud disks are ephemeral: fit in chunks per run or locally.
- **Next:** bound π_E (ASSUMPTION, e.g. |π_E| < 5) and re-fit disk; bulge `fit` (local or chunked), `vet`, `sheet`;
  `inject` / `limit` with season-drift vetting inside the injection loop.

## 2026-10-08: W1 shear (aperture-mass) screen: four clusters null; limits 5–8× stronger than radial (D-053)
- Cloud run. `exotic_screens.py shear` builds D-050: PSF-deconvolved catalogue ε, cluster shear removed, spike
  segments vetoed, Schirmer 10″ aperture-mass S/N map, rotation null, B-mode check. `scripts/inject_shear.py` reuses
  D-049's W1 painting.
- **Validation on known signals.** Measured ε along the cluster model's g rises with |g| (MACS0416, Abell 2744), with
  responsivity R = 0.41–0.48, not 1. The screen now removes R g; injected images keep R of their lens shear.
- **Real fields** (Abell 2744, MACS0416, MACS1149, Abell 370; 30.2 arcmin²): **null**. The first run (no spike veto)
  had Abell 370 E 4.51 / B 4.68 and Abell 2744 E 3.92, all p ≤ 0.01 against the rotation null. Diffraction spikes
  were the cause: the veto (77–178 segments per field) brought them to 3.48 / 3.46 and 3.39. B-mode extremes still
  beat the rotation null in three fields, so an E peak must also beat the field's max |S_×| (post hoc,
  conservative). None passes both.
- Injections (200 per field and mass; spike rows never painted): 33 / 197 / 405 of 800 at 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉ (radial 8 / 84 /
  156 of 1,600); 1 at 2 × 10¹¹, 0 at 2 × 10¹⁰. 95 % limits 7.7 × 10³ / 1.3 × 10³ / 6.5 × 10² deg⁻² (radial 6.1 × 10⁴ /
  7.0 × 10³ / 4.0 × 10³). docs/exotic_limits.md.
- **Failed approaches (rules):** subtracting the full model g from catalogue moments (leaves a W1-signed radial
  residual); any radial-alignment statistic without the spike veto; trusting the rotation null without a B-mode
  check; point-mass 1/x² and top-hat filters (lost to Schirmer 10″ in injections).
- Data: the DJA SMACS v7.4 and El Gordo v7.0 photo-z tarballs return 404 (2026-10-08), so these fields are out. MAST
  catalogues and CANUCS DR1 catalogues (~30 MB each) downloaded fine.
- Wall time: 58–168 s per field for 1,000 injections; the base screen takes 6–13 s. Review rounds changed the injection model (spike and
  near-core and unresolved rows not painted, lens change from raw moments); every re-run kept the four real fields
  null. The counts moved from 59/264/459 (first model) to 33/197/405 (final); not painting unresolved rows was the
  largest step (from 50/238/449; docs/exotic_limits.md caveats).
- Final review: painted images now face the spike veto too (409 → 405 at 2 × 10¹³ M☉; limits unchanged at two
  digits). `psf_sigma_px` (now shared with `inject_radial.py`) raises when no S/N > 50 row has a size, where it
  returned NaN. Left as is (maintainability only): the E/B summary is computed in both `cmd_shear` and
  `inject_shear.run_field`; the null recomputes the |e|² noise term per draw.
- **Handoff:** TASKS "JWST focus" 1 W1: lower the B-mode floor (PSF anisotropy, blends), more fields, stacking.
## 2026-10-08: Orphan-pair null (e) fixed, companion-aware null (f): no deep-field excess (D-055)
- Cloud run. Hypothesis: the D-051 flanking-field orphan excess (246 vs 211, P = 0.010) comes from null (e)'s
  colour cell (member i only, non-finite colours in the 0–0.3 bin) or from physical companions the 10–30″
  reference misses.
- `pair_cells` uses both members' colour bins (unordered), a non-finite bin and a ≥ 5-pair cell floor (S/N × size
  fallback); null (f) conditions on 3–6″ pairs. Nine fields re-run (≈ 1 min each, in parallel), orphans unchanged.
  Deep fields: (e) P = 0.13, (f) P = 0.35; clusters P ≥ 0.13. **The excess was a null-model artefact.** Table:
  docs/orphan_pairs.md.
- Injections re-run (6 fields in parallel, ~4 min): no-candidate limits reproduce D-051; background-aware limits
  tighten by ×0.76 (docs/exotic_limits.md). Orphan set unchanged, so D-051's inspected contact sheets stand.
- Not separated: the shares of the cell changes.
- **Handoff:** W2 next is the segmentation-map same_galaxy rule (TASKS "Now" 1); PR #78 (W1 shear) in flight.
## 2026-10-08: Survey-agnostic signature layer; any public dataset in scope (D-054)
- Owner direction: find evidence of traversable wormholes / negative-mass objects or warp-drive spacetimes in any
  public dataset. `jwst_anomaly.signatures` registers W1/W2/W3/W5 (prediction, injection, screens, ordinary
  mimics, limits) and defines the `LightCurveSurvey` / `CatalogueSurvey` adapters.
- Reuse-check: MulensModel (extra `mulens`) for ordinary microlensing fits; OGLE-IV Mróz et al. 2019/2020 samples
  first for W3 (with published efficiencies), then Gaia DR3 `vari_microlensing`, then KMTNet; lens catalogues
  (lenscat, Euclid Q1, SuGOHI) for W1/W2. No published survey light-curve search for negative-mass or Ellis
  events exists, so a W3 limit would be new (owner first). OGLE EWS use waits for the owner (its terms).
- **Handoff:** W3 re-analysis of the Mróz OGLE-IV samples (TASKS "Now" 1).

## 2026-10-08: W3 multi-epoch dimming / inverted-microlensing screen: null, limits (D-052)
- Worktree worker: `scripts/dimming_screen.py` cross-matches per-epoch level-3 catalogues (F200W + F444W), flags
  vanishing, achromatic-dimming and rise-dip-rise sources, vetoes catalogue effects (incl. a `bright_neighbour`
  veto: a source ≥ 100× brighter within 1.5″), and confirms with S3 byte-range forced photometry. Fields:
  NEXUS-Center (8 epochs), MACS0416 (5; F200W baseline 0.35 yr, F444W 3.26 yr), Abell 2744 (3). El Gordo rejected
  (one shared band); JADES deferred.
- 5,177 catalogue flags → 1,441 after catalogue tests → 6 confirmed by forced photometry (MACS0416) → 0 after the
  bright-neighbour veto (all six sit on or beside saturated stars; cutout sheet inspected: the star's wings and
  spikes rotate through the aperture with each epoch's mosaic orientation). No candidate.
- Injection (`exotic_sim.inject_light_curve`, n = 1, ε < 0) with per-copy vetoes: efficiency 0.04–0.24. Headline
  95 % limits (MACS0416 only, the one field with calibrated forced errors, 34 sources): rate < 0.056 per source
  per yr at t_E = 1 yr (umbra fraction τ < 0.18); all fields indicative < 0.015 (τ < 0.049). The per-copy
  single-epoch veto makes full vanishes of two-epoch sources undetectable (main efficiency loss).
- **Failed approaches (rules):** a catalogue non-detection is zero flux only if the source would have been ≥ 10σ;
  vanish only when every testable band vanishes; `is_extended == False` is not a point-source cut (use CI_70_30);
  inject multiplicatively with matched noise; Gaia masks must drop the source's own match before looking for a
  neighbour; forced fluxes need each epoch's pixel solid angle; never credit exposure to sources flagged before
  injection; don't run parallel or multi-target S3 cutout jobs through the proxy (s3fs "bucket does not exist").
- Caveats: forced counts are from the 06:39–07:03 UTC run (later S3 failures), re-calibrated offline; NEXUS and
  Abell 2744 forced errors uncalibrated; PEARLS (MAST lists 2.0.1, headers 3.0.0) + CANUCS processing differ.
- Wall time: screen 4–76 s, injections 20–136 s, forced photometry 3–32 min per field.
- Final /code-review fixes (cloud run): the forced-stage SIMBAD/NED label read non-existent `*_otype` columns
  (always empty; now `best_match_*` of `crossmatch.XMATCH_COLUMNS`); `calibrated` is False when an epoch image was
  unreadable; the dead saturated-star branch of `bright_neighbour` removed (`near_star` covers it). Counts and
  limits unchanged (no survivor reached the cross-match). A failed SIMBAD/NED service is now named in
  `forced.ecsv` meta (`n_<service>` == -1), `inject` also treats `unread_images` as uncalibrated, and
  `check_params` guards the saturated-star / near_star coupling (#77).

## 2026-10-08: Orphan-pair cutout footprints: frame-token polygons, deterministic visit order
- Cloud run. Review follow-ups to #73 that its final squash did not carry: `_in_region` parses `POLYGON ICRS …`
  (a frame token used to match nothing, so every cutout read "outside"); MAST observations are sorted by obs_id
  before "first covering visit" is chosen (archive row order no longer picks the cutout). Counts and limits do
  not depend on either (cutouts only). TASKS: null (e) colour cell asymmetry.
- **Handoff:** TASKS "Now" 1, the D-050 W1 shear screen, is next; it needs the SMACS `_cat.ecsv` and DJA zout.

## 2026-10-08: Dark-deflector (orphan-pair) screen in deep fields, with injection-recovery: null (D-051)
- Worktree worker: `orphan_pairs.py` now reads CANUCS and DJA catalogues through one column layout (D-048 counts
  reproduced bit for bit) and runs on six deep fields: the five CANUCS NIRCam flanking fields and DJA GOODS-N
  (108 arcmin²). `scripts/inject_pairs.py` paints `exotic_sim` point-mass, W2 Ellis and W1 pairs into the real
  catalogues and runs the unchanged screen.
- 355 orphans against 315.4 expected (strictest null, P = 0.015); the excess sits in the flanking fields (246 vs
  211, P = 0.010), GOODS-N matches every null. Read as unmodelled physical companions (lensing would need ~140 dark
  galaxy-mass deflectors per arcmin²); open, not a candidate. 90 top orphans inspected: 50 ordinary (knots,
  satellites, groups, artefacts), 40 faint chance-like pairs. Nothing for `/vet-candidate`.
- Per-deflector efficiency ≤ 0.8 % (point mass, W2) and 0.1–18.6 % (W1, θ_E 0.3–1.5″). Background-aware 95 % limits:
  W1 < 1.3 × 10⁴ deg⁻² at θ_E 1.5″ (4.5 × 10¹¹ M☉); W2 < 2.9 × 10⁵ deg⁻² at 0.7″ (throat ≈ 10 pc). This covers
  θ_E ≤ 1.5″, where `radial` (D-049) is blind. docs/exotic_limits.md, docs/orphan_pairs.md.
- **Failed approaches (rules):** DJA Kron apertures for the same-galaxy rule (2.6× CANUCS; use 3.3 × flux_radius);
  the standalone DJA GOODS-N zout (older catalogue; stream the tarball member); a global null (c) in deep fields
  (under-predicts orphans; use the conditioned null (e)); unretried S3 reads (spurious NoSuchBucket via the proxy).
- Downloads > 200 MB (GOODS-N catalogue 224 MB, photo-z tarball 371 MB streamed) stated in D-051.
- Wall time: 3–20 s per field search; 190–266 s per field of injections.

## 2026-10-08: W1 limits re-run: mass-parametrised, blend-aware, independent nulls (D-049 update)
- #70 merged an intermediate version. This re-run fixes the review findings: one lens mass with θ_E per source
  redshift (photo-z, else z_s = 2), overlapping image pairs painted as one blend, an independent 200-draw null per
  batch of 10 trials, screen grid/null/defaults shared with `cmd_radial` (byte-identical SMACS output), a stated
  S/N ≥ 5 detection floor, measured footprint-border excess (3–16 %).
- Recovered of 1,600 per mass (2 × 10¹⁰ / 2 × 10¹¹ / 2 × 10¹² / 8 × 10¹² / 2 × 10¹³ M☉): 0 / 0 / 8 / 84 / 156.
  Headline 95 % limits (six photo-z fields, 38.0 arcmin²): none below 10¹² M☉; < 6.1 × 10⁴, 7.0 × 10³, 4.0 × 10³
  deg⁻² at 2 × 10¹², 8 × 10¹², 2 × 10¹³ M☉ (all eight fields, optimistic: 3.7 × 10⁴, 3.8 × 10³, 2.1 × 10³).
- **Failed approaches (rules):** one θ_E for every source; two lines for overlapping images; one fixed null for all
  trials; a `nanmin(S/N)` detection floor; recovery at the 3-line peak instead of p_random; catalogue shapes
  without PSF deconvolution; headline limits including fields without photo-z.
- Wall time: 371–993 s per field (1,000 injections, 100 independent nulls; 4 parallel).
- **Handoff:** a W1-specific screen benchmarked with this harness (TASKS).

## 2026-10-08: W1 shear screen reuse-check (D-050)
- `/reuse-check` for the W1-specific screen: build a catalogue aperture-mass map (−M_ap: a negative-mass lens gives
  negative tangential shear) with scipy cKDTree. TreeCorr NG only gives a stacked ⟨N M_ap⟩(R) and has no Windows
  wheels; lenspack works on pixelised maps. Rough S/N 1–2 at θ_E = 1″ in a 5″ aperture, so gains are expected
  mainly at θ_E ≥ 2–3″.
- **Handoff:** implement D-050 in `exotic_screens.py` and benchmark it with `scripts/inject_radial.py` on SMACS
  first (smallest field; needs its MAST `_cat.ecsv` and DJA zout in the cache).

## 2026-10-08: PR #70 merged after review fixes; Abell 2744 radial doc brought to the post-D-034 result
- Cloud run. PR #70 (D-049) was conflicted with main: merged `origin/main`, then `/code-review` on the final diff.
  Main finding: MACS0717 and Abell S1063 have no photo-z, so the injector painted their members and foreground
  galaxies as W1 images (Abell S1063 had the highest efficiency of all fields). The headline limits now use the six
  photo-z fields (38.1 arcmin²): < 7.0 × 10⁴ / 6.8 × 10³ / 3.2 × 10³ deg⁻² at θ_E = 3″ / 6″ / 10″, about 27× weaker
  than Takahashi & Asada; the all-field values stay in `limits.json` as optimistic. `inject_radial` now reads the
  screen defaults from `exotic_screens.radial_defaults()`.
- docs/fields/abell2744.md: radial result with the D-034 spike veto (134 `anti` arcs, max 5 lines, p 0.505; null).
- PR #61 (n0153, `needs-human`) brought up to date with main; it still waits for the owner.
- **Handoff:** the W1-specific screen (TASKS "Now" 1) is next; it fits one full cycle.

## 2026-10-08: W1 injection-recovery through `radial`: the screen is blind to negative-mass lenses (D-049)
- Worktree worker: `scripts/inject_radial.py` paints `exotic_sim` W1 lenses (n = 1, ε < 0) into the real catalogues
  of all eight null `radial` fields and runs the unchanged screen (`exotic_screens.radial_candidates`, a pure
  refactor of `cmd_radial`'s selection). 200 lenses per field and θ_E; 51.2 arcmin² screened.
- Recovered: 0 / 1,600 at θ_E = 0.3″ and 1″; 10 at 3″; 80 at 6″; 181 at 10″. 95 % limits on W1 lens surface
  density (six photo-z fields): none below 3″; < 7.0 × 10⁴ deg⁻² at 3″ (|M| ≈ 1.4–4.3 × 10¹² M☉), < 3.2 × 10³ deg⁻²
  at 10″. MACS0717 and Abell S1063 (no photo-z, members get lensed) are excluded as optimistic. About 27×
  weaker than Takahashi & Asada spread over 0 < z < 1. docs/exotic_limits.md.
- Why: an image reaches e ≥ 0.5 only for β ≲ 2.3 θ_E, and `anti` against the cluster keeps a third, so a lens puts
  1–3 arcs into a screen whose null needs 5–8 lines.
- **Failed approaches (rules):** recovery is the screen's p_random, not the 3-line peak; cache the null draws once
  per field (0.2–1 s per lens instead of 15–150 s); deconvolve the PSF before applying the lens Jacobian.
- Wall time: 322–877 s per field for 1,000 lenses (5 θ_E).
- **Handoff:** a W1-specific screen (collinear radial pairs flanking an empty centre, orientation against the
  candidate centre, local null), benchmarked with this harness.

## 2026-10-08: El Gordo lens model reproduces the published magnification maps (issue #68)
- `validate` now compares Lenstool-par models with published signed μ maps (`mag_map_files`, fetched only by
  `validate`); `map_check` reports `parity_agree` for signed maps. El Gordo (CDS J/A+A/678/A3, z=2 and z=4, |μ|<10,
  37-px sub-grid): median |μ| ratio 1.00001 / 1.00001, p95 relative difference 0.04 % / 0.07 %, parity 100 %;
  χ²pos unchanged (82.53). At full resolution (250,000 points), >20 % mismatches sit only on critical curves or
  within ~1″ of member cores (0.4″ map pixels).
- El Gordo `bayes.dat` `Chi2` explained (D-045 amendment): the sampling run uses `forme -10`, an image-plane χ² with
  σ² = a·b from the image list (19 of 56 images at 1.24″). It reproduces `Chi2` row by row to 0.1 % and the
  ln(Lhood) offset (75.904) exactly. The chain is validated. **Failed approach:** a source-plane χ² with free
  per-family weights (held-out ρ 0.81) fit only partly; the definition came from Lenstool's source.
- **Handoff:** El Gordo μ, parities and the MCMC chain are validated. Next: posterior μ spreads in `fluxratios`.

## 2026-10-08: Exotic-lens predictions first: wormhole / negative-mass searchable, warp not (D-047)
- Owner focus (2026-10-08): search only for signatures of traversable wormholes / negative-mass lenses and warp-drive
  spacetimes, predictions first. Research worker; every citation fetched from arXiv / Crossref.
- Searchable: W1 negative-mass dark lens (radial pair beside an empty centre), W2 Ellis pair without deflector, W3
  inverted microlensing (umbra between caustic spikes), W5 count deficit. Not searchable: the 4 % Ellis gutter, µas
  shifts, and every warp signature (Alcubierre exterior is flat; no published imaging/photometric prediction for a
  distant observer). The warp branch is stopped.
- `jwst_anomaly.exotic_sim`: Kitamura+2013 power-law lens family (either sign of ε), finite-source light curves,
  `inject_images` / `inject_light_curve` (`simulated`) for injection-recovery.
- Review fixes: an exact finite-source integral, checked against inverse ray shooting, puts the negative-mass spike
  peaks at ×7.0 / 2.35 / 1.53 (ρ = 0.01 / 0.1 / 0.3; first version 9.2 / 2.6 / 1.7). Exact demagnification onset
  added (2/(n+1) is KNA13's large-n estimate); KNA13's n = 3 "~10 %" is rounding of their Fig. 2c (13–14 %). NaN
  epochs no longer read as an umbra.
- **Handoff:** injection-recovery for `radial` (W1) and the dark-lens search (W2) to turn nulls into limits; a
  dimming class for the transient screen (W3); counts around `radial` centres (W5).

## 2026-10-08: Multi-plane lens models (D-046)
- `LensModel.split_planes` moves named potentials (e.g. a foreground galaxy fitted as a member) to their own
  redshift; `MultiPlaneLensModel` solves the multi-plane lens equation, and `find_images` / `backtrace_images` /
  `imageplane_residuals` accept it.
- Reproduces the D-042 system-51 result with library code: σ ≤ 70 km/s at z 0.268 leaves exactly 3 images.
- **Handoff:** use `split_planes` in `/vet-candidate` for any extra or missing image near a non-member galaxy.

## 2026-10-08: Orphan image pairs, a blind dark-deflector screen: null (D-048)
- Worktree worker: `scripts/orphan_pairs.py` looks for SED-matched close pairs with no published system and no visible
  galaxy between them in the CANUCS DR1 catalogues of MACS0416, MACS1149 and Abell 370.
- Pair excesses come from same-redshift groups (null (c)); 38 orphans against 34.5 expected. The 35 top orphans are
  knots, group members or chance matches, all at |μ| ≈ 1–2.5. No candidate.
- **Failed approaches:** a midpoint-only lens rule (missed galaxies between members); no per-band S/N cut (25 % false
  SED matches).
- Wall time: 5–10 s per field per search, 30–60 s with cutouts.
- **Handoff:** injection-recovery so the null becomes a limit; segmentation-map same-galaxy test; more clusters.

## 2026-10-08: Lenstool MCMC posteriors; Abell 2744 multiplicity residual explained (D-045)
- `lensmodel.read_lenstool_bayes` / `posterior_par` and `lens_consistency.py posterior` rebuild published models at
  MCMC samples (potfile rescaling, sampled family redshifts). Validated on Abell 2744: best.par is a chain row, and
  two random rows give χ²pos 173.5 / 173.0 against the chain's 178.1 / 174.1.
- Abell 2744 (12 samples plus best.par): 3.2a/b, 34.1a/b and 700.1a/b stay merged in every model. CATS v4.1 splits
  34.1a/b, and 3.2a/b sit on the caustic in both models. That is model resolution at folds; 0 surviving. 4.2c moves
  only 0.2–0.4″ (μ 8.7–10.0), well below its galaxy-scale systematics (D-036).
- **Failed approach:** the El Gordo CDS chain's `Chi2` column (54–77) does not track our χ²pos (93–106), not even in
  rank, so that chain is not validated.
- Wall time: about 70 s per Abell 2744 sample on a 0.25″ grid; 15 min for 13 models.
- **Handoff:** feed the posterior μ spread into `fluxratios` (then recheck SMACS 6.3 once a SMACS chain is pinned) and
  the position spread into `forced_check` search radii.

## 2026-10-08: CANUCS Lenstool models pinned (D-044)
- `macs0416-canucs` reproduces Lenstool's image-plane χ²pos (330.8 against 344.30; rms 0.51″ over 303 images).
  `abell370-canucs` is a source-plane fit (image-plane rms 2.3″).
- They are the independent second model for vetting (the D-042 system-27 and system-51 checks used scratch code).
- `fluxratios` now refuses gated image lists and map models, as `images` does; its `--offset-arcsec` defaults to
  the model's pinned frame offset.
- **Handoff:** a two-plane option in `LensModel`; use `macs0416-canucs` in `images` runs as a direct cross-check.

## 2026-10-08: Abell 370 and Abell S1063 radial screens: null (D-043)
- Worktree worker: CANUCS 1208 for Abell 370 (CANUCS DR1 photo-z; frame offset −0.121″, −0.015″ pinned) and GLIMPSE
  3293 for S1063 (DJA v7.5 photo-z). Only `radial` applies (image lists gated, D-035).
- Abell 370 raised two flags (15 and 8 lines, p ≤ 0.01). Both are diffraction-spike chains from Gaia stars that are
  off the mosaic or saturated and absent from the catalogue. The Gaia-seeded veto is now in the code
  (`radial --spike-stars`, `scripts/gaia_stars.py`); with it, p 0.945. S1063: p 0.435, unchanged by the veto.
- **Failed approach:** spike vetoes seeded from the pipeline catalogue miss saturated and off-mosaic stars, whose
  spikes reach 37″.
- Wall time: under 2 min of pipeline per field, plus cutout vetting.
- **Handoff:** a low-weight veto or an aper50 S/N floor in `radial`; use `--spike-stars` on every field.

## 2026-10-08: MACS0416 counter-images and flux ratios: null; CANUCS model as second model; two-plane check (D-042)
- With the D-040 solver, the MACS0416 image list is open. `images` and `fluxratio` raised 21 flags; 0 survive. The most
  persistent was system 51's fourth image: two independent models predict it, and the 51.1–51.3 photometry says it
  should appear at 9–25σ, but it is not seen. It comes from a z 0.268 foreground galaxy modelled as a member. A
  scratch two-plane model with that galaxy at σ ≤ 60 km/s gives exactly the 3 observed images.
- System 27's two bright `absent` predictions (S/N 247–341) are CATS-only galaxy-scale caustics. The JWST-era CANUCS
  Lenstool model (222 potentials, 111 spectroscopic systems) reproduces system 27 with exactly its 3 images, and the
  cutouts show empty sky there.
- Flux-ratio flags: 45.2 is blended with a bright galaxy 0.5″ away; 38.1 is marginal.
- Wall time: about 3 min of pipeline plus about 5 min of vetting.
- **Handoff:** pin the CANUCS models (MACS0416, MACS1149, Abell 370) as `MODELS` entries for second-model vetting.

## 2026-10-08: Sunrise transient candidates `n0022` and `n0150` are detector persistence (D-039)
- New `scripts/persistence_check.py`: per-exposure photometry on level-2 `_cal` files (S3 byte ranges), plus the
  same detector pixel in earlier exposures on that detector. Validated on a synthetic afterimage and on two real
  sources (`n0153`, Earendel: 0 suspect detections).
- `n0022`: afterimages of a bright galaxy (2.0 % and 0.8 % of its flux) in o010 dithers 3 and 4; the dither geometry
  stacks both on one sky position. `n0150`: in all three epochs an afterimage (0.04–0.07 %) of a saturated star, one
  exposure later; its "motion" is the dither vector. Cutouts inspected (dithers 1–4 at fixed detector pixels).
- `n0153` is on sky in all 8 dithers and F150W is ×1.9 brighter in 2025 at the `_cal` level: still a variable
  candidate.
- **Lesson:** a single-epoch source in a mosaic can be an afterimage that two dithers place on one sky position.
  The archived `_cal` files carry no DQ flag there.
- **Handoff:** `/vet-candidate n0153`; persistence-check new single-epoch candidates before vetting.

## 2026-10-08: MACS0717 screens: null (D-041)
- Worktree worker on VENUS 6882 o029 (10 bands, the only public NIRCam association) with `macs0717-cats` (rms 3.21″).
- 51 flags, 0 surviving. 29 are the model's own copies of catalogued images it does not reproduce (1.6–5.6″ off), 6 are
  CATS-only extra images (Sharon v4cor and Keeton v4 predict none), and 5 have μ more than 2× model-dependent.
  System 65's flux ratio is a 0.6″ catalogue offset. `radial` p ≥ 0.70.
- **Failed approach:** a fixed 1.5″ match radius for a 3.2″-rms model makes most catalogued images "unpredicted",
  and their model copies then flag as absent or confused.
- Wall time: about 7.5 min of pipeline plus about 20 min of vetting.
- **Handoff:** in `forced_check`, rms-scaled match and search radii and automatic copy classification; Sharon v4cor and
  Keeton v4 as pinned `MapLensModel` entries.

## 2026-10-08: `find_images` fold refinement; frame offsets for map models (D-040)
- Cells on a critical curve near the source are subdivided into ≤ 0.02″ sub-cells. MACS0416 system 26 is now solved
  (rms 1.57″ → 0.76″), and its image list is open with offset (0.208, −0.025). No other model changes beyond 0.03″
  rms; Abell 2744 `validate` takes 41 s instead of 29 s.
- **Bug fixed:** `apply_frame_offset` was a no-op for map models (the maps are looked up by sky position), and
  `radial` / `arcs` skipped it for them. No earlier result used a map model with an offset. MACS0416's radial screen
  was re-run in the JWST frame: still null.
- **Handoff:** `images` / `fluxratio` on MACS0416 (CANUCS photo-z); radial on Abell 370 and Abell S1063.

## 2026-10-08: MACS0416: system 26 is a solver-grid artefact; radial null (D-038)
- Worktree worker on CANUCS 1208 (`jw01208-o004_t002`, 8 bands). The CATS system-26 residual (11″) is the 0.25″
  `find_images` grid missing a merging pair near the critical curve; the source lies 0.001–0.005″ from the caustic. On a 0.1″ grid the rms is 0.811″ (1.13×
  quoted). The model stays map-only until the solver refines its grid near high |μ|.
- `radial`: 98 centres against 99.6 random; the 7-line centre (p 0.29) is low-S/N noise segments. With CANUCS DR1
  photo-z (background cut): 77 against 85.0, p 0.225. 0 flags.
- **Failed approach:** jwst 3.0.0 isophotal S/N admits noise segments (66 of 137 anti arcs have aper50 S/N < 3). The
  radial screen needs an aper50 S/N floor.
- Wall time: about 4.5 min (lens and exotic scripts plus vetting stamps; no pipeline `run`).
- **Handoff:** adaptive grid refinement in `find_images`; an aper50 S/N floor in `radial`.

## 2026-10-08: CANUCS DR1 photo-z for MACS1149 (D-037 addendum)
- **Failed approach:** the worker checked only DJA, but docs/landscape.md already listed CANUCS DR1 (PSF-matched
  EAzY photo-z for A370, MACS0416, MACS0417, MACS1149 and MACS1423). Check docs/landscape.md before reporting that a
  field has no photo-z.
- MACS1149 system 16.2: z_phot 2.25 (95 % 0.23–2.33). This disfavours the CATS-fitted 4.419.
- Radial re-run with the background cut: 12 peaks against a null mean of 12.8; null. 6 of 68 matched lensed images
  get a blended z < 0.6.

## 2026-10-08: MACS1149 screens: null (D-037)
- Worktree worker on CANUCS 1208 (8 bands) with `macs1149-cats`. The image-plane rms is 0.673″ (gate passes) and
  the frame offset is under 0.02″.
- 3 flags, 0 surviving: system 16 (fitted z 4.419; at z 2.5 in CATS or 3.0 in Sharon v4cor the image lands on 16.2), system 2 (CATS topology error,
  checked against Sharon v4cor), Refsdal-host knot 1192 (next to the BCG; μ differs >2× between models).
  `fluxratio` 0 flags; `radial` p = 0.91.
- **Failed approach:** forced photometry with an annulus on a BCG core gives negative fluxes; use high-pass.
- No DJA mosaic for MACS1149 (v7).
- Wall time: about 5 min of pipeline plus about 10 min of vetting.
- **Handoff:** `macs1149-sharon` (or the CANUCS models) in `MODELS`; the D-037 rules in `forced_check`; system 16's
  redshift (spectroscopic z, or forced photometry on its far-image track); `images` with CANUCS photo-z.

## 2026-10-08: Abell 2744 screens: null (D-036)
- A worktree worker ran `validate`, `images --forced-image`, `fluxratio` and `radial` on Bergamini+2023b, with
  cutouts of every flag. 15 of 16 flags were ordinary. The survivor, 4.2c, was re-run under the D-034 rules: it
  is `no_reference` (resolved-knot references, BCG halo), not a candidate.
- Radial: 35 peaks against a random mean of 50.4, p ≥ 0.575.
- **Lesson:** a "252σ absent" image can come from a resolved-knot reference. D-034's compact-reference rule now
  catches this.
- Family 4's c images were vetted (4.1c 4–8× underluminous after BCG subtraction; 4.2c undetected). They are
  explained by μ systematics next to member 34423 (3.9–28.7 under ±30 %; CATS 7.3). **Rule:** a μ that moves by
  more than 2× under member perturbation is untestable.
- **Handoff:** HFF field runs (D-035 models), `bayes.dat` position spreads, UNCOVER v2.0 cross-check.

## 2026-10-08: Sunrise third epoch with calibrated significances; two open transient candidates (D-027)
- `transient_forced.py --controls`: noise scale from ordinary sources, applied before thresholding.
- Sunrise o010 against VENUS o052 (2.9 yr; F150W, F444W): scales 1.30/1.18; **0 of 57 catalog candidates pass**;
  Earendel steady (Δm ≤ 0.12 mag, < 1σ).
- Among the 200 controls, `n0022` (gone after 2022-07 in four SW bands), `n0150` (a different position in each
  epoch) and `n0153` (+0.5–0.6 mag in both bands) change. Not vetted; ordinary explanations (supernova, moving
  object, AGN, edge artefact) are untested. docs/fields/sunrise.md has the numbers.
- **Failed approach:** the catalog stage plus the two-band rule misses single-pair, blue transients.
- Follow-up #53: an empty control selection is flagged uncalibrated instead of being skipped silently.
- **Handoff:** `/vet-candidate` for `n0022` and `n0150` (level-2 `_cal` exposures per filter: is the source in
  every dither? Does `n0150` move within one visit?); then a grid of forced photometry (all sources, not only
  catalog candidates) for every epoch pair.

## 2026-10-08: Six HFF clusters as CATS map models (D-035)
- MACS0416, MACS1149, Abell 370, MACS0717, Abell S1063 and Abell 2744 (CATS v4/v4.1) are pinned map models. All six
  reproduce their published z = 2 magnification maps (median 9e-5 to 6e-3).
- Image lists pass the rms gate for MACS1149 and MACS0717. MACS0416 has a `params.txt` but fails the gate (system 26).
  Abell 370, Abell S1063 and Abell 2744 have no `params.txt`, and their placeholder redshifts give 9–12″
  residuals. All four stay map-only.
- **Failed approach:** using CATS `arcs.txt` redshifts as published.
- **Handoff:**
  - per-cluster JWST field runs (configs, catalogs, `radial` on all six, `images` / `fluxratio` on MACS1149 and
    MACS0717);
  - `/vet-candidate` for Abell 2744 4.2c (the field worker's survivor).

## 2026-10-08: El Gordo counter-images and radial screen: no candidate (D-034)
- Forced photometry: 3 `absent` images on the first pass, all ordinary on vetting (cutouts plus numbers):
  - 23: model position error;
  - 6: reference on a galaxy wing; photo-z-consistent counterparts at 2.6–3.1″;
  - 7: HST→JWST frame offset of 0.22″.
- Radial screen: max 4 lines, p = 0.64. A 6-line "centre" was a star's diffraction spikes.
- Four new rules (D-034): frame offset, compact and consistent references, a residual-scaled search radius, and a
  spike-segment veto. SMACS re-run: unchanged, 0 absent.
- Tally: El Gordo screened 17 uncatalogued predicted images and 37 anti arcs; flags 3 + 1; **surviving 0**.
  Wall time: about 50 s for `images`, 21 s for `radial`.
- **Handoff:** Abell 2744 (worker running), then the HFF/RELICS map fields via `MapLensModel` (#47).

## 2026-10-08: Map-based lens models; Sunrise radial screen null (D-033)
- `lensmodel.MapLensModel` evaluates published deflection maps. The first one is `whl0137-relics-lenstool`, which
  reproduces RELICS κ to 3.5e-5 and μ(z = 6.2) to 2.0e-5 (medians).
- Sunrise `exotic_screens radial`: 29 usable anti arcs, 3 centres against a null mean of 2.2, max 3 lines, p 0.885.
  **No candidate.** Wall time 17 s, with cached maps and catalogs.
- Cycle tally:
  - SMACS + Sunrise screened: 60 + 0 images, 34 + 29 arcs;
  - flags: SMACS fluxratio 2 (removed by the two-band compactness rule), radial 0 significant;
  - surviving vetting: 0.
- **Handoff:** more map fields (HFF: Abell 2744, MACS0416, MACS1149, Abell 370; RELICS clusters), El Gordo and
  Abell 2744 `images --forced-image` and screens.

## 2026-10-08: Flux-ratio and colour test of catalogued images: no anomaly in SMACS or El Gordo (D-032)
- New: `lens_consistency.py fluxratios`.
  - It compares each image's DJA `mag_auto` + 2.5 log|μ| and its F150W−F444W colour with the other images of its
    system (leave-one-out).
  - It drops blends, segments larger than 20,000 px and counterparts whose photo-z excludes the system redshift.
- Results (`derived`):
  - SMACS: 8 images in 4 systems flux-tested, rms 0.60 mag.
  - El Gordo (0.3″ after a +0.221″ frame shift): 23 images in 11 systems, rms 0.49 mag.
  - No colour outlier (rms 0.11 and 0.07 mag).
  - The flagged pairs SMACS 6.1/6.3 and El Gordo 18b/18c (and 7b/7c, at 0.5″ without the shift) fail vetting.
    Forced photometry brings SMACS 6 down to 0.61–0.78 mag. The El Gordo pairs are low-S/N or chromatic, so they
    are measurement failures. **No anomaly.**
- **Failed approaches**, each checked on cutouts or SEDs:
  - DJA aperture × `tot_corr` is not a total flux for arcs.
  - SMACS 1.1 looked 1.4 mag too bright, from host-halo light in a 32,864 px segment.
  - El Gordo 9a/9c differed by 1.2 mag in colour, because 9a's DJA counterpart is a z_phot 0.89 interloper.
  - Bare eazy 95 % intervals exclude good images.
  - A median that includes the image itself halves pair differences.
- Limit: DJA misses most arcs inside cluster light (SMACS: 38 of 60 images unmatched within 0.3″).
- **Handoff:**
  - El Gordo `images --forced-image` (TASKS "Now" 2);
  - Abell 2744 `fluxratios` with the 233 MB DJA catalogue (needs a DECISIONS entry);
  - `bayes.dat` μ uncertainties, then recheck SMACS 6;
  - BCG/ICL-subtracted totals, to test the core images.
## 2026-10-08: Exotic-lens screens; SMACS null (D-031)
- New `scripts/exotic_screens.py`:
  - `fluxratio`: two-band forced photometry, luminosity ratio against sibling images, compactness and chromatic
    gates;
  - `radial`: anti-tangential arcs whose axes converge on a dark centre, with a false-alarm rate from randomised
    position angles.
- SMACS:
  - fluxratio: 6 compact images consistent, 0 flags. A first, single-band compactness gate had flagged system 7,
    an ordinary knot-vs-whole-arc mismatch;
  - radial (background sources only): 12 centres against a null mean of 9.0 (p95 15); max 4 lines, p 0.945.
  - **No exotic candidate.**
- **Failed approaches (now rules):**
  - fixed-aperture flux ratios on resolved arcs: surface brightness is conserved, so the ratios scale with 1/|μ|
    (systems 5 and 10);
  - a single-band compactness gate (knots of a clumpy arc pass in F150W);
  - a uniform-angle null for the radial screen (the selected arcs point at the mass centre).
- **Handoff:** fan out per cluster (El Gordo, Abell 2744, Sunrise, then HFF/RELICS). Each runs `validate`,
  `images --forced-image`, `exotic_screens fluxratio` and `radial`, with contact sheets of all flags.

## 2026-10-08: `find_images` 3–5× faster with identical images
- Seeds are pre-filtered with boolean sign tests on the mapped grid corners, and Newton steps run for every seed in
  one `fields_xy` call.
- Benchmark: all catalogued systems at a 0.25″ grid, images identical (max |Δ| 0 arcsec, same counts):
  - SMACS: 23.2 → 6.7 s;
  - El Gordo: 44.3 → 13.0 s;
  - Abell 2744: 118 → 23.5 s (at ±190″).
- **Handoff:** the deflection grid itself (one-time and cached) is now the main cost. Published deflection maps
  (UNCOVER, RELICS, HFF) could replace it for fields without a Lenstool model (TASKS).

## 2026-10-08: Image-plane χ² reproduces Lenstool for SMACS, El Gordo and Abell 2744 (D-030)
- Merged #40 (counter-images, D-029) after its last commit, which GitHub had not attached to the PR, was picked up
  by a follow-up commit.
- `validate` now computes the exact image-plane χ² for every model; El Gordo and Abell 2744 are `MODELS` entries.
  Issue #41's numbers are now reproducible in the repository: χ² 30.87/30.91 (SMACS), 82.53/80.22 (El Gordo),
  146.64/146.60 (Abell 2744). No catalogued image is off by more than 3σ in any field.
- Parser fixes: letter-suffixed image ids, several ids per `z_m_limit`, 6-decimal `_kpc` rounding.
- **Failed approach:** the per-image error column for El Gordo (χ² 52.0); a uniform 0.621″ matches Lenstool.
- CDS reset connections through the proxy in this run; the cache was seeded from a `curl` copy with the same sha256.
- **Handoff:** run `lens_consistency.py images` with forced photometry on El Gordo and Abell 2744 (TASKS "Now" 2);
  then the exotic screens (docs/exotic_lensing.md).

## 2026-10-08: SMACS counter-images: no predicted image is absent (D-029)
- New: `lensmodel.find_images` (an image-plane solver on a cached deflection grid), `lens_consistency.py images`, and
  `--forced-image`, which runs forced photometry on S3 byte-range stamps.
- Results:
  - ICLv2 reproduces all 60 catalogued images within 0.04–0.91″, with 4 demagnified central images.
  - Of the 11 testable uncatalogued images: 3 are recovered (systems 9 and 8, and system 17 marginally: flux ratio
    0.36 on the BCG gradient), 1 is
    confused, 1 is undetectable, 6 have no reference flux, and **0 are absent**.
  - System 8's model z = 11.76 is contradicted by its F090W/F150W detections.
- **Failed approach:** pipeline-catalog flux references near cluster galaxies. They falsely made system 9 `missing`.
- The Mahler κ tarball now comes from raw.githubusercontent.com, because github.com/raw returns 403 in cloud runs.
- **Handoff:** TASKS "Now" 1 is done for counter-images. Next:
  - parser fixes (issue #41), then the same test on El Gordo and Abell 2744;
  - the exotic screens of docs/exotic_lensing.md (demagnified images, radial images around a dark centre).

## 2026-10-08: El Gordo and Abell 2744 lens models, preliminary: no image-position anomaly (issue #41)
- Preliminary validation on published products. The numbers come from scratch code and are not yet reproducible
  in the repository; they need a re-run with #40's solver.
  - `lensmodel.py` reproduces the Caminha+2023 El Gordo magnification maps (median |Δμ|/μ 4e-5).
  - Exact image-plane solves match Lenstool's χ²: El Gordo 82.5 vs 80.22 (rms 0.754″, paper 0.75″); Abell 2744
    (Bergamini+2023b) 146.64 vs 146.60 (rms 0.427″).
- Results:
  - No image-position anomaly in either field.
  - Predicted uncatalogued counter-images: El Gordo 16, inconclusive, because the MUSE Lyα images are too faint in
    continuum. Abell 2744 30, not yet testable, because the pipeline catalogs miss most arcs in the core.
  - docs/fields/elgordo.md, docs/fields/abell2744.md.
- **Failed approach:** source-plane back-trace χ² for image-plane-optimised models (El Gordo 121.6 against 80.22).
- **Bugs found on `main`:** the parser fails on letter-suffixed image IDs and on 6-decimal `_kpc` rounding (#41).
- Also merged #38 after bringing it up to date with `main`.
- **Handoff:** #40 (image solver, local session); then reproduce these numbers in the repository, the parser fixes,
  and the counter-image flux test on DJA photometry (TASKS "Now" 2).

## 2026-10-08: Sunrise two-epoch search, a null result; Earendel steady (D-027 amendment)
- WHL0137 2282 o010 against o120 (same pipeline): 372 catalog candidates → 58 in ≥ 2 bands → 52 after the bright-Gaia
  mask → 0 by recentred forced photometry in all four bands. 2 pass in one or two bands, both ordinary on visual check
  (an epoch-2 streak; galaxy outskirts at the footprint edge). docs/fields/sunrise.md.
- Earendel: |Δm| ≤ 0.18 mag (≤ 1.5σ) in F090W/F115W/F277W/F356W over 164 days.
- Noise calibration on 150 ordinary sources: ERR-based significances are 1.2–1.5× too large.
- New: `scripts/transient_combine.py` (band coincidence and bright-Gaia mask) and
  `transient_forced.py --recentre-arcsec`.
- **Failed approach:** a fixed aperture at a literature position. Earendel seemed to brighten by 0.76 mag at 5.7σ,
  because the aperture sat 0.15″ off the source and the PSF rotates by about 180° between the epochs.
- **Handoff:** lens-model checks per field (#35 merged; El Gordo and Abell 2744 model validation in issue #41).
  Time domain: rescale the thresholds by the control std, and add VENUS 6882 o052 (F150W, F444W) as a third epoch.

## 2026-10-08: Cloud runs use the GitHub MCP tools; conflicting PRs get no CI (D-028)
- The first routine run opened #38 with the session's GitHub MCP tools. The prompt, the research-cycle skill and
  docs/operations.md §3 now prefer them, merge with `mcp__github__merge_pull_request` after checking the policy,
  and fall back to REST plus the `merge-ready` label.
- **Failed approach:** #37, a REST squash-merge allow rule, was closed. The glob `pulls/*/merge` also matches other
  `pulls/...` writes, so the Bash merge API stays denied.
- **Lesson:** a PR that conflicts with `main` gets no `pull_request` CI at all (#38). Merge `origin/main` in first.
- The cloud merge gate checks author, head repository (no forks), branch, labels, every page of files and the CI jobs
  (not the skipped `claude` runs), and pins `expectedHeadSha`. D-028 records the decision.
- **Handoff:** TASKS "Now" 1 (counter-images, then parity and flux ratios; see the lens-model entry below). #38
  needs `origin/main` merged in before its CI and merge.

## 2026-10-08: Lens-model stage validated; SMACS arc orientations agree with ICLv2 (D-024)
- `lensmodel.py` is a Lenstool dPIE port (from PyAutoGalaxy, MIT) that evaluates a published `best.par`. It
  reproduces Mahler+2022 ICLv2:
  - κ map: median |Δκ| 1.6e-5;
  - back-trace χ² of the 60 catalogued images: 31.18, against Lenstool's 30.91.
- `scripts/lens_consistency.py` provides `validate` and `arcs`.
- SMACS arcs: 21 of 25 elongated strong-shear background sources, each tested at its own photo-z range, are
  aligned with the predicted stretch (p = 2.6e-7). The 6 anti candidates are all ordinary:
  - 2 segmentation blends;
  - 1 galaxy at z ≈ 0.77 with an intrinsic shape;
  - 3 noisy low-surface-brightness shapes.
  This is a null result.
- **Lesson:** moment orientations from pipeline segments pick up blends and low-S/N shapes, so filter them before
  calling a source anti-tangential.
- **Handoff:** TASKS "Now" 1, which leaves counter-images (predicted but missing, or observed but not predicted)
  and parity/flux ratios. Then El Gordo and Abell 2744; check their model profiles first.


## 2026-10-08: Hourly cloud routine
- Routine `trig_01PNAmgcfqef8CvhPAY8ggbP` runs `/research-cycle` loops hourly at :07 UTC (Opus 5.5, no connectors)
  with the prompt in docs/cloud-routine-prompt.md.
- First test run: clone, venv, skills and MAST downloads work.
  - GitHub GraphQL is blocked in cloud sessions, so `gh pr` / `gh issue` fail. The REST equivalents and a single
    background CI-wait loop are in docs/operations.md §3, and the research-cycle skill points to them.
  - The merge API is denied by `.claude/settings.json`, so cloud runs stop at merge-ready with the label
    `merge-ready`. The owner or a local session merges.
  - Coordination: runs last about 40 minutes and skip `local-wip` PRs and branches committed to in the last 15
    minutes. An unmerged PR's handoff is read from its branch.
- **Handoff:** unchanged (TASKS "Now (M3)"); the cloud routine continues it.

## 2026-10-08: Two-epoch transient search, a null result; exotic-lens signatures (D-027)
- `scripts/transient_search.py` produces catalog-level candidates; `scripts/transient_forced.py` checks them with
  forced aperture photometry on byte-range cutouts of both epochs.
- SMACS against VENUS: catalog 441 (F444W) and 628 (F150W) → 144 in both bands → 4 by forced photometry (6 with
  WCS-centred apertures) → 0 after a visual check. All are bright stars or a source next to a bright neighbour, where
  fixed-aperture systematics dominate. No credible transient at |Δm| ≥ 0.3 mag, ≥ 5σ.
- **Failed approach:** catalog-only comparison across pipeline versions, which picks up deblending differences.
- docs/exotic_lensing.md records the verified exotic-lens signatures (wormhole demagnification, radial images for
  negative mass), the degeneracies with ordinary lensing, and existing limits. Warp drives have no imaging
  prediction to test.
- **Handoff:** the lens-model stage (TASKS "Now (M3)" 1), then Sunrise's same-pipeline epoch pair.
## 2026-10-08: Three cluster fields; robustness rules from them (D-025, D-026, cycle 17)
- Parallel worktree workers added Abell 2744 (#32), El Gordo (#31) and Sunrise/WHL0137 (#30). PR #29 fixed downloads
  for MAST products whose listed size is stale after the 2026-10-01 reprocessing. Proposals are folded into
  D-026 and SOURCES.
- **D-025** (found on Abell 2744):
  - catalogue "stars" with DJA r50 too large for a point source (bright cluster-galaxy cores in Gaia) go back to the
    galaxy ranking, before the locus calibrates;
  - very red spiky sources are exempt from the D-020 host test.
  - Run `20261007T211229Z-883a5066`: 8 vetoed, the locus recalibrated, the star top 10 is now mostly point sources with spikes, and
    `5904` is kept.
- **Handoff:** TASKS "Now (M3)". The lens-model stage (worker, `claude/lens-model`) is in flight; then per-field
  model checks and the transient forced photometry.


## 2026-10-08: Owner priorities, lensing-violation search first (D-023)
- The owner merged PR #20 (`2804`, inconclusive) and reprioritised: M3 lens-model consistency first; more clusters in
  parallel (Abell 2744, El Gordo, Sunrise; MACS J0416 has no DJA v7 catalog); a two-epoch transient search; no
  pauses; one review per PR.
- **Handoff:** TASKS "Now (M3)" items 1–3. Worker PRs with label `batch-clusters` are in flight.


## 2026-10-08: CEERS control on DJA matched photometry (D-022, cycle 16)
- `ceers_t021` now uses the DJA v7.4 `ceers-full` catalog, a 250.5 MB download with the reason stated in D-022.
  The control field is built the same way as SMACS for colours, confirmation, screening and the top-k metric.
- Run `20261007T202419Z-65728e80`:
  - 3,069 of 7,582 sources match DJA, and 3,156 pass the gate (2,757 before);
  - the top 20 is 85% known objects with 0% cutout-flagged, and 4 sources were screened;
  - the stellar locus does not apply (2 catalogued stars).
- **Found:** `f200w_2842` (#4) is a single-band, ellipticity-0.95 streak, probably a spike from the bright source
  4.6″ away. A coincident DJA object confirmed it (D-014 "Revisit if").
- **Handoff:** TASKS "Spike streaks confirmed by a coincident DJA object", then the star-stratum NED matches.


## 2026-10-08: Low-weight screening of the top-k pool (D-021, cycle 15)
- `stages.cutouts.screen_low_weight` re-applies D-011's 0.5 weight threshold with the cutout's own core weight. It
  runs on every non-star stratum, and `screened.ecsv` now records each source's `reason`.
- Run `20261007T194733Z-ac5f1b59`: the stripe artifact `3034` (#3) is removed: short-wavelength only, not in DJA, core weight 0.468.
  The galaxy top 20 is now 40% known objects, with 1 flagged source (`2915`, kept on purpose) and 4 screened
  (one by D-021, two by D-019, one by D-020).
- **Handoff:** TASKS "Star-stratum sources with NED galaxy matches", then MIRI's `G_Lens` vetting.


## 2026-10-08: Host test for spiky sources (D-020, cycle 14)
- `cutouts.host_ratio` measures annulus light against the peak around the spike peak. D-019 screening now also
  removes spiky sources with no host light (< 0.004), so the two-star segment `940` (0.0017) leaves the top 20.
  `2915` (0.0076, a galaxy nucleus) stays.
- Run `20261007T190843Z-db3c83fe`: the galaxy top 20 is 40% known objects, with 1 spiky source (`2915`, legitimate) and 3 screened.
- **Next contamination:** `3034` (#3) is a diagonal stripe artifact in a low-weight region (cutout flag `low_weight`).
  It passed the D-011 gate.
- **Handoff:** TASKS "Stripe artifact at galaxy rank 3".


## 2026-10-08: Top-k composition metric; `940` re-diagnosed (cycle 13)
- Every stratum now reports its top-k composition: known, lens-related, catalogued star, cutout-flagged,
  spikes and screened. It is stored in `run_record.json` as `samples[].topk` and defined in
  docs/methodology.md. The crossmatch rows now keep `is_lens_related`.
- Baseline, run `20261007T183007Z-4342c5c2`: the galaxy top 20 is 35% known objects, 10% lens-related, 0% stars and 15% flagged.
- **`940` is not saturated.** Its F200W cutout has no no-data pixels. The pipeline merged two stars into one
  5,788 px segment whose centroid lies 0.20″ from the brighter star's peak, so aper50 at the centroid is faint
  (25.7 against isophotal 20.1). It is a single-band detection confirmed by the DJA match (0.18″) to the bright
  star.
- **Failed approaches** (saturation tests):
  - aper50 − isophotal magnitude: cluster galaxies reach 10–21 mag, so `940` (5.6) is not an outlier;
  - a no-data core within 0.3″: `940` has none, and only `1345` does.
- **Handoff:** TASKS "Star-pair segments in the galaxy ranking" (a host-vs-PSF profile test or a centroid–peak
  offset rule) and "Star-stratum sources with NED galaxy matches".


## 2026-10-08: Vetted `f200w_2915`, a catalogued quiescent galaxy with a compact core (cycle 12)
- Run `20261007T174424Z-540be92d` (clean `a27d628`), galaxy rank 21, kept ranked by D-019 as a spiky source with non-stellar colours.
- It is SIMBAD `[VBG2023] SMACS 1060` (Valentino+2023 atlas of colour-selected quiescent galaxies at z > 3). DJA
  z_phot is 2.84 (95% 2.68–3.10), mildly below that selection. Its F090W−F150W break is 2.5 mag. The spikes come from its compact core. D-019 behaved as
  intended.
- **Two epochs:** the position residuals disagree between bands (7 mas F444W, 34 mas F150W), as expected for centroid
  shifts of an extended source, and Δm is F444W only (+0.11; F150W +0.01). So it shows neither motion nor
  variability. `epoch_compare.py` now documents that its significance assumes a point-like target.
- **New resource:** program 4043 has NIRCam F444W grism spectra over part of SMACS 0723 (SOURCES).
- **Handoff:** TASKS "Saturated stars in the galaxy ranking", then the star-stratum NED matches.


## 2026-10-08: Spike screening of the galaxy top k (D-019, cycle 11)
- The galaxy strata get cutouts for 2k. Spike-flagged sources with stellar colours (`1571`, `2242`) are removed
  and backfilled. Spiky sources with non-stellar colours stay ranked and are noted: `940` (a saturated star with
  corrupted colours) and `2915` (a bright nucleus, possibly an AGN).
- **Failed approach:** screening every spiky source removed `2915`. Spikes also mark bright galactic nuclei.
- Run `20261007T170539Z-b369bfa2`: the top 20 now runs to rank 22, with no star+galaxy blends left.
- **Handoff:** TASKS "Vet `2915`" (a bright red nucleus), "Saturated stars in the galaxy ranking" and "Star-stratum
  sources with NED galaxy matches".


## 2026-10-08: Diffraction-spike flag on cutouts (D-018, cycle 10)
- `cutouts.spike_statistic`: hexagonal-harmonic power around the brightest peak near the target. NIRCam cutouts with
  `spike_s6` ≥ 3 get the `spikes` flag, and the report lists them.
- Run `20261007T162133Z-2511977c`: it flags exactly the three PSF-like blends in the galaxy top 20 (`940`, `2242`, `1571`) and all of
  the star-stratum top 10. `940` is really a saturated star: its pipeline aper50 is 5 mag fainter than DJA's
  measurement, and the stellar locus missed it because its colours are corrupted.
- **Failed approach:** centring on the catalog centroid, which misses blends whose star is offset.
- PR #20 (`2804`, needs-human) was revised after review: F410M−F444W is now an observed colour, and the line
  is a hypothesis.
- **Handoff:** TASKS "Spike-flagged sources in the galaxy ranking" (do flagged sources leave the top k?) and
  "Star-stratum sources with NED galaxy matches".

## 2026-10-08: Vetted `f200w_2804`, inconclusive, a little-red-dot-like source (cycle 9b)
- Run `20261007T151316Z-5706ae30` (clean `6fade35`), galaxy rank 6. Uncatalogued, unresolved, F444W 22.9.
- **Second epoch:** no proper motion over 4.0 years (VENUS 6882, 2026-06-05; 1.9 mas = 0.95σ, so
  |μ| ≲ 1.5 mas/yr) and no F444W variability (0.004 mag).
- F444W is 0.725 mag brighter than F410M in the same epoch. That is an observed colour; a line at 4.25–4.98 µm
  and F410M absorption are both hypotheses.
- It meets Kokorev+2024 little-red-dot colour cuts. A brown dwarf is disfavoured on two counts: the 1.5–2.8 µm
  colours are red rather than blue, and there is no motion.
- Verdict: `inconclusive: needs NIRSpec spectroscopy`. Record: `docs/candidates/jw02736-o001_t001_nircam_f200w_2804.md`.
- **Handoff:** the owner decides whether to pursue it (`needs-human`).


## 2026-10-08: Two-epoch vetting tool (D-017, cycle 9a)
- `scripts/epoch_compare.py`: proper motion and variability of one target from two public level-3 catalogs of one
  filter, with a local median frame tie. Program 6882 (VENUS, 2026-06-05) gives SMACS 0723 a 4-year second epoch in
  F150W, F182M, F210M, F300M, F410M and F444W (SOURCES "Second epochs").
- **Handoff:** the vetting record for `f200w_2804` follows in its own PR (inconclusive, `needs-human`).


## 2026-10-08: One-sided stellar-locus size test (D-016, cycle 8)
- Bright calibration stars have inflated r50 (5–8 px under 20.5 mag), so D-015's two-sided band around 2.86 px
  missed the unsaturated stellar sequence at r50 ≈ 2.0 px. The size test is now 0.5–1.2 × r50_psf.
- Run `20261007T144011Z-11342d69`: the locus adds 90 stars, not 16. The star stratum has 109; its top 10 is all PSF-like.
  `f200w_1874` is now a star.
- Point-like sources left in the galaxy top 20 are faint (mag > 24), blends, or `2804`, whose red
  F356W−F444W makes it a brown-dwarf-like candidate to vet. Details are in D-016.
- **Handoff:** TASKS Now 1 (vet `2804`), Now 2 (blended stars).


## 2026-10-08: Vetted four high-ranked SMACS galaxies; DJA photo-z for vetting (cycle 7)
- PR #16 (D-015) review fixes merged. Run `20261007T132538Z-96e911bb` (clean `725eac3`) reproduces the D-015 numbers.
- `scripts/vet_evidence.py --photoz`: the nearest DJA eazy entry, labelled model_prediction (SOURCES "Vetting
  (cycle 7)"). `/vet-candidate` now names the script and the real `candidates` subcommands.
- All four are ordinary; none is an artifact. Records are in `docs/candidates/`.

  | Source | Rank | Verdict |
  |---|---|---|
  | `829` | 3 | red, dusty galaxy at spectroscopic z = 2.74 (NED), a published F150W-dropout "z ≈ 11–20" candidate |
  | `1032` | 8 | lensed arc `[MJR2023] 028.2` (Mahler et al. 2023), a tangential pair with 028.1; blue colours likely from emission lines (hypothesis) |
  | `438` | 11 | uncatalogued; Balmer-break galaxy at z_phot 4.8 (hypothesis, 6-band photo-z) |
  | `1243` | 12 | catalogued red point-like high-z candidate, photometric z ≈ 5.6–5.75 |

- **Lesson:** after D-011/D-014/D-015 the top of the galaxy ranking is dominated by real but rare populations
  (lensed arcs, dusty and high-z galaxies), most already catalogued. The pipeline recovers known lensing
  features. Uncatalogued sources such as `438` are the discovery set.
- **Side finding:** the D-015 stellar locus missed the PSF-like star `f200w_1874` (F200W 21.4 mag, spikes)
  because its r50 (2.10 px) is 27% below r50_psf (TASKS Now 1).
- **Handoff:** TASKS Now 1 (stellar-locus lower bound) and Now 2 (blended stars).


## 2026-10-08: Stellar locus for stars missing from Gaia (D-015, cycle 6)
- `classify.stellar_locus`: a source counts as a star when its DJA detection-image r50 is within 20% of the
  catalogued stars' median and its colours are stellar. The DJA join now carries `r50_pix` and `mag_auto`.
- Run `20261007T130207Z-c8ffc470`: the locus added 16 stars to SMACS, and 3 of the 6 PSF-like sources left the galaxy top 20.
  `829`, `1032` and `438` are ranks 3, 8 and 11. Details are in D-015.
- **Failed approaches:**
  - pipeline CI and `semimajor_sigma` do not separate stars from galaxies, because spikes and
    saturation inflate them;
  - size alone admits compact galaxies, because their colours are too broad.
- **Handoff:** TASKS Now 1 (vet `829`, `1032`, `438`, `1243`). Three blended stars remain in the galaxy top
  20 (TASKS Now 2).


## 2026-10-07: Rank only confirmed detections (D-014, cycle 5)
- Quality gate: best-band S/N floor (`low_snr`) and single-band confirmation (`single_band`, confirmed by a
  DJA match). Too few survivors now fall back to the D-011 tests instead of ranking ungated.
- S/N is now inverted exactly from the pipeline's `abmag_err` everywhere: the features S/N ≥ 3 gate,
  the quality gate and the scripts. The linear approximation overstated S/N at low S/N.
- Run `20261007T124944Z-bbad4ab3`: spike and stripe detections in the SMACS galaxy top 20 fell from 5–6 to 1, and near-noise
  sources from about 6 to 0. `[YML2023] F150DB-C-4` and `[MJR2023] 028.2` are ranks 4 and 9. Evidence and
  counts are in D-014.
- **Failed approach:** an S/N floor in the reference band only removed red dropouts, including `829`
  (D-014).
- **Handoff:** TASKS Now 1 (stellar locus: about 5–6 faint PSF-like stars remain), Now 2 (vet `829`,
  `1032`, `438`, `1243`).

## 2026-10-07: Size-robust colours from DJA matched apertures (D-013, cycle 4)
- New `photometry.py`. The DJA v7.4 catalog is verified against its sha256 before it is cached, and is
  joined one-to-one within 0.2″. Colours now come from 0.5″ matched apertures.
- `features`: `ref_mag` and the morphology features keep the pipeline aperture's S/N gate, so sources
  without a DJA match keep their morphology. With matched photometry, a band counts as detected when DJA
  measured it at S/N ≥ 3. DAOFind sharpness/roundness apply only when 0 < CI_50_30 ≤ 1.8.
- **The size bias is gone, measured on the same 1,423 rows** (run `20261007T122054Z-c52935ec`, F200W−F277W, F200W aper50
  S/N > 10). Spearman between log area and colour:
  - aper50: +0.181 (p = 6.7e-12);
  - isophotal: −0.312 (p = 1.5e-33);
  - DJA 0.5″: −0.012 (p = 0.66).

  Re-measure with `python scripts/feature_size_bias.py --run-dir <outputs>/runs/20261007T122054Z-c52935ec --sample
  smacs0723_nircam --compare dja05`.
- Join coverage: 2,729 of 5,254 sources matched one-to-one. Nearest-neighbour matching gave 2,920, of
  which 191 were fragments sharing one DJA object.
- **Ranking:** the sources vetted in #13 dropped (`2925` to rank 1297, `2559` to 482, `1096` to 296). Two
  catalogued lens-related objects are in the galaxy top 20 (observed cross-matches):
  - rank 7 `f277w_829`, SIMBAD `[YML2023] F150DB-C-4` (also NED G_Lens);
  - rank 13 `f200w_1032`, NED `SMACS J0723-73:[MJR2023] 028.2` (G_Lens).
- **Top-20 purity is still mixed** (visual, unvetted):
  - 4 faint PSF-like stars missing from Gaia;
  - 5–6 detections on diffraction spikes or parallel stripes (a new artifact class the D-011 gate misses);
  - about 6 faint, compact or near-noise sources, one of them hot-pixel-like;
  - 3 arc-like sources;
  - 1 catalogued elongated galaxy.
- Failed approaches, both fixed after `/code-review` (15 findings, all addressed):
  - nearest-neighbour joining (fragments shared photometry);
  - gating morphology on DJA S/N, which erased the morphology of 44% of sources.
  The first run, `20261007T120528Z-378af5a1`, used both.
- **Handoff:** TASKS Now 1 (mask detections on diffraction spikes and stripes), Now 2 (S/N floor for
  ranking), Now 3 (stellar locus), Now 4 (vet the catalogued lensed images and arcs).

## 2026-10-07: First vetting: three arc-like galaxy candidates (cycle 3)
- New `scripts/vet_evidence.py` gathers vetting evidence:
  - per-band catalog rows;
  - radius and tangential alignment from both the catalog orientation and image moments (they agree
    to within 1–7°);
  - nearest multiple image in Mahler+2022 `arcs.dat`;
  - nearest star;
  - SIMBAD/NED/Gaia cross-match at 1″ and 3″;
  - six-band S3 cutouts.
- Vetted SMACS NIRCam `f200w_2925`, `f200w_2559` and `f200w_1096` (records in `docs/candidates/`; store status
  `explained`):
  - none is among the 62 Mahler+2022 constraint images (nearest 24–45″); this does not show they are
    singly imaged, which needs the model's critical curves (M3);
  - 2925 and 2559 are not tangentially aligned (45–60°); 1096 is at 19°, consistent with weak shear
    (`hypothesis`);
  - NED knows 2925 (z 1.98) and 1096 (z 1.36, with catalogued clumps) as background galaxies.
- **Systematic finding (derived):** the baseline's colour and shape features are size-biased.
  - aper50 F200W−F277W reddens with isophotal area (median +0.77 → +0.99, Spearman 0.21,
    p ≈ 1e-16), while isophotal colour does the opposite (+0.71 → +0.02). EE apertures differ in angular
    size between SW and LW.
  - Reproduce with `python scripts/feature_size_bias.py --run-dir <outputs>/runs/20261007T040938Z-01527ace
    --sample smacs0723_nircam`: sources detected in F200W and F277W with F200W aper50 S/N > 10, F200W
    isophotal-area bins [0, 50, 200, 1000, ∞) px.
  - DAOFind sharpness reaches +145σ on clumpy extended galaxies.

  This explains these three candidates (verdict `catalog effect`) and sets the next priority (TASKS Now 1).
- **Handoff:** TASKS Now 1, size-robust features (DJA matched-aperture colours; sharpness only for compact
  sources).

## 2026-10-07: Stars ranked as their own stratum (D-012)
- New `classify.classify_sources`. One bulk Gaia DR3 + SIMBAD cross-match over the whole catalog
  (about 8 s per sample) labels stars. The runner ranks them as `<sample>-stars` with their own top k;
  galaxies are ranked without them.
- Failed approach: the pipeline's `is_extended` flag labels every bright, saturated star in the top 20
  as extended.
- Real data, run `20261007T040938Z-01527ace`:
  - Stars found: SMACS 52, MIRI 12, CEERS 7. Of these, 40, 8 and 7 passed the gate and were ranked as
    `-stars`.
  - Galaxy-stratum top 20s: 0 cross-matched stars (SMACS had 7), 1/60 image-quality flags.
- Visual check (unvetted): the SMACS galaxy top 20 is now mostly interacting, clumpy or elongated
  galaxies, including three arc-like sources (`f200w_2925`, `f200w_2559`, `f200w_1096`). About 4
  faint PSF-like sources without Gaia counterparts remain.
- `/code-review` found 15 issues, all fixed. The main ones:
  - a classification leaving fewer than 2 galaxies could abort the run;
  - stars were dropped entirely when there were fewer than `min_stars`;
  - the offline suite made live CDS calls;
  - the rule used any match instead of the nearest one.
- **Handoff:** TASKS Now 1 (vet the arc-like sources against published lens models), then Now 2
  (stellar locus for faint stars).

## 2026-10-07: Quality gate before ranking (D-011)
- New `quality.assess_sources` with `cutouts.sample_weight_map`. A coarse WHT map (1″ cells,
  concurrent S3 byte ranges, about 10 s per 1.8 GB mosaic) gives each source's relative weight and
  edge distance. A CI_50_30 test
  catches sources sharper than the PSF. Ranking now sees only sources that pass.
- Real data, run `20261007T033832Z-cfcf6032`: top-20 sources with a cutout image-quality flag fell from
  20/60 to 2/60.
  - SMACS NIRCam: 6→1. MIRI: 10→0. CEERS: 4→1.
  - Gated out: 28% of SMACS NIRCam, 55% of MIRI, 28% of CEERS.
- `/code-review` found 15 issues in the first version, all fixed:
  - edge distance was snapped to cells, so `edge` never fired for LW or MIRI;
  - a gate passing too few sources could abort the run;
  - the gate ran even when unconfigured;
  - noise was labelled as artifacts.
- Visual check (unvetted): the SMACS NIRCam top 20 is now about 12 bright stars plus 8 galaxies, which
  include interacting pairs and the two arc-like sources (`f200w_2925`, `f200w_2559`). Low-weight
  noise and streaks are gone. Stars dominate, so star/galaxy separation is next (TASKS Now 1).
- The agent self-merge policy was adopted (owner decision; CLAUDE.md "Merge policy and version
  control"), and PRs #1–#10 were merged.
- **Handoff:** TASKS Now 1 (star/galaxy separation).

## 2026-10-07: M0 bootstrap batch landed; first real-data run (M1 slice)
- Nine parallel units became PRs #1–#9: archive, catalog, rank, cutouts, crossmatch, runner/CLI, OSS,
  agent harness, landscape. The integration branch merges all of them and adds a contact sheet to the
  runner. 297 offline tests pass.
- First end-to-end run on real public data: run `20261007T020124Z-4bfabaaa`, config `reference_sample_v1`,
  about 3 minutes on the owner's laptop.
  - Merged sources: SMACS 0723 NIRCam (6 bands) 5,254; MIRI (4 bands) 530; CEERS t021 (7 bands) 7,582.
  - The top 20 per sample get cutouts through S3 byte-range reads (no full i2d download) and a
    SIMBAD/NED/Gaia cross-check.
- Results. These come from the integrating agent's visual classification of the contact sheets
  plus the cross-match; nothing is vetted.
  - SMACS NIRCam top 20: mostly bright stars with diffraction spikes (7 confirmed by Gaia/SIMBAD,
    about 11 PSF-like), 2 image artifacts (a streak and low-weight noise), and galaxies or blends.
    Ranks 6 and 19 are elongated and arc-like; they are hypotheses to vet against published lens models.
  - MIRI top 20: 10/20 carry image-quality flags (edge or low weight). One known lens-related object
    (NED `G_Lens`) was recovered; it is a known object, not a discovery.
  - CEERS control: with F200W only, about 16/20 were artifacts (edges, hot-pixel-like compact sources,
    linear streaks). With all 7 bands, about 5/20 are artifacts and the rest are structured galaxies, so
    cross-band features matter.
  - Interpretation: the baseline mostly surfaces stars and instrument or processing artifacts, as
    expected. Quality gating and star/galaxy separation come next (TASKS Now 1–2).
- Injection-recovery (unit 3, NIRCam): only LOF clearly beats random on every injection type. The
  combined score reaches precision@50 of 0.06–0.20. Nothing is tuned toward one injection type until
  vetted labels exist (D-004).
- Data caveats: program 2736 catalogs were made with jwst 2.0.1 and CEERS with jwst 3.0.0, and deblending
  changed in between (D-010). The CEERS `s_ra/s_dec` is the MIRI target; use `s_region` instead.
- Process lessons:
  - `setup-uv` has no floating major tag, so pin the full version.
  - Workers collided in the shared scratchpad; each now gets its own subdirectory (CLAUDE.md).
  - Unit 5's `gh pr create` was blocked, so the coordinator opened #9 with an inline body;
    `--body-file` is denied by project settings.
- Guardrails:
  - `main` is protected: a PR and 4 CI checks are required, admins included.
  - A ruleset blocks force-push on every branch.
  - Private vulnerability reporting and Dependabot security updates are on.
  - Direct commits to `main` happened only in Step 0, before protection existed.
- **Handoff:** the owner merges #1–#9 in any order, then this integration PR (updated by merging `main`
  into it). The next cycle starts at TASKS "Now" item 1.

## 2026-10-07: M0 bootstrap started
- Created repository skeleton: interfaces (`schema.py`, stage stubs with fixed signatures), state files,
  CI, BSD-3-Clause license, verbatim agent charter (`docs/agent-charter.md`) imported by `CLAUDE.md`.
- Verified on MAST: program 2736 level-3 NIRCam/MIRI imaging is public; catalogs ~3 MB vs NIRCam i2d
  ~1.8 GB, hence the catalog-first slice (D-001). The S3 mirror key pattern is confirmed.
- Owner decisions: public repo; every change via PR and the owner merges; chat in Chinese.
