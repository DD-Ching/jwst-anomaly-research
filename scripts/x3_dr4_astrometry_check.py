"""X3 G2 reopen check: per-transit AL precision of Gaia DR4 epoch astrometry on X3 dev sources.

Fetches DR4 ``EPOCH_ASTROMETRY`` (DataLink, ``DATAMODEL_GAIA`` CSV) for the given source ids, fits
the standard 5-parameter AL model to the AF CCDs used by AGIS, and reports the formal per-transit
sigma_AL and how well the formal errors describe the residuals (reduced chi^2 per CCD and the rms of
per-transit weighted-mean residuals in sigma units).

Labels: epoch astrometry is ``observed``; fits, sigmas and chi^2 are ``derived``. The 5-parameter
model (no binarity, no lensing) is an ASSUMPTION used only to test the error model.

Usage: python scripts/x3_dr4_astrometry_check.py OUT.json SOURCE_ID [SOURCE_ID ...]
Raw CSVs go to a temporary directory and are deleted after use.
"""

from __future__ import annotations

import csv
import io
import json
import math
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

DATALINK = "https://gea.esac.esa.int/data-server/data"
RELEASE = "Gaia DR4"
NS_PER_YEAR = 1e9 * 86400 * 365.25
AF = range(1, 10)  # index 0 is the SM CCD (its error is underestimated, DR4 docs §25.3.1)


def _arr(text: str) -> np.ndarray | None:
    text = text.strip().strip('"()')
    if not text:
        return None
    out = []
    for x in text.split(","):
        x = x.strip()
        out.append(np.nan if x in ("", "NaN", "null") else float(x))
    return np.array(out)


def _barr(text: str) -> np.ndarray | None:
    text = text.strip().strip('"()')
    return np.array([x.strip().lower() == "true" for x in text.split(",")]) if text else None


def ccd_measurements(rows: list[dict]) -> dict:
    """AF CCDs used by AGIS in AL: w, sigma, sin/cos scan angle, AL parallax factor, time (yr)."""
    cols: dict[str, list] = {k: [] for k in ("w", "e", "s", "c", "f", "t", "transit")}
    for k, r in enumerate(rows):
        if not r.get("parallax_factor_al"):
            continue
        w, e = _arr(r["centroid_pos_al"]), _arr(r["centroid_pos_error_al"])
        used, psi = _barr(r["used_by_agis_al"]), _arr(r["scan_pos_angle"])
        t = _arr(r["obs_time_tcb"])
        if w is None or e is None or used is None or psi is None or t is None:
            continue
        n_ccd = min(len(used), len(w), len(e), len(psi), len(t))
        for i in AF:
            if i < n_ccd and used[i] and np.isfinite(w[i]) and np.isfinite(e[i]) and e[i] > 0:
                p = math.radians(psi[i])
                cols["w"].append(w[i])
                cols["e"].append(e[i])
                cols["s"].append(math.sin(p))
                cols["c"].append(math.cos(p))
                cols["f"].append(float(r["parallax_factor_al"]))
                cols["t"].append(t[i] / NS_PER_YEAR)
                cols["transit"].append(k)
    return {k: np.array(v) for k, v in cols.items()}


def five_param_check(m: dict) -> dict:
    """Weighted 5-parameter AL fit; formal per-transit sigma and residual-based error checks."""
    n = len(m["w"])
    if n < 10:
        return {"n_ccd": int(n), "status": "too_few"}
    dt = m["t"] - m["t"].mean()
    a = np.column_stack([m["s"], m["c"], m["f"], m["s"] * dt, m["c"] * dt])
    sol, *_ = np.linalg.lstsq(a / m["e"][:, None], m["w"] / m["e"], rcond=None)
    res = m["w"] - a @ sol
    chi2_red = float(np.sum((res / m["e"]) ** 2) / (n - 5))
    z, sig_tr = [], []
    for k in np.unique(m["transit"]):
        sel = m["transit"] == k
        wts = 1.0 / m["e"][sel] ** 2
        sig_tr.append(1.0 / math.sqrt(wts.sum()))
        z.append(np.sum(res[sel] * wts) / wts.sum() * math.sqrt(wts.sum()))
    return {
        "n_ccd": int(n),
        "n_transit": len(sig_tr),
        "parallax_mas": float(sol[2]),
        "sigma_al_ccd_median_mas": float(np.median(m["e"])),
        "sigma_al_transit_median_mas": float(np.median(sig_tr)),
        "chi2_red_ccd": chi2_red,
        "rms_transit_z": float(np.sqrt(np.mean(np.square(z)))),
        "status": "ok",
    }


def fetch(source_id: int, attempts: int = 4) -> list[dict]:
    body = urllib.parse.urlencode(
        {
            "ID": str(source_id),
            "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY",
            "FORMAT": "csv",
            "RELEASE": RELEASE,
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
        }
    ).encode()
    for i in range(attempts):
        try:
            with urllib.request.urlopen(DATALINK, data=body, timeout=300) as resp:  # noqa: S310
                text = resp.read().decode()
            if text.strip():
                return list(csv.DictReader(io.StringIO(text)))
        except OSError:
            pass
        time.sleep(5 * (i + 1))  # sequential with back-off: parallel requests got empty replies
    return []


def main(argv: list[str]) -> int:
    out, ids = argv[0], [int(x) for x in argv[1:]]
    results = []
    for sid in ids:
        rows = fetch(sid)
        rec = {"source_id": sid, "n_rows": len(rows)}
        if rows:
            g = [float(r["g_mag"]) for r in rows if r.get("g_mag")]
            rec["g_mag"] = float(np.median(g)) if g else None
            rec["agis_source_excess_noise_mas"] = float(
                rows[0]["agis_source_excess_noise"] or "nan"
            )
            rec.update(five_param_check(ccd_measurements(rows)))
        else:
            rec["status"] = "no_data"
        results.append(rec)
        print(json.dumps(rec))
    meta = {
        "provenance": {
            "epoch_astrometry": "observed",
            "fits": "derived",
            "five_param_model": "assumption",
        },
        "release": RELEASE,
        "service": DATALINK,
        "accessed_utc": time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime()),
    }
    with open(out, "w") as fh:
        json.dump({"meta": meta, "sources": results}, fh, indent=1)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
