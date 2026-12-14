"""DESI colour comparison. Pure CPU routines shared by the station and offline replay."""

import hashlib
import io
import json
import math
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import binomtest

BANDS = ("G", "R", "Z", "W1", "W2")
COLOURS = ("g − r", "r − z", "z − W1", "W1 − W2")
CLASSES = ("STAR", "GALAXY", "QSO")
# Full SFD column only for extragalactic sources. Compare stars at similar reddening.
EXTINCTION = np.array([3.214, 2.165, 1.211, 0.184, 0.113])
INJECTIONS = {
    "g excess": [0],
    "z excess": [2],
    "W2 excess": [4],
    "W1 + W2 excess": [3, 4],
}
PLAN = dict(
    fit=24,
    calibration=24,
    test=160,
    per_field=64,
    max_fit=512,
    field_gap_deg=3.2,
    max_radius_deg=1.5,
    max_reddening=0.15,
    seed="forbit/colours/v1",
    bands=BANDS,
    neighbours=64,
    injections=INJECTIONS,
    amplitudes_mag=[0.4, 0.7, 1.0, 1.3],
    quantile=0.99,
    min_gain=0.03,
    alpha=0.01,
    max_alert_upper=0.02,
    max_group_loss=0.05,
    min_coverage=0.95,
    split="Half bright and half dark per phase. Separate fields in arrival order. Keep one in five for exploration by tag hash. Pre-lock data can only train or explore.",
    test_definition="One frozen pooled threshold per arm on unchanged calibration sources. Test each held-out source unchanged and with one synthetic brightening at fixed absolute flux error. Count new triggers only. One final analysis.",
    gate="Field sign test, recovery gain, non-increasing background flags, field bootstrap bound, coverage and subgroup checks. Eligible only for independent review. No automatic promotion.",
)


def digest(value):
    return hashlib.sha256(
        json.dumps(
            value, sort_keys=True, allow_nan=False, separators=(",", ":")
        ).encode()
    ).hexdigest()


def distance(a, b):
    ra, dec = np.radians(a)
    r, d = np.radians(b)
    s = (
        math.sin((dec - d) / 2) ** 2
        + math.cos(dec) * math.cos(d) * math.sin((ra - r) / 2) ** 2
    )
    return math.degrees(2 * math.asin(math.sqrt(min(1, s))))


def extract(raw, field):
    """Use matched redrock and fibermap rows from one hash-checked original file."""
    program, pixel = field["tag"].split("/")
    with fits.open(io.BytesIO(raw), memmap=False) as hd:
        hdr = hd[0].header
        if (
            hdr["PROGRAM"],
            hdr["SURVEY"],
            hdr["HPXPIXEL"],
            hdr["HPXNSIDE"],
            str(hdr["HPXNEST"]),
        ) != (program, "main", int(pixel), 64, "True"):
            raise ValueError("Incorrect DESI footprint")
        f, t = hd["FIBERMAP"].data, hd["REDSHIFTS"].data
        if not np.array_equal(f["TARGETID"], t["TARGETID"]) or len(
            set(t["TARGETID"])
        ) != len(t):
            raise ValueError("DESI identity mismatch")
        flux = np.column_stack([f["FLUX_" + k] for k in BANDS]).astype(float)
        ivar = np.column_stack([f["FLUX_IVAR_" + k] for k in BANDS]).astype(float)
        sn = flux * np.sqrt(np.maximum(ivar, 0))
        keep = (
            (f["OBJTYPE"] == "TGT")
            & (f["COADD_FIBERSTATUS"] == 0)
            & (f["MASKBITS"] == 0)
        )
        keep &= (
            (t["ZWARN"] == 0)
            & (t["DELTACHI2"] >= 25)
            & np.isfinite(t["Z"])
            & np.isfinite(t["ZERR"])
            & (t["ZERR"] > 0)
        )
        keep &= np.isin(t["SPECTYPE"], CLASSES) & np.isin(f["PHOTSYS"], ["N", "S"])
        keep &= (
            (f["EBV"] >= 0)
            & (f["EBV"] <= PLAN["max_reddening"])
            & np.all((sn >= 5) & np.isfinite(sn), axis=1)
        )
        rows = []
        for i in np.flatnonzero(keep):
            ra, dec = float(f["TARGET_RA"][i]), float(f["TARGET_DEC"][i])
            if (
                not (0 <= ra < 360 and -90 <= dec <= 90)
                or distance([ra, dec], field["center"]) > PLAN["max_radius_deg"]
            ):
                raise ValueError("DESI position outside assigned field")
            rows.append(
                dict(
                    id=str(t["TARGETID"][i]),
                    ra=ra,
                    dec=dec,
                    kind=str(t["SPECTYPE"][i]).strip(),
                    sub=str(t["SUBTYPE"][i]).strip(),
                    z=float(t["Z"][i]),
                    zerr=float(t["ZERR"][i]),
                    ebv=float(f["EBV"][i]),
                    system=str(f["PHOTSYS"][i]),
                    shape=str(f["MORPHTYPE"][i]).strip(),
                    flux=flux[i].tolist(),
                    ivar=ivar[i].tolist(),
                )
            )
    return sorted(rows, key=lambda a: digest([PLAN["seed"], a["id"]]))


def features(row):
    flux = np.array(row["flux"])
    mag = 22.5 - 2.5 * np.log10(flux)
    if row["kind"] != "STAR":
        mag -= EXTINCTION * row["ebv"]
    errors = (2.5 / np.log(10)) / (flux * np.sqrt(row["ivar"]))
    return -np.diff(mag), np.hypot(errors[1:], errors[:-1]), float(mag[1])


def context(row, r):
    # No band being perturbed is used in this neighbourhood definition.
    star = row["kind"] == "STAR"
    return [
        r / 1.5,
        0 if star else math.asinh(row["z"]) / 0.08,
        row["ebv"] / 0.05,
        float(row["system"] == "N"),
        float(row["shape"] == "PSF") * 2,
        *[5 * float(star and row["sub"].startswith(s)) for s in "OBAFGKM"],
    ]


class Peers:
    def __init__(self, fields):
        self.groups = {}
        for kind in CLASSES:
            items = [
                (i, row) for i, rows in fields for row in rows if row["kind"] == kind
            ]
            if len(items) < 32:
                continue
            colours = []
            coords = []
            for _, row in items:
                c, _, r = features(row)
                colours.append(c)
                coords.append(context(row, r))
            colours = np.array(colours)
            fields_used = np.array([i for i, _ in items])
            if len(set(fields_used)) < 3:
                continue
            self.groups[kind] = (
                colours,
                fields_used,
                cKDTree(coords),
                summary(colours),
            )

    def estimate(self, row):
        if row["kind"] not in self.groups:
            return None
        values, fields, tree, baseline = self.groups[row["kind"]]
        _, _, r = features(row)
        dist, ix = tree.query(
            context(row, r),
            k=min(len(values), PLAN["neighbours"]),
            distance_upper_bound=2.5,
        )
        ix = ix[np.isfinite(dist)]
        if len(ix) < 32 or len(set(fields[ix])) < 3:
            return None
        return baseline, summary(values[ix]), len(ix), len(set(fields[ix]))


def summary(values):
    median = np.median(values, axis=0)
    return median, np.maximum(0.05, 1.4826 * np.median(np.abs(values - median), axis=0))


def residuals(row, model):
    c, err, _ = features(row)
    median, scale = model
    return (c - median) / np.hypot(scale, err)


def explanation(row, peers):
    est = peers.estimate(row)
    if est is None:
        return None
    _, model, n, k = est
    residual = residuals(row, model)
    i = int(np.argmax(np.abs(residual)))
    return dict(
        metric=COLOURS[i],
        value=float(features(row)[0][i]),
        center=float(model[0][i]),
        error=float(features(row)[1][i]),
        spread=float(model[1][i]),
        score=float(abs(residual[i])),
        peers=n,
        fields=k,
        unit="mag",
        sample=row["kind"],
        channel="DESI colours",
    )


def assignment(field, idx):
    # Shuffled source order is fixed by ID before measuring any residual.
    key = list(INJECTIONS)[idx % 4]
    amp = PLAN["amplitudes_mag"][(idx // 4 + field) % 4]
    return key, amp


def evaluate(fields):
    """The only unblinding function. All phases and all measurements must be complete."""
    fit = []
    cal = []
    test = []
    coords = []
    seen = set()
    for info, rows in fields:
        role = info["role"]
        if (
            role not in ("fit", "calibration", "test")
            or len(rows) < PLAN["per_field"]
            or (role != "fit" and len(rows) != PLAN["per_field"])
        ):
            raise ValueError("Invalid study batch")
        if any(distance(info["center"], p) < PLAN["field_gap_deg"] for p in coords):
            raise ValueError("Overlapping fields")
        coords.append(info["center"])
        for row in rows:
            if (
                row["id"] in seen
                or distance([row["ra"], row["dec"]], info["center"])
                > PLAN["max_radius_deg"]
            ):
                raise ValueError("Leaked source")
            seen.add(row["id"])
        {"fit": fit, "calibration": cal, "test": test}[role].append((info, rows))
    for role, batch in (("fit", fit), ("calibration", cal), ("test", test)):
        for program in ("dark", "bright"):
            if (
                sum(f["tag"].startswith(program + "/") for f, _ in batch)
                != PLAN[role] // 2
            ):
                raise ValueError("Study incomplete")
    peers = Peers([(f["id"], rows) for f, rows in fit])

    def measure(row, inject=None):
        est = peers.estimate(row)
        sample = row
        if inject:
            key, amplitude = inject
            flux = np.array(row["flux"])
            flux[INJECTIONS[key]] *= 10 ** (0.4 * amplitude)
            sample = dict(row, flux=flux.tolist())
        if est is None:
            group = peers.groups.get(row["kind"])
            return np.array(
                [max(abs(residuals(sample, group[3]))) if group else np.nan, np.nan]
            )
        return np.array([max(abs(residuals(sample, s))) for s in est[:2]])

    calibration = np.array([measure(row) for _, rows in cal for row in rows])
    eligible = int(np.isfinite(calibration[:, 1]).sum())
    if not eligible:
        raise ValueError("No calibration support")
    thresholds = np.nanquantile(calibration, PLAN["quantile"], axis=0, method="higher")
    gains = []
    background = []
    groups = {}
    coverage = 0
    for f, rows in test:
        clean = np.zeros(2, int)
        detected = np.zeros(2, int)
        for j, row in enumerate(rows):
            injection = assignment(f["id"], j)
            base = measure(row)
            coverage += int(np.isfinite(base[1]))
            triggered = base > thresholds
            clean += triggered
            hit = (~triggered & (measure(row, injection) > thresholds)).astype(int)
            detected += hit
            for key in (injection[0], row["kind"], f["tag"].split("/")[0]):
                group = groups.setdefault(key, np.zeros(3, int))
                group += np.r_[1, hit]
        gains.append(detected)
        background.append(clean)
    total = len(test) * PLAN["per_field"]
    gain = np.array(gains)
    diff = gain[:, 1] - gain[:, 0]
    win = int((diff > 0).sum())
    loss = int((diff < 0).sum())
    p = (
        float(binomtest(win, win + loss, alternative="greater").pvalue)
        if win + loss
        else 1.0
    )
    recovery = gain.sum(axis=0) / total
    alert = np.array(background) / PLAN["per_field"]
    rng = np.random.default_rng(8749221)
    # Resample whole fields within each programme. Objects in a field are correlated.
    resampled = np.zeros(10000)
    for program in ("bright", "dark"):
        sub = alert[
            [i for i, (f, _) in enumerate(test) if f["tag"].startswith(program + "/")],
            1,
        ]
        resampled += rng.choice(sub, (len(resampled), len(sub))).mean(axis=1) / 2
    upper = float(np.quantile(resampled, 0.95, method="higher"))
    checks = dict(
        coverage=min(eligible / (len(cal) * PLAN["per_field"]), coverage / total)
        >= PLAN["min_coverage"],
        gain=recovery[1] - recovery[0] >= PLAN["min_gain"],
        sign=p <= PLAN["alpha"],
        background=alert[:, 1].sum() <= alert[:, 0].sum(),
        upper=0 < upper <= PLAN["max_alert_upper"],
        subgroups=all(
            n >= 100 and (b - a) / n >= -PLAN["max_group_loss"]
            for n, a, b in groups.values()
        )
        and all(k in groups for k in CLASSES),
    )
    return dict(
        n=total,
        covered=coverage,
        calibrated=eligible,
        thresholds=thresholds.tolist(),
        recovery=recovery.tolist(),
        background=alert.mean(axis=0).tolist(),
        upper=upper,
        wins=win,
        losses=loss,
        p=p,
        subgroups={k: g.tolist() for k, g in groups.items()},
        checks={k: bool(v) for k, v in checks.items()},
        eligible_for_review=bool(all(checks.values())),
        promoted=False,
    )


def replay(manifest, read):
    plan = manifest["plan"]
    if digest(plan) != digest(PLAN):
        raise ValueError("Wrong plan")
    fields = []
    for field in manifest["fields"]:
        if field["role"] in ("calibration", "test") and (
            field["id"] <= manifest["cutoff"] or field["started"] <= manifest["start"]
        ):
            raise ValueError("Stale evaluation field")
        raw = read(field["hash"])
        if hashlib.sha256(raw).hexdigest() != field["hash"]:
            raise ValueError("Changed DESI response")
        n = PLAN["max_fit"] if field["role"] == "fit" else PLAN["per_field"]
        rows = extract(raw, field)[:n]
        if digest(rows) != field["selection"]:
            raise ValueError("Changed source selection")
        fields.append((field, rows))
    return evaluate(fields)


if __name__ == "__main__":
    from pathlib import Path

    root = Path(__file__).parent
    receipt = json.loads((root / "study.json").read_text())
    computed = replay(receipt, lambda h: (root / "fits" / h).read_bytes())
    if digest(computed) != receipt["result_hash"]:
        raise ValueError("Changed analysis")
    print(json.dumps(computed, indent=2))
