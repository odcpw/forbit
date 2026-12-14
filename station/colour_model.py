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
INJECTIONS = ("warm dust", "hot component", "emission line", "red continuum")
METHODS = ("stratified median", "matched diagonal", "matched covariance")
PLAN = dict(
    fit=40,
    calibration=48,
    test=160,
    per_field=64,
    max_fit=512,
    field_gap_deg=3.2,
    max_radius_deg=1.5,
    max_reddening=0.15,
    seed="forbit/colours/v2",
    bands=BANDS,
    neighbours=64,
    methods=METHODS,
    injections=INJECTIONS,
    amplitudes_mag=[0.2, 0.4, 0.7, 1.0],
    quantile=0.99,
    min_calibration=100,
    min_gain=0.03,
    alpha=0.01,
    max_alert_upper=0.02,
    max_group_loss=0.05,
    min_coverage=0.95,
    split="All phases prospectively enrolled. Equal bright and dark fields. Separate by 3.2 degrees from earlier fields. Keep one in five tags open by hash.",
    test_definition="One frozen rank threshold per method, programme and spectroscopic class. Inject a band-centre template and additional flux noise. One paired analysis. Abstentions are misses.",
    gate="Beat both comparators on recovery and field signs with Bonferroni correction. Guard unchanged burden, field bootstrap, coverage and subgroups. Manual review only.",
)
# Effective wavelengths (micrometres) and approximate optical band widths.
WAVE = np.array([0.477, 0.641, 0.926, 3.4, 4.6])
DIFFERENCE = -np.diff(np.eye(5), axis=0)


def measurement_cov(row):
    variance = (2.5 / math.log(10)) ** 2 / (np.square(row["flux"]) * row["ivar"])
    return (DIFFERENCE * variance) @ DIFFERENCE.T


def stratum(row):
    return (
        row["kind"],
        row["system"],
        row["sub"][:1]
        if row["kind"] == "STAR"
        else math.floor(math.asinh(row["z"]) / 0.1),
    )


def covariance_score(row, median, scale, values, noise):
    # Winsorize outliers, subtract estimated colour noise and project
    # the intrinsic covariance onto the positive semidefinite cone.
    x = np.clip(values - median, -3 * scale, 3 * scale)
    empirical = x.T @ x / len(x)
    lam, basis = np.linalg.eigh(empirical - noise.mean(axis=0))
    intrinsic = (basis * np.maximum(0.04**2, lam)) @ basis.T
    cov = 0.8 * intrinsic + 0.2 * np.diag(np.diag(intrinsic)) + measurement_cov(row)
    delta = features(row)[0] - median
    precision = np.linalg.inv(cov)
    residual = precision @ delta
    return math.sqrt(max(0.0, float(delta @ residual))), residual / np.sqrt(
        np.diag(precision)
    )


def perturb(row, injection):
    family, amp = injection
    rng = np.random.default_rng(
        int(digest([PLAN["seed"], row["id"], "spectrum"])[:16], 16)
    )
    rest = WAVE / (1 + max(0, row["z"]) if row["kind"] != "STAR" else 1)
    if family in ("warm dust", "hot component"):
        temperature = (
            rng.uniform(500, 1400)
            if family == "warm dust"
            else rng.uniform(8000, 30000)
        )
        shape = rest**-3 / np.expm1(np.minimum(600, 14387.77 / (rest * temperature)))
    elif family == "red continuum":
        shape = rest ** rng.uniform(0.5, 2.0)
    else:
        # Choose one redshifted line near an optical passband and approximate
        # the response with Gaussian windows rather than a delta in one band.
        lines = (
            np.array([0.1216, 0.1549, 0.2798, 0.3727, 0.4861, 0.5007, 0.6563])
            if row["kind"] != "STAR"
            else np.array([0.4861, 0.6563])
        )
        delta = (lines[:, None] / rest[:3] - 1) / np.array([0.13, 0.10, 0.08])
        choices = np.flatnonzero(np.min(abs(delta), axis=1) < 1.5)
        j = (
            rng.choice(choices)
            if len(choices)
            else np.argmin(np.min(abs(delta), axis=1))
        )
        shape = np.r_[np.exp(-0.5 * np.minimum(600, delta[j] ** 2)), 0.0, 0.0]
    flux = np.asarray(row["flux"])
    if row["kind"] != "STAR":
        shape = shape * 10 ** (-0.4 * EXTINCTION * row["ebv"])
    ref = np.argmax(shape)
    extra = shape / shape[ref] * flux[ref] * np.expm1(0.4 * math.log(10) * amp)
    # Conservative photon-limited approximation. Keep measured noise in
    # the original observation and add only noise from the new component.
    variance = 1 / np.asarray(row["ivar"])
    increment = variance * extra / flux
    new = flux + extra + rng.normal(size=5) * np.sqrt(increment)
    ivar = 1 / (variance + increment)
    if np.any(new * np.sqrt(ivar) < 5):
        return None
    return dict(row, flux=new.tolist(), ivar=ivar.tolist())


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
                # A HEALPix centroid need not enclose every target within
                # the locked aperture. Never admit out-of-aperture rows.
                continue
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
    # Recompute this neighbourhood after every perturbation, including changes to r.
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
        self.strata = {}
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
            strata = {}
            for j, (_, row) in enumerate(items):
                strata.setdefault(stratum(row), []).append(j)
            for key, indices in strata.items():
                if len(indices) >= 32 and len(set(fields_used[indices])) >= 3:
                    self.strata[key] = summary(colours[indices])
            self.groups[kind] = (
                colours,
                fields_used,
                cKDTree(coords),
                summary(colours),
                np.array([measurement_cov(row) for _, row in items]),
            )

    def estimate(self, row):
        if row["kind"] not in self.groups:
            return None
        values, fields, tree, baseline, noise = self.groups[row["kind"]]
        _, _, r = features(row)
        dist, ix = tree.query(
            context(row, r),
            k=min(len(values), PLAN["neighbours"]),
            distance_upper_bound=2.5,
        )
        ix = ix[np.isfinite(dist)]
        if len(ix) < 32 or len(set(fields[ix])) < 3:
            return None
        model = summary(values[ix])
        return (
            self.strata.get(stratum(row), baseline),
            model,
            len(ix),
            len(set(fields[ix])),
            covariance_score(row, *model, values[ix], noise[ix]),
        )

    def scores(self, row):
        result = np.full(len(METHODS), np.nan)
        if row is None or row["kind"] not in self.groups:
            return result
        broad = self.strata.get(stratum(row), self.groups[row["kind"]][3])
        result[0] = np.max(np.abs(residuals(row, broad)))
        est = self.estimate(row)
        if est:
            result[1] = np.max(np.abs(residuals(row, est[1])))
            result[2] = est[4][0]
        return result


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
    _, model, n, k, (score, residual) = est
    i = int(np.argmax(np.abs(residual)))
    return dict(
        metric=COLOURS[i],
        value=float(features(row)[0][i]),
        center=float(model[0][i]),
        error=float(features(row)[1][i]),
        spread=float(model[1][i]),
        score=score,
        conditional=float(residual[i]),
        peers=n,
        fields=k,
        unit="mag",
        sample=row["kind"],
        channel="DESI colours",
    )


def assignment(field, idx):
    # Shuffled source order is fixed by ID before measuring any residual.
    key = INJECTIONS[idx % 4]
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
            or (role == "test" and len(rows) != PLAN["per_field"])
            or len(rows) > PLAN["max_fit"]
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

    def cell(f, row):
        return f["tag"].split("/")[0] + "/" + row["kind"]

    calibration = {}
    for f, rows in cal:
        for row in rows:
            calibration.setdefault(cell(f, row), []).append(peers.scores(row))
    thresholds = {}
    supports = {}
    for key, items in calibration.items():
        cuts = []
        counts = []
        for col in np.array(items).T:
            x = np.sort(col[np.isfinite(col)])
            counts.append(len(x))
            rank = math.ceil(PLAN["quantile"] * (len(x) + 1))
            cuts.append(
                float(x[rank - 1])
                if len(x) >= max(PLAN["min_calibration"], rank)
                else None
            )
        supports[key] = counts
        thresholds[key] = cuts
    coverage = np.zeros(3, int)
    gains = []
    matched = []
    groups = {}
    background = []
    matched_alerts = np.zeros(3, int)
    common_n = 0
    declined = np.zeros(2, int)
    charged = []
    for f, rows in test:
        clean = np.zeros(3, int)
        detected = np.zeros(3, int)
        paired = np.zeros(3, int)
        fallback = 0
        for j, row in enumerate(rows):
            injection = assignment(f["id"], j)
            cut = np.array(thresholds.get(cell(f, row), [None] * 3), dtype=float)
            base = peers.scores(row)
            altered = peers.scores(perturb(row, injection))
            ready = np.isfinite(base) & np.isfinite(cut)
            coverage += ready
            triggered = ready & (base > cut)
            clean += triggered
            if ready.all():
                common_n += 1
                matched_alerts += triggered
            if not ready[2]:
                declined += triggered[:2]
                fallback += int(triggered[:2].any())
            hit = (ready & ~triggered & (altered > cut)).astype(int)
            detected += hit
            if ready.all() and np.isfinite(altered).all():
                paired += hit
            for key in (
                injection[0],
                str(injection[1]) + " mag",
                row["kind"],
                f["tag"].split("/")[0],
            ):
                groups.setdefault(key, np.zeros(4, int))[:] += np.r_[1, hit]
        gains.append(detected)
        matched.append(paired)
        background.append(clean)
        charged.append(clean[2] + fallback)
    total = len(test) * PLAN["per_field"]
    gain = np.array(gains)
    recovery = gain.sum(axis=0) / total
    matched_recovery = np.array(matched).sum(axis=0) / total
    alert = np.array(background) / PLAN["per_field"]
    comparisons = []
    for i in (0, 1):
        diff = gain[:, 2] - gain[:, i]
        win, loss = int((diff > 0).sum()), int((diff < 0).sum())
        p = (
            float(binomtest(win, win + loss, alternative="greater").pvalue)
            if win + loss
            else 1.0
        )
        comparisons.append(dict(baseline=METHODS[i], wins=win, losses=loss, p=p))
    rng = np.random.default_rng(8749221)
    resampled = np.zeros(10000)
    for program in ("bright", "dark"):
        sub = (
            np.array(
                [
                    charged[i]
                    for i, (f, _) in enumerate(test)
                    if f["tag"].startswith(program + "/")
                ]
            )
            / PLAN["per_field"]
        )
        resampled += rng.choice(sub, (len(resampled), len(sub))).mean(axis=1) / 2
    upper = float(np.quantile(resampled, 0.95, method="higher"))
    calibrated = sum(v[2] for v in supports.values())
    checks = dict(
        coverage=min(
            calibrated / sum(len(rows) for _, rows in cal), coverage.min() / total
        )
        >= PLAN["min_coverage"],
        gain=recovery[2] - max(recovery[:2]) >= PLAN["min_gain"],
        common_support=matched_recovery[2] > max(matched_recovery[:2]),
        sign=all(x["p"] <= PLAN["alpha"] / 2 for x in comparisons),
        background=sum(charged) <= min(np.array(background).sum(axis=0)[:2]),
        paired_background=common_n / total >= PLAN["min_coverage"]
        and matched_alerts[2] <= min(matched_alerts[:2]),
        upper=0 < upper <= PLAN["max_alert_upper"],
        subgroups=all(
            n >= 100 and (c - max(a, b)) / n >= -PLAN["max_group_loss"]
            for n, a, b, c in groups.values()
        )
        and all(k in groups for k in CLASSES),
    )
    return dict(
        n=total,
        methods=list(METHODS),
        covered=coverage.tolist(),
        calibrated=supports,
        thresholds=thresholds,
        recovery=recovery.tolist(),
        common_support_yield=matched_recovery.tolist(),
        background=alert.mean(axis=0).tolist(),
        matched_n=common_n,
        matched_alerts=matched_alerts.tolist(),
        declined_alerts=declined.tolist(),
        charged_background=float(sum(charged) / total),
        upper=upper,
        comparisons=comparisons,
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
        if field["sampling"] != manifest["sampling"] or (
            field["id"] <= manifest["cutoff"] or field["started"] <= manifest["start"]
        ):
            raise ValueError("Stale evaluation field")
        raw = read(field["hash"])
        if hashlib.sha256(raw).hexdigest() != field["hash"]:
            raise ValueError("Changed DESI response")
        n = PLAN["per_field"] if field["role"] == "test" else PLAN["max_fit"]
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
