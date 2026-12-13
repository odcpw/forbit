"""Check a published compact-triple catalogue and test a fixed outer light-time signal."""

import csv
import hashlib
import io
import sys
from functools import lru_cache
from zipfile import ZipFile

import companion_field
import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from common import DATA, HERE, RAW, atomic_write, fb, sha, write_json
from scipy.optimize import least_squares
from scipy.special import erf

DOI = "10.5281/zenodo.25047082"
CATALOG = "https://zenodo.org/api/records/25047082/files/gaia_dr4_compact_triple_bh_impostors_catalog_v1.0.0.csv/content"
HASH = "ff7b4d5f287c36967e997712afc407204c908821cb2a954f7a548e890e59a5f7"
ROOT = DATA / "triples"
DAY = 86400.0
C = 299792.458


@lru_cache(maxsize=1)
def catalogue():
    raw = (RAW / HASH).read_bytes()
    if hashlib.sha256(raw).hexdigest() != HASH:
        raise ValueError("Recheck Doos catalogue")
    rows = list(csv.DictReader(raw.decode("utf-8-sig").splitlines()))
    index = {r["source_id"]: r for r in rows}
    if len(index) != len(rows) or len(index) != 339:
        raise ValueError("Incomplete triple list")
    return index


def lookup(source):
    if not isinstance(source, str) or not source.isdecimal():
        raise ValueError("Gaia source ID must be a decimal string")
    row = catalogue().get(source)
    if row is not None:
        return dict(
            doi=DOI,
            sha256=HASH,
            source_id=source,
            tic=row["tic_id"],
            inner=float(row["P_eb_days"]),
            outer=float(row["P_out_days"]),
            etv=row["etv_status"] or None,
        )


def supplement(parent, doc):
    if doc["program"] != "Companions" or not (match := lookup(doc["target"])):
        return None
    out = dict(catalogue=match)
    pointer = ROOT / parent
    if pointer.is_file():
        key = pointer.read_text().strip()
        report = fb.read(ROOT / (key + ".json"))
        if report["parent"] != parent or report["catalogue"] != match:
            raise ValueError("Stale triple analysis")
        out.update(digest=key, timing=report)
    return out


def times(raw, star, t):
    # FFI TIMECORR refers to the CCD center. Remove it, then use the direction
    # of this star and Earth's barycentric position. Spacecraft offset remains.
    with ZipFile(io.BytesIO(raw)) as z:
        names = [k for k in z.namelist() if k.lower().endswith(".fits")]
        if len(names) != 1:
            raise ValueError("Ambiguous time correction")
        with fits.open(io.BytesIO(z.read(names[0]))) as hd:
            h = hd[1].header
            if (h["TIMESYS"], h["BJDREFI"], h["BJDREFF"], h["TIMEPIXR"]) != (
                "TDB",
                2457000,
                0,
                0.5,
            ):
                raise ValueError("Unexpected TESS time reference")
            f = hd[1].data
            keep = (f["QUALITY"] == 0) & np.isfinite(f["TIME"])
            tt = np.array(f["TIME"][keep], float)
            ix = np.searchsorted(tt, t)
            if not np.array_equal(tt[ix], t):
                raise ValueError("Mismatched TESS timestamps")
            local = t - f["TIMECORR"][keep][ix].astype(float)
            dt = float(h["TIMEDEL"])
    knots = np.linspace(local.min(), local.max(), max(20, int(np.ptp(local) * 12)))
    direction = SkyCoord(
        float(star["ra"]), float(star["dec"]), unit="deg"
    ).cartesian.xyz.value
    pos = get_body_barycentric(
        "earth", Time(knots + 2457000, format="jd", scale="tdb")
    ).xyz.to_value("km")
    corrected = local + np.interp(local, knots, direction @ pos / C / DAY)
    if not np.isfinite(corrected).all() or np.any(np.diff(corrected) <= 0):
        raise ValueError("Invalid clock")
    return corrected, dt


def eclipse_times(t, flux, dt, p, origin):
    """Symmetric, exposure-integrated eclipse, free slope, continuum, depth and width."""
    rows = []
    for n in range(
        int(np.ceil((t.min() - origin) / p)), int(np.floor((t.max() - origin) / p)) + 1
    ):
        expected = origin + p * n
        mask = abs(t - expected) < 0.235
        x = t[mask] - expected
        if min(np.sum(x < -0.14), np.sum(x > 0.14), np.sum(abs(x) < 0.07)) < 3:
            continue
        y = flux[mask] / np.median(flux[mask])
        noise = max(0.0001, np.median(abs(np.diff(y))))

        def residual(v, x=x, y=y, noise=noise):
            center, width, depth, base, slope = v
            z = (x - center) / (np.sqrt(2) * width)
            s = dt / (2 * np.sqrt(2) * width)
            profile = (erf(z + s) - erf(z - s)) * np.sqrt(np.pi) / (4 * s)
            return (base + slope * x - depth * profile - y) / noise

        fit = least_squares(
            residual,
            [0, 0.06, 0.01, 1, 0],
            loss="soft_l1",
            bounds=([-0.08, 0.015, 0, 0.7, -0.4], [0.08, 0.11, 0.4, 1.3, 0.4]),
        )
        if not fit.success or fit.active_mask.any():
            continue
        rows.append(
            dict(
                cycle=n,
                expected=expected,
                offset_seconds=float(fit.x[0] * DAY),
                depth=float(fit.x[2]),
            )
        )
    if len(rows) < 5:
        raise ValueError("Insufficient eclipse coverage")
    return rows


def windows(doc):
    star = doc["evidence"]["deep"]["gaia"]
    checks = doc["evidence"]["field_check"]["tess"]
    p, _, epoch = checks["prediction"]
    results = []
    for item in checks["sectors"]:
        s = item["sector"]
        url = (
            companion_field.CUT
            + f"astrocut?ra={star['ra']}&dec={star['dec']}&x=11&y=11&units=px&sector={s}"
        )
        (ref,) = [r for r in doc["inputs"] if r["url"] == url]
        raw = (RAW / ref["sha256"]).read_bytes()
        if hashlib.sha256(raw).hexdigest() != ref["sha256"]:
            raise ValueError("Invalid cutout")
        _, _, (t, f, x, y) = companion_field.aperture(
            raw, star, s, item["camera"], item["ccd"]
        )
        tc, dt = times(raw, star, t)
        yy, xx = np.indices((11, 11))
        for radius in (1.5, 2.25):
            flux = f[:, np.hypot(xx - x, yy - y) <= radius].sum(axis=1)
            for j, kind in enumerate(("primary", "secondary")):
                rows = eclipse_times(tc, flux, dt, p, epoch + j * p / 2)
                offsets = [v["offset_seconds"] for v in rows]
                results.append(
                    dict(
                        sector=s,
                        aperture=radius,
                        kind=kind,
                        events=rows,
                        btjd=float(np.mean([v["expected"] for v in rows])),
                        mean=float(np.mean(offsets)),
                        se=float(
                            np.hypot(np.std(offsets, ddof=1) / np.sqrt(len(rows)), 2)
                        ),
                        clock_seconds=float(np.median(tc - t) * DAY),
                    )
                )
    return results


def delay(t, orbit, ratio):
    # Positive RV is receding. The proposed pair is opposite the observed giant.
    p, e, w = [float(orbit[k]) for k in ("period", "eccentricity", "arg_periastron")]
    w = np.deg2rad(w)
    epoch = Time(2017.5, format="jyear", scale="tcb").tdb.jd - 2457000
    mean = 2 * np.pi * (t - epoch - float(orbit["t_periastron"])) / p
    E = mean.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - mean) / (1 - e * np.cos(E))
    amplitude = (
        ratio
        * float(orbit["semi_amplitude_primary"])
        * p
        * DAY
        * np.sqrt(1 - e**2)
        / (2 * np.pi * C)
    )
    return -amplitude * (
        (np.cos(E) - e) * np.sin(w) + np.sqrt(1 - e**2) * np.sin(E) * np.cos(w)
    )


def compare(rows, orbit, ratio):
    # Each eclipse family has its own epoch and drift. No folding of the four
    # outer-orbit windows into dozens of independent tests.
    t, y, s = np.array([[r[k] for k in ("btjd", "mean", "se")] for r in rows]).T
    basis = np.stack([np.ones_like(t), (t - t.mean()) / 365.25], axis=1)
    signal = np.array(
        [
            delay(np.array([v["expected"] for v in r["events"]]), orbit, ratio).mean()
            for r in rows
        ]
    )

    def residual(obs, use):
        beta = np.linalg.lstsq(
            basis[use] / s[use, None], obs[use] / s[use], rcond=None
        )[0]
        return obs - basis @ beta

    def metrics(obs):
        res = residual(obs, slice(None))
        held = [residual(obs, np.arange(len(t)) != j)[j] for j in range(len(t))]
        return dict(
            chi2=float(np.sum((res / s) ** 2)),
            held_out_rms=float(np.sqrt(np.mean(np.square(held)))),
            residual_seconds=res.tolist(),
            held_out_seconds=np.array(held).tolist(),
        )

    return dict(
        linear=metrics(y),
        predicted=metrics(y - signal),
        delay_seconds=signal.tolist(),
        distinguishable_seconds=residual(signal, slice(None)).tolist(),
    )


def analyze(doc, orbits):
    sid = doc["target"]
    field = doc["evidence"]["field_check"]["field"]
    (orbit,) = [r for r in orbits if r["solution_type"] == "SB1"]
    (astro,) = [r for r in orbits if r["solution_type"] == "Orbital"]
    if any(
        v["source_id"] != sid
        or not any(
            all(
                v[k] == r[k]
                for k in (
                    "period",
                    "eccentricity",
                    "solution_type",
                    "semi_amplitude_primary",
                )
            )
            for r in field["solutions"]
        )
        for v in orbits
    ):
        raise ValueError("Gaia orbit changed")
    xp = field["xp"][0]
    mass = field["mass"]
    rows = windows(doc)
    cases = []
    for mode, a, b in [
        ("NSS", float(mass["m1"]), float(mass["m2"])),
        ("Photometric", float(xp["mass_gspphot"]), float(xp["alternative_mass"])),
    ]:
        p = doc["evidence"]["field_check"]["tess"]["prediction"][0]
        inner = 4.2083 * (b * p * p) ** (1 / 3)
        outer = 4.2083 * ((a + b) * float(astro["period"]) ** 2) ** (1 / 3)
        tests = []
        for radius in (1.5, 2.25):
            for kind in ("primary", "secondary"):
                subset = [
                    v for v in rows if v["kind"] == kind and v["aperture"] == radius
                ]
                if len(subset) < 4:
                    raise ValueError("Too few sectors")
                tests.append(
                    dict(kind=kind, aperture=radius, **compare(subset, orbit, a / b))
                )
        cases.append(
            dict(
                mode=mode,
                giant=a,
                pair=b,
                inner_axis_solar=inner,
                pericenter_solar=outer * (1 - float(astro["eccentricity"])),
                tests=tests,
            )
        )
    return dict(
        windows=rows,
        models=cases,
        orbits=orbits,
        radius_solar=float(xp["radius_gspphot"]),
        status="Prior report. Physical association unresolved. No external referral.",
    )


def main(parent):
    import lab

    if len(parent) != 64 or any(ch not in "0123456789abcdef" for ch in parent):
        raise ValueError("Invalid evidence digest")
    doc = fb.read(DATA / "lab" / (parent + ".json"))
    sid = doc["target"]
    refs = []
    lab.fetch(refs, CATALOG)
    if refs[-1]["sha256"] != HASH:
        raise ValueError("Revalidate triple catalogue")
    match = lookup(sid)
    if not match or doc["program"] != "Companions":
        raise ValueError("Expected catalogued companion")
    columns = "source_id,solution_type,period,period_error,t_periastron,t_periastron_error,eccentricity,arg_periastron,semi_amplitude_primary,inclination"
    orbits = lab.tap(
        refs,
        lab.GAIA,
        f"SELECT {columns} FROM gaiadr4.nss_two_body_orbit WHERE source_id={int(sid)}",
        columns.replace(",", " "),
    )
    report = dict(
        parent=parent,
        inputs=refs
        + [
            ref
            for ref in doc["inputs"]
            if ref["url"].startswith(companion_field.CUT + "astrocut?")
        ],
        catalogue=match,
        prediction=doc["evidence"]["field_check"]["tess"]["prediction"],
        conventions=dict(
            time="BTJD (TDB), CCD correction replaced by Earth barycentric projection. Two-second uncertainty floor.",
            shift="Seconds relative to the archived primary prediction or secondary at half phase.",
            delay="Pair opposite the SB1 source. Fixed elements, no dynamical perturbations or orbital error propagation.",
            validation="Refit epoch and period on three sectors and predict the fourth. Apertures overlap.",
        ),
        source=sha(HERE / "triples.py"),
        extractor=sha(HERE / "companion_field.py"),
        **analyze(doc, orbits),
    )
    ROOT.mkdir(exist_ok=True)
    key = fb.identity(report)
    write_json(ROOT / (key + ".json"), report)
    atomic_write(ROOT / parent, key.encode())
    print(key)


if __name__ == "__main__":
    main(sys.argv[1])
