"""Two methods get the same single time series of images and no access to the answers."""

import io
from contextlib import redirect_stdout
from concurrent.futures import ProcessPoolExecutor
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "where24"))
from capture import sha, encode, save, read, require
from localize import amplitudes, clocks

ARMS = ("forbit", "tess_localize")


def forbit(d, prf):
    # Both positions and all six templates use the identical locked cadence mask.
    rate = float(d["rate"])
    freqs = clocks(dict(field="25", frequency=rate * (1 - 1.550519768e-8)))
    coefs = amplitudes(d["t"], d["cube"].astype(float), d["xy"], [rate] + freqs[2:])
    power = np.sum(coefs**2, axis=-1)
    target = power[0]
    choice = int(np.argmax(target[1]))
    controls = power[1:].max(axis=(0, 2))
    gaps = target[:, choice] - target[:, 1 - choice]
    require((controls > 0).all() and np.isfinite(power).all(), "flat data")
    valid = bool((gaps > 0).all() and (target[:, choice] > controls).all())
    return dict(
        choice=choice,
        score=float(min(gaps / controls)) if valid else None,
        powers=target.tolist(),
        controls=controls.tolist(),
    )


def packet(d):
    import lightkurve as lk

    sector, cam, ccd, col, row = map(int, d["header"])
    f = lk.targetpixelfile.TargetPixelFileFactory(len(d["t"]), 9, 9)
    f.time = d["t"]
    f.flux[:] = d["cube"]
    f.flux_err[:] = d["error"]
    attrs = dict(
        TELESCOP="TESS", CAMERA=cam, CCD=ccd, SECTOR=sector, OBJECT="anonymous", TICID=1
    )
    h = f._hdulist(attrs, ext_info={})
    h[1].header.update({"1CRV5P": col, "2CRV5P": row, "BJDREFI": 2457000})
    # Dummy tangent plane for Lightkurve. The catalogue positions are provided
    # directly in zero-based pixels and no Gaia query or sky transform is used.
    h[2].header.update(
        dict(
            CTYPE1="RA---TAN",
            CTYPE2="DEC--TAN",
            CUNIT1="deg",
            CUNIT2="deg",
            CDELT1=-0.0058,
            CDELT2=0.0058,
            CRPIX1=5.0,
            CRPIX2=5.0,
            CRVAL1=12.0,
            CRVAL2=-10.0,
            PC1_1=1.0,
            PC1_2=0.0,
            PC2_1=0.0,
            PC2_2=1.0,
        )
    )
    tpf = lk.TessTargetPixelFile(h, quality_bitmask="none")
    require(
        (tpf.sector, tpf.camera, tpf.ccd, tpf.column, tpf.row)
        == (sector, cam, ccd, col, row),
        "TPF geometry",
    )
    require(
        np.array_equal(tpf.flux.value, d["cube"])
        and np.array_equal(tpf.flux_err.value, d["error"])
        and np.allclose(tpf.time.value, d["t"], rtol=0, atol=1e-9),
        "TPF changes input",
    )
    return tpf


def likelihood(fit, xy):
    """TESS_Localize 0.7.6's two-source catalogue calculation, evaluated offline."""
    model = fit.error_model

    def density(points):
        # Native mixture components, summed in log space without spawning a nested pool.
        return logsumexp([model.logL_k(k, points) for k in range(model.K)], axis=0)

    ll = density(xy)
    rel = np.exp(ll - logsumexp(ll))
    width = np.sqrt(model.covar.diagonal(axis1=1, axis2=2)).mean()
    step = width / 10
    x = np.arange(-10 * width, 10 * width + step, step)
    grid = np.stack(np.meshgrid(x, x), axis=-1).reshape(-1, 2)
    values = np.sort(density(grid + np.array(fit.location)))[::-1]
    tail = 1 - np.cumsum(np.exp(values) * step**2)
    absolute = np.interp(ll, values[::-1], tail[::-1], left=0.0, right=1.0).clip(0, 1)
    return rel, absolute


def reference(d, prf):
    import astropy.units as u
    from TESS_Localize import Localize

    xy = d["xy"]
    y, x = np.indices((9, 9))
    aperture = np.any([(x - a) ** 2 + (y - b) ** 2 <= 2.25 for a, b in xy], axis=0)
    np.random.seed(25)
    fit = Localize(
        packet(d),
        frequencies=float(d["rate"]) * np.arange(1, 5),
        frequnit=u.day**-1,
        method="PRF",
        localdatadir=str(prf),
        gaia=False,
        principal_components="auto",
        aperture=aperture,
    )
    require(fit.result.success, "solver failed")
    heights = [fit.result.params[f"height{i}"] for i in range(4)]
    sig = max(
        [h.value / h.stderr for h in heights if h.stderr and h.stderr > 0], default=0.0
    )
    rel, absolute = likelihood(fit, xy)
    choice = int(np.argmax(rel))
    compatible = float(absolute[choice])
    valid = sig > 5 and compatible > 0 and rel[choice] > 0.5
    return dict(
        choice=choice,
        score=compatible * float(2 * rel[choice] - 1) if valid else None,
        significance=float(sig),
        relative=rel.tolist(),
        compatibility=absolute.tolist(),
        location=np.array(fit.location).tolist(),
        pca=int(fit.principal_components),
    )


def run(job):
    root, token, info = job
    record = dict(state=info["state"])
    if record["state"] != "ok":
        return token, record
    b = (root / "blind" / (token + ".npz")).read_bytes()
    require(sha(b) == info["sha256"], "blind cube changed")
    with np.load(io.BytesIO(b), allow_pickle=False) as src:
        data = {k: src[k] for k in src.files}
    for arm, fn in zip(ARMS, (forbit, reference), strict=True):
        with warnings.catch_warnings(), redirect_stdout(io.StringIO()):
            warnings.simplefilter("ignore")
            try:
                result = fn(data, root / "prf")
                encode(result)
            except Exception as e:
                # Count failures as abstentions and disclose them. No substitution.
                result = dict(choice=None, score=None, failure=type(e).__name__)
        record[arm] = result
    return token, record


def predict(root, workers):
    inputs = read(root / "blind/inputs.json")
    require(len(inputs) == 1024, "case count")
    results = root / "scores"
    results.mkdir(exist_ok=True)
    require(not (root / "predictions.json").exists(), "already scored")
    tasks = [
        (root, k, v) for k, v in sorted(inputs.items()) if not (results / k).exists()
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (token, result) in enumerate(pool.map(run, tasks), 1):
            save(results / token, result)
            if i % 64 == 0:
                print("processed", i, flush=True)
    records = {k: read(results / k) for k in sorted(inputs)}
    sealed = dict(
        inputs=sha(encode(inputs)),
        coverage=sha((HERE / "coverage.json").read_bytes()),
        records=records,
    )
    save(root / "predictions.json", sealed)
    print(sha(encode(sealed)), flush=True)


if __name__ == "__main__":
    predict(Path(sys.argv[1]), int(sys.argv[2]))
