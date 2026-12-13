"""Independent dense GPU proposals. CPU remeasurement is required for every peak."""

import ctypes as ct
import fcntl
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from common import *
import transit
from types import FunctionType

sys.path.insert(0, str(HERE.parent / "fnp"))
import fnp_python as fnp

# Isolate native reductions from the original engine, including holdout vetting.
namespace = dict(vars(transit), np=fnp)
namespace["mad"] = FunctionType(transit.mad.__code__, namespace)
series = FunctionType(transit.series.__code__, namespace)

COUNT = 400000
PTR = ct.c_void_p
ref = ct.byref


def ok(status):
    if status:
        raise RuntimeError(f"CUDA returned {status}")


@lru_cache(maxsize=2)
def kernel(fixed=False):
    lib = HERE.parent / "cuda/nvidia/cuda_nvrtc/lib/libnvrtc.so.12"
    nv = ct.CDLL(str(lib))
    cu = ct.CDLL("libcuda.so.1")
    prog, ctx, mod, func = PTR(), PTR(), PTR(), PTR()
    ok(cu.cuInit(0))
    ok(cu.cuDevicePrimaryCtxRetain(ref(ctx), 0))
    ok(cu.cuCtxSetCurrent(ctx))
    ok(
        nv.nvrtcCreateProgram(
            ref(prog), (HERE / "fold.cu").read_bytes(), b"fold.cu", 0, None, None
        )
    )
    flags = [b"--gpu-architecture=compute_86"]
    if fixed:
        flags.append(b"-DFIXED_HISTOGRAM")
    opt = (ct.c_char_p * len(flags))(*flags)
    if nv.nvrtcCompileProgram(prog, len(flags), opt):
        log = ct.create_string_buffer(65536)
        nv.nvrtcGetProgramLog(prog, log)
        raise ValueError(log.value.decode())
    size = ct.c_size_t()
    ok(nv.nvrtcGetPTXSize(prog, ref(size)))
    ptx = ct.create_string_buffer(size.value)
    ok(nv.nvrtcGetPTX(prog, ptx))
    ok(nv.nvrtcDestroyProgram(ref(prog)))
    ok(cu.cuModuleLoadData(ref(mod), ptx))
    ok(cu.cuModuleGetFunction(ref(func), mod, b"fold"))
    return cu, func, ctx


def spectrum(train, periods, fixed=False):
    # Serialize CUDA work across screening, validation and offline replays.
    with (DATA / "cuda.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _fold(train, periods, fixed)


def quantize(values):
    # Leave two guard bits even if every cadence lands in the same phase bin.
    largest = float(np.abs(values).max())
    if not np.isfinite(largest) or largest == 0:
        raise ArithmeticError("Degenerate weights")
    scale = (2**60 // len(values)) / largest
    return np.rint(values * scale).astype(np.int64), scale


def _fold(train, p, fixed=False):
    cu, func, ctx = kernel(fixed)
    # A cached module is shared, but CUDA context binding is thread-local.
    ok(cu.cuCtxSetCurrent(ctx))
    t, f, dy = train[:3]
    w = 1 / dy**2
    depth = (1 - f) * w
    factor = 1.0
    if fixed:
        depth, sy = quantize(depth)
        w, sw = quantize(w)
        factor = np.sqrt(sw) / sy
    else:
        depth = depth.astype("f")
        w = w.astype("f")
    scores = np.empty(len(p), dtype=np.float32)
    buffers = []
    try:
        for a in (
            np.ascontiguousarray(t - t[0]),
            depth,
            w,
            p,
            scores,
        ):
            ptr = PTR()
            ok(cu.cuMemAlloc_v2(ref(ptr), ct.c_size_t(a.nbytes)))
            buffers.append(ptr)
            if a is not scores:
                ok(cu.cuMemcpyHtoD_v2(ptr, PTR(a.ctypes.data), ct.c_size_t(a.nbytes)))
        n = ct.c_int(len(t))
        args = (PTR * 6)(*[ct.addressof(x) for x in buffers + [n]])
        start = time.perf_counter()
        ok(cu.cuLaunchKernel(func, len(p), 1, 1, 256, 1, 1, 0, None, args, None))
        ok(
            cu.cuMemcpyDtoH_v2(
                PTR(scores.ctypes.data), buffers[-1], ct.c_size_t(scores.nbytes)
            )
        )
        seconds = time.perf_counter() - start
    finally:
        for buf in buffers:
            try:
                cu.cuMemFree_v2(buf)
            except Exception:
                pass
    if not np.isfinite(scores).all() or scores.max() <= 0:
        raise ArithmeticError("Invalid CUDA spectrum")
    if fixed:
        scores *= factor
    return scores, seconds


def scan(train, lower=0.7, upper=60):
    p = np.geomspace(lower, upper, COUNT)
    scores, seconds = spectrum(train, p)
    peaks = []
    for _ in range(6):
        best = p[np.argmax(scores)]
        peaks.append(float(best))
        scores[abs(p - best) < 0.003 * best] = 0
    return peaks, seconds


# Use only training samples. Locate peaks on a subset of the original grid,
# then revisit full-resolution neighborhoods before the independent CPU fits.
LEGACY_GRID = "cubic-frequency-v2"
GRID_VERSION = "cubic-frequency-v3-fixed"


@lru_cache(maxsize=2)
def lattice(lower, upper):
    return np.geomspace(lower, upper, COUNT)


@lru_cache(maxsize=2)
def coarse_grid(lower, upper):
    # Circular-transit duration scales as P^(1/3). Use a constant step
    # in f^(1/3) (Ofir 2014), rounding to the original dense lattice.
    count = 48000 if lower < 60 else 7200
    freq_root = np.linspace(lower ** (-1 / 3), upper ** (-1 / 3), count)
    idx = np.rint(-np.log(freq_root**3 * lower) / np.log(upper / lower) * (COUNT - 1))
    return idx.astype(np.int64)


def survey(train, lower=0.7, upper=60, *, grid_version=GRID_VERSION):
    if grid_version not in (LEGACY_GRID, GRID_VERSION):
        raise ValueError("Unknown grid")
    fixed = grid_version == GRID_VERSION
    grid = lattice(lower, upper)
    coarse = coarse_grid(lower, upper)
    periods = grid[coarse]
    scores, sec = spectrum(train, periods, fixed)
    # Keep distinct peaks and fill each neighborhood including the grid edges.
    seeds = []
    for _ in range(24):
        j = int(np.argmax(scores))
        seeds.append(coarse[j])
        low, high = np.searchsorted(periods, periods[j] * np.array([0.997, 1.003]))
        scores[low:high] = 0
    half = 50 if lower < 60 else 150
    indices = np.unique(
        np.clip(np.array(seeds)[:, None] + np.arange(-half, half + 1), 0, COUNT - 1)
    )
    fine = grid[indices]
    values, dt = spectrum(train, fine, fixed)
    peaks = []
    for _ in range(6):
        best = float(fine[values.argmax()])
        peaks.append(best)
        values[abs(fine - best) < 0.003 * best] = 0
    return peaks, sec + dt, len(coarse) + len(fine)


@lru_cache(maxsize=1)
def fit_pool():
    return ThreadPoolExecutor(max_workers=3, thread_name_prefix="period-fit")


def refine(data, peaks, extended=False):
    use = data[4] <= transit.PARAMS["last_training_quarter"]
    train = data[:, use]
    late = data[:, ~use]
    bls = BoxLeastSquares(*train[:3])

    # Astropy releases the GIL in the BLS loop. Each fit reads the same
    # training arrays. Ordered map preserves peak order and the original tie break.
    def fit(peak):
        s = bls.power(
            peak * np.linspace(0.99995, 1.00005, 51),
            [0.1, 0.15, 0.2, 0.29, 0.44, 0.6]
            if extended
            else [0.05, 0.08, 0.11, 0.15, 0.21, 0.29],
            oversample=8,
        )
        i = s.power.argmax()
        p, d, e, z = [
            float(x[i]) for x in (s.period, s.duration, s.transit_time, s.depth_snr)
        ]
        return dict(period=p, epoch=e, duration=d, snr=z)

    trials = list(fit_pool().map(fit, peaks))
    best = max(trials, key=lambda x: x["snr"])
    args = [best[k] for k in ("period", "duration", "epoch")]
    return dict(
        best=best,
        refits=trials,
        training=transit.estimate(transit.events(train, *args)),
        holdout=transit.estimate(transit.events(late, *args)),
    )


def load_data(doc):
    path = fb.files(doc["inputs"])["curve"]
    with fits.open(path) as h:
        return series(h[1].data, "observed")


def conditioned(data, primary):
    # Reconstruct the training-only mask from the pinned first-pass parameters.
    p, d, t = primary["period"], primary["hours"] / 24, primary["epoch"]
    outside = abs((data[0] - t + p / 2) % p - p / 2) > min(0.68 * d, 0.12 * p)
    return data[:, outside | (data[4] > transit.PARAMS["last_training_quarter"])]


def check(c, key):
    doc = fb.read(fb.resolve(key))
    data = load_data(doc)
    primary = None
    planets = []
    if "screen" in doc["params"]:
        screen_id = doc["params"]["screen"]
        rec = json.loads(
            c.execute("SELECT doc FROM screens WHERE id=?", (screen_id,)).fetchone()[0]
        )
        if fb.identity(rec) != screen_id:
            raise ValueError("Damaged screen")
        planets = rec["result"].get("planets", [])
        if planets:
            import science

            data, _ = science.subtract(data, planets)
        if rec["result"].get("path") == "Masked":
            primary = rec["result"]["primary"]
            data = conditioned(data, primary)
    peaks, seconds = scan(data[:, data[4] <= transit.PARAMS["last_training_quarter"]])
    result = refine(data, peaks)
    if planets:
        result["planets"] = planets
    if primary is not None:
        result["mask"] = primary
    best = result["best"]
    p = best["period"]
    agrees = abs(p / doc["result"]["period"] - 1) < 0.0005
    # A separate lead needs full vetting and is never promoted to a base discovery.
    lead = (
        not agrees
        and best["snr"] >= 9
        and best["duration"] / p < 0.15
        and all(
            (result[k]["snr"] or 0) > 5 and result[k]["n"] >= 5
            for k in ("training", "holdout")
        )
    )
    if lead:
        import transit as tr

        aliases = tr.nearby(
            fb.files(doc["inputs"]),
            doc["result"]["kic"],
            doc["result"]["ra"],
            doc["result"]["dec"],
            p,
        )
        result["residual_matches"] = aliases
        lead = not any(v["ratio"] for v in aliases)
    if lead:
        import follow

        lead = not follow.shape(c, key, doc, best)["flags"]
    result.update(
        frankennumpy="4cfec83fc9d16876b1cdd1fe4b087472d92de120",
        extension=sha(next((HERE.parent / "fnp/fnp_python").glob("*.so"))),
        agrees=agrees,
        lead=lead,
        trials=COUNT,
        seconds=round(seconds, 5),
        peaks=peaks,
    )
    print(doc["result"]["title"], p, "seconds", seconds, "agrees", agrees, flush=True)
    store(c, key, "gpu", result)
    if lead:
        with c:
            for kind in ("pixel_gpu", "tess_gpu"):
                push(c, "vet", kind + key, 75, dict(id=key, kind=kind))
