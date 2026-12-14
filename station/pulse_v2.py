"""Research only. Causal selection on early quarters and one frozen prediction per arm."""

import math
from functools import lru_cache
import numpy as np
from scipy.ndimage import median_filter, maximum_filter1d
from astropy.timeseries import BoxLeastSquares
import pulse_bank as bank

STEP = 0.0204336
WIDTHS = (0.065, 0.10, 0.16, 0.25, 0.4, 0.6, 1.2, 2.4)
SHAPES = ("box", "gaussian", "flare")
BANK = [(w, s) for w in WIDTHS for s in SHAPES]


def series(d):
    # Both arms see the same samples. Missing aperture data cannot be interpreted as a veto.
    mask = np.isfinite(d["SAP_FLUX"]) & (d["SAP_FLUX"] > 0)
    a = bank.series(d[mask])
    if not a.size:
        return a
    for q in np.unique(a[4]):
        sel = a[4] == q
        a[3, sel] = a[3, sel] / np.median(a[3, sel]) - 1
    return a


def coverage(a):
    early = a[4] <= bank.SPLIT
    return all(
        i.sum() >= 800 and len(np.unique(a[4, i])) >= 2 and np.ptp(a[0, i]) >= minimum
        for i, minimum in ((early, 180), (~early, 60))
    )


@lru_cache(maxsize=4)
def templates(n):
    # Zero-padded *linear* correlation. Positive templates have compensating sidebands.
    kernels = []
    dt = np.arange(-360, 361) * STEP
    for w, shape in BANK:
        x = dt / w
        if shape == "flare":
            h = np.exp(np.minimum(10 * x, -1.8 * x))
        elif shape == "gaussian":
            h = np.exp(-4 * np.log(2) * x * x)
        else:
            h = np.clip(0.5 + (0.5 - abs(x)) * w / STEP, 0, 1)
        h[abs(x) > 2.5] = 0
        side = (abs(x) > 1.25) & (abs(x) < 2.5)
        h[side] -= h.sum() / side.sum()
        h /= np.linalg.norm(h)
        kernels.append(h[::-1])
    return np.asarray(kernels, dtype=np.float32)


def correlation(values, valid, xp):
    # Refuse events with missing core/sideband information. We normalize each
    # scale empirically by quarter to account for correlated residuals.
    n = len(values)
    size = 1 << (n + 720 - 1).bit_length()
    k = xp.asarray(templates(size))
    f = xp.fft.rfft(xp.asarray(np.stack((values, valid)), dtype=xp.float32), size)
    out = []
    for start in range(0, len(BANK), 6):
        h = k[start : start + 6]
        spec = xp.fft.rfft(xp.stack((h, h * h)), size, axis=-1)
        score, norm = xp.fft.irfft(spec * f[:, None, :], size, axis=-1)[
            :, :, 360 : 360 + n
        ]
        out.append(
            xp.where(norm > 0.82, score / xp.sqrt(xp.maximum(norm, 0.01)), xp.nan)
        )
    return xp.concatenate(out)


def scores(a, device=True):
    t, y, e, _, q = a
    b = np.rint((t - t[0]) / STEP).astype(int)
    n = b[-1] + 1
    if n > 110000 or n < 100:
        raise ValueError("unsupported cadence range")
    x = np.zeros(n, np.float32)
    ok = np.zeros(n, np.float32)
    # Subtract a slowly varying trend separately in each quarter, never across
    # wide gaps. Time bins are for proposal only. Refinement uses exact BKJD.
    for idx in np.split(
        np.arange(len(t)), np.where((np.diff(t) > 0.5) | (np.diff(q) != 0))[0] + 1
    ):
        if len(idx) < 40:
            continue
        bins = np.arange(0, len(idx), 96)
        med = np.array([np.median(y[idx[i : i + 96]]) for i in bins])
        trend = np.interp(
            np.arange(len(idx)), bins + 47.5, median_filter(med, size=5, mode="nearest")
        )
        x[b[idx]] = np.clip((y[idx] - trend) / e[idx], -20, 30)
        ok[b[idx]] = 1
    if device:
        import cupy as cp
        from nullgrid import opportunity

        with opportunity([cp.cuda.get_current_stream()]):
            z = cp.asnumpy(correlation(x, ok, cp))
    else:
        z = correlation(x, ok, np)
    z[:, ok == 0] = np.nan
    # Prevent wide templates straddling quarter boundaries.
    for quarter in np.unique(q):
        j = b[q == quarter]
        lo, hi = j[0], j[-1]
        for m, (width, _) in enumerate(BANK):
            edge = int(np.ceil(2.5 * width / STEP))
            z[m, lo : min(hi + 1, lo + edge)] = np.nan
            z[m, max(lo, hi - edge + 1) : hi + 1] = np.nan
        chunk = z[:, lo : hi + 1]
        # Subsample the noise estimate on a fixed grid, independent of scores.
        for m, u in enumerate(chunk):
            v = u[::5]
            v = v[np.isfinite(v)]
            if len(v) < 16:
                u[:] = np.nan
                continue
            u -= np.median(v)
            u /= max(0.8, 1.4826 * np.median(np.abs(v - np.median(v))))
    return z


def transients(a, z):
    """Both signs and multiple widths, with an independent-aperture direction check."""
    out = []
    for sign in (-1, 1):
        if not np.isfinite(z).any():
            break
        m, j = np.unravel_index(np.nanargmax(sign * z), z.shape)
        w, shape = BANK[m]
        time = a[0, 0] + STEP * j
        x = np.abs(a[0] - time) / w
        inner, outer = x < 0.5, (x > 1.25) & (x < 2.5)
        if inner.sum() < 2 or outer.sum() < 3:
            continue
        diff = np.median(a[3, inner]) - np.median(a[3, outer])
        out.append(
            dict(
                day=float(time),
                width=w,
                shape=shape,
                contrast=float(z[m, j]),
                sap=bool(sign * diff > 0),
            )
        )
    return out


# Each pair of strong individual events gives several possible cycle counts.
# At each period score all observable predicted events, including missing pulses
# on good cadences, then remove the strongest contribution.
FOLD = r"""
extern "C" __global__ void comb(const float *z,const float *p,const int *first,
    const int *shape,const int n,const int size,float *out){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=size)return;
    float period=p[i],anchor=first[i],s=0,hi=-1e20f;
    int k=0;
    for(int c=-(int)(anchor/period);;c++){
        int j=__float2int_rn(anchor+c*period);
        if(j>=n)break;
        if(j<0)continue;
        float v=z[shape[i]*n+j];
        if(!isfinite(v))continue;
        k++;s+=v;hi=fmaxf(hi,v);
    }
    out[i]=k>=3?(s-hi)/sqrtf(k-1.f):-1e10f;
}"""


def seeds(a, z, device=True):
    trial = []
    for m, (w, s) in enumerate(BANK):
        if s == "flare" or w > 0.6:
            continue
        v = np.nan_to_num(z[m], nan=-1e4)
        peak = (v == maximum_filter1d(v, 2 * int(w / STEP) + 1)) & (v >= 2.5)
        loc = np.flatnonzero(peak)
        loc = np.sort(loc[np.argsort(v[loc])[-7:]])
        for j, y in enumerate(loc):
            for x in loc[:j]:
                gap = (y - x) * STEP
                d = np.arange(
                    max(1, math.ceil(gap / 300)), int(gap / max(0.7, w / 0.09)) + 1
                )
                if len(d):
                    trial.append(
                        np.column_stack(
                            ((y - x) / d, np.full(len(d), x), np.full(len(d), m))
                        )
                    )
    if not trial:
        return []
    p, x, m = np.vstack(trial).T
    if device:
        import cupy as cp
        from nullgrid import opportunity

        with opportunity([cp.cuda.get_current_stream()]):
            val = cp.empty(len(p), cp.float32)
            cp.RawKernel(FOLD, "comb")(
                ((len(p) + 127) // 128,),
                (128,),
                (
                    cp.asarray(z, dtype=cp.float32, order="C"),
                    cp.asarray(p, dtype=cp.float32),
                    cp.asarray(x, dtype=cp.int32),
                    cp.asarray(m, dtype=cp.int32),
                    np.int32(z.shape[1]),
                    np.int32(len(p)),
                    val,
                ),
            )
            value = cp.asnumpy(val)
    else:
        value = []
        for per, k, idx in zip(p, x, m, strict=True):
            ids = np.rint(
                k + per * np.arange(-int(k / per), int((z.shape[1] - k) / per) + 1)
            ).astype(int)
            a0 = z[int(idx), ids[(ids >= 0) & (ids < z.shape[1])]]
            v = a0[np.isfinite(a0)]
            value.append(
                (v.sum() - v.max()) / np.sqrt(len(v) - 1) if len(v) >= 3 else -1e10
            )
        value = np.asarray(value)
    ret = []
    for i in np.argsort(-value):
        if value[i] < 3 or len(ret) >= 6:
            break
        per = p[i] * STEP
        if any(abs(per / r[0] - 1) < 0.0005 for r in ret):
            continue
        ret.append((float(per), float(a[0, 0] + x[i] * STEP), *BANK[int(m[i])]))
    return ret


def box_proposals(train):
    import gpu

    inv = train.copy()
    inv[1] = 1 - train[1]
    bls = BoxLeastSquares(*inv[:3])
    ret = []
    for lo, hi in bank.BANDS:
        peaks, _, _ = gpu.survey(inv, lo, hi)
        # Apply admissible duration constraints BEFORE maximizing, including at P=.7.
        for p in peaks:
            widths = [
                w
                for w in (0.06, 0.08, 0.11, 0.15, 0.21, 0.29, 0.4, 0.5, 0.6)
                if w < 0.09 * p * 0.999
            ]
            if not widths:
                continue
            grid = np.clip(p * np.linspace(0.99980, 1.00020, 61), lo, hi)
            f = bls.power(grid, widths, oversample=8)
            i = int(np.argmax(f.power))
            if f.depth_snr[i] >= 6:
                ret.append(
                    (
                        float(f.period[i]),
                        float(f.transit_time[i]),
                        float(f.duration[i]),
                        "box",
                    )
                )
    return ret


def evaluate(train, proposals, aliases=False):
    best = None
    count = 0
    ratios = (
        (1, 0.5, 2, 1 / 3, 3, 0.25, 4, 0.2, 1 / 6, 1 / 7, 0.125, 2 / 3, 1.5)
        if aliases
        else (1,)
    )
    for p, t, w, s in proposals:
        for r in ratios:
            period = p * r
            if not 0.7 <= period <= 300 or w / period > 0.09:
                continue
            # For longer alternatives do not assume the original epoch was on the right cycle.
            for j in range(math.ceil(r)):
                epoch = t + j * p
                stats = bank.events(train, period, epoch, w, s)
                count += 1
                if stats and stats["snr"] >= 10 and bank.supported(stats, True):
                    if not best or stats["trimmed"] > best["early"]["trimmed"]:
                        best = dict(
                            period=period,
                            epoch=epoch,
                            width=w,
                            shape=s,
                            early=stats,
                            ratio=r,
                        )
    return best, count


def compare(a):
    if not coverage(a):
        return dict(skip="coverage")
    train = a[:, a[4] <= bank.SPLIT]
    z = scores(train)
    matched = seeds(train, z)
    boxes = box_proposals(train)
    # Freeze the single winner in each arm before examining any later cadence.
    original = evaluate(train, boxes)
    candidate = evaluate(train, boxes + matched, True)
    result = dict(box_seeds=len(boxes), matched_seeds=len(matched))
    late = a[:, a[4] > bank.SPLIT]
    for method, (winner, n) in [("baseline", original), ("candidate", candidate)]:
        stage = "no supported training peak"
        passed = False
        if winner:
            follow = bank.events(
                late,
                winner["period"],
                winner["epoch"],
                winner["width"],
                winner["shape"],
            )
            passed = bank.supported(follow, False) and abs(
                follow["amplitude"] - winner["early"]["amplitude"]
            ) <= 4 * np.hypot(follow["error"], winner["early"]["error"])
            stage = "passed" if passed else "late veto"
        result[method] = dict(stage=stage, tested=n, passed=bool(passed), peak=winner)
    return result
