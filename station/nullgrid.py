"""Two-stream, on-device period sweeps. No access to discovery or contact state."""

import fcntl
import time
from contextlib import contextmanager
from functools import lru_cache

import gpu
import numpy as np
import transit
from common import DATA, HERE

RANGES = ((0.7, 60), (60, 300))
FAMILIES = ("shift", "block")
CHUNK = 4096


class InsufficientCoverage(ValueError):
    pass


@contextmanager
def opportunity(streams):
    """Only one bounded pair of tiles may get in front of a survey request."""
    with (DATA / "cuda.lock").open("a") as lock:
        while True:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                time.sleep(0.025)
        try:
            yield
        finally:
            for stream in streams:
                stream.synchronize()
    time.sleep(0.001)


@lru_cache
def kernels():
    import cupy as cp

    module = cp.RawModule(
        code=(HERE / "fold.cu").read_text() + "\n" + (HERE / "nullgrid.cu").read_text(),
        options=("-DFIXED_HISTOGRAM",),
    )
    return tuple(
        module.get_function(name) for name in ("donors", "fold", "refine_grid")
    )


@lru_cache
def grids():
    import cupy as cp

    out = []
    for lo, hi in RANGES:
        lattice = gpu.lattice(lo, hi)
        ix = gpu.coarse_grid(lo, hi)
        out.append(
            (
                cp.asarray(lattice),
                cp.asarray(ix, dtype=cp.int32),
                cp.asarray(lattice[ix]),
                50 if lo < 60 else 150,
            )
        )
    return out


class Sweep:
    def __init__(self, a):
        import cupy as cp

        self.a = a
        self.donors, self.fold, self.refine = kernels()
        self.grids = grids()
        self.streams = [cp.cuda.Stream(non_blocking=True) for _ in FAMILIES]
        t, f, e, _, quarter = a
        self.n = n = int((quarter <= transit.PARAMS["last_training_quarter"]).sum())
        if (
            min(n, len(t) - n) < 800
            or np.ptp(t[:n]) < 180
            or np.ptp(t[n:]) < 60
            or (np.diff(quarter) < 0).any()
            or not np.isfinite(a[[0, 1, 2, 4]]).all()
            or (e <= 0).any()
        ):
            raise InsufficientCoverage("Insufficient two-range coverage")
        _, start, group, length = np.unique(
            quarter, return_index=True, return_inverse=True, return_counts=True
        )
        self.bounds = cp.asarray(
            np.column_stack((start[group], length[group])), dtype=cp.int32
        )
        self.z = cp.asarray((1 - f) / e)
        self.error = cp.ascontiguousarray(cp.asarray(e))
        self.t = cp.asarray(t[:n] - t[0])
        weights = 1 / e[:n] ** 2
        w, self.sw = gpu.quantize(weights)
        self.w, self.weight = cp.asarray(w), cp.asarray(weights)
        self.samples = cp.empty((2, len(t)), dtype=cp.int32)
        self.flux = cp.empty((2, len(t)), dtype=cp.float64)
        self.depth = cp.empty((2, n), dtype=cp.int64)
        self.factor = cp.empty((2, 1), dtype=cp.float64)
        self.results = cp.empty((2, 2), dtype=cp.float32)
        self.power = cp.empty((2, 48000), dtype=cp.float32)
        self.fine = cp.empty((2, 24 * 301), dtype=cp.float64)
        cp.cuda.get_current_stream().synchronize()

    def generate(self, seeds):
        import cupy as cp

        n = self.n
        with opportunity(self.streams):
            for i, stream in enumerate(self.streams):
                with stream:
                    self.donors(
                        ((len(self.z) + 255) // 256,),
                        (256,),
                        (
                            self.bounds,
                            np.int32(len(self.z)),
                            np.uint32(seeds[i]),
                            np.int32(i),
                            self.samples[i],
                        ),
                    )
                    self.flux[i] = 1 - self.z[self.samples[i]] * self.error
                    y = (1 - self.flux[i, :n]) * self.weight
                    sy = (2**60 // n) / cp.max(cp.abs(y))
                    self.depth[i] = cp.rint(y * sy).astype(cp.int64)
                    self.factor[i] = np.sqrt(self.sw) / sy

    def tiles(self, size, periods=None):
        for offset in range(0, size, CHUNK):
            with opportunity(self.streams):
                for i, stream in enumerate(self.streams):
                    p = self.fine[i] if periods is None else periods
                    self.fold(
                        (min(CHUNK, size - offset),),
                        (256,),
                        (
                            self.t,
                            self.depth[i],
                            self.w,
                            p[offset:],
                            self.power[i, offset:],
                            np.int32(self.n),
                        ),
                        stream=stream,
                    )

    def run(self, seeds):
        import cupy as cp

        self.generate(seeds)
        for col, (grid, ix, periods, half) in enumerate(self.grids):
            self.tiles(len(ix), periods)
            with opportunity(self.streams):
                for i, stream in enumerate(self.streams):
                    self.refine(
                        (1,),
                        (256,),
                        (
                            self.power[i],
                            periods,
                            ix,
                            grid,
                            np.int32(len(grid)),
                            np.int32(len(ix)),
                            np.int32(half),
                            self.factor[i],
                            self.fine[i],
                        ),
                        stream=stream,
                    )
            count = 24 * (2 * half + 1)
            self.tiles(count)
            with opportunity(self.streams):
                for i, stream in enumerate(self.streams):
                    with stream:
                        self.results[i, col] = (
                            cp.max(self.power[i, :count]) * self.factor[i, 0]
                        )
        result = self.results.get()
        if not np.isfinite(result).all() or np.any(result <= 0):
            raise ArithmeticError("Invalid search maximum")
        return result

    def realization(self, i):
        a = self.a.copy()
        a[1] = self.flux[i].get()
        a[3] = self.a[3, self.samples[i].get()]
        return a
