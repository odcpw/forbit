"""Exact five-exposure estimator and variance cost. Python standard library."""

from fractions import Fraction as F
import json

fraction = F(832, 10000) / (2 * F(176546, 8640000)) - F(3, 2)


def coefficients(xs):
    n = len(xs)
    h = [fraction if x == -2 else F(0) for x in xs]
    a, b = sum(xs), sum(x * x for x in xs)
    s, r = sum(h), sum(t * x for x, t in zip(xs, h))
    i = (b * s - a * r) / (n * b - a * a)
    j = (n * r - a * s) / (n * b - a * a)
    residual = [t - i - j * x for x, t in zip(xs, h)]
    norm = sum(z * z for z in residual)
    if norm == 0:
        raise ValueError("no independent depth information")
    weights = [z / norm for z in residual]
    if (
        sum(weights) != 0
        or sum(w * x for x, w in zip(xs, weights)) != 0
        or sum(w * t for w, t in zip(weights, h)) != 1
    ):
        raise ValueError("wrong moments")
    return dict(
        weights={str(x): str(w) for x, w in zip(xs, weights)}, energy=str(1 / norm)
    )


def example():
    old = coefficients([-3, -2, 4, 5, 8])
    guarded = coefficients([-3, -2, 4, 5])
    clean = F(guarded["weights"].get("8", "0"))
    return dict(
        full=old,
        clean=guarded,
        old_false_ppm=float(10000 * F(old["weights"]["8"])),
        clean_false_ppm=float(10000 * clean),
        white_noise_variance_ratio=float(F(guarded["energy"]) / F(old["energy"])),
    )


if __name__ == "__main__":
    print(json.dumps(example(), indent=2))
