"""Event-specific diagnostics for a fixed two-source scene and a pre-specified orbit.

An additional flag requests investigation. Every other outcome leaves the
question open, including missing evidence and inconsistent observations.
"""

from math import pi, sqrt

import numpy as np


def amplitude(primary, companion, days, ecc):
    """Edge-on semiamplitude in km/s, masses in solar units."""
    if not (
        days > 0
        and primary > 0
        and companion >= 0
        and 0 <= ecc < 1
        and np.isfinite([primary, companion, days]).all()
    ):
        raise ValueError("invalid orbit")
    velocity = (2 * pi * 1.3271244e11 / (86400 * days)) ** (1 / 3)
    return velocity * companion / (primary + companion) ** (2 / 3) / sqrt(1 - ecc**2)


def template(t, period, transit, ecc, omega):
    """RV shape for inferior conjunction at transit, omega in radians."""
    if not (
        period > 0 and 0 <= ecc <= 0.8 and np.isfinite([period, transit, omega]).all()
    ):
        raise ValueError("orbit outside scope")
    f = pi / 2 - omega
    at_transit = np.arctan2(sqrt(1 - ecc**2) * np.sin(f), ecc + np.cos(f))
    mean = (at_transit - ecc * np.sin(at_transit)) + 2 * pi * (
        (t - transit) / period % 1
    )
    e = mean.copy()
    for _ in range(16):
        e -= (e - ecc * np.sin(e) - mean) / (1 - ecc * np.cos(e))
    if not np.all(abs(e - ecc * np.sin(e) - mean) < 1e-10):
        raise ValueError("invalid eccentric anomaly")
    nu = np.arctan2(sqrt(1 - ecc**2) * np.sin(e), np.cos(e) - ecc)
    return np.cos(nu + omega) + ecc * np.cos(omega)


def velocity(visits, orbit, min_primary):
    """Require a phase-coherent high amplitude also after dropping any one visit."""
    if visits is None or orbit is None or min_primary is None:
        return "absent"
    obs = np.asarray(visits, dtype=float)
    if (
        obs.ndim != 2
        or obs.shape[1] != 3
        or not np.isfinite(obs).all()
        or np.any(obs[:, 2] <= 0)
    ):
        raise ValueError("require finite days, km/s and positive errors")
    t, v, s = obs.T
    if len(np.unique(t)) != len(t):
        raise ValueError("duplicate observation")
    period, transit, ecc, omega = orbit
    x = template(t, period, transit, ecc, omega)
    threshold = amplitude(min_primary, 0.08, period, ecc)
    if len(t) < 8:
        return "insufficient"
    # Large scatter remains relevant when phase coverage is inadequate.
    centered = (v - np.average(v, weights=1 / s**2)) / s
    variable = centered @ centered > 4 * (len(t) - 1)
    limited = "variable" if variable else "insufficient"
    if np.ptp(t) < period or np.ptp(x) < 1:
        return limited
    strong = True
    for j in range(-1, len(t)):
        use = np.arange(len(t)) != j
        w = 1 / s[use] ** 2
        a = x[use] - np.average(x[use], weights=w)
        b = v[use] - np.average(v[use], weights=w)
        if np.ptp(a) < 1:
            return limited
        info = w @ (a * a)
        k = (w @ (a * b)) / info
        if j == -1 and (
            w @ ((b - k * a) ** 2) > 4 * (len(t) - 2) or k * sqrt(info) < -5
        ):
            return "conflict"
        strong &= k - 5 / sqrt(info) > threshold
    return "large" if strong else ("variable" if variable else "unresolved")


def locate(signal, sigma, primary, neighbour, background):
    """Compare fixed templates with independent Gaussian errors and a free positive scale."""
    d, p, q = (np.asarray(v, dtype=float) for v in (signal, primary, neighbour))
    if (
        d.shape != p.shape
        or d.shape != q.shape
        or (background and (d.ndim != 2 or d.size < 4))
        or (not background and d.shape != (2,))
        or not np.isfinite([d, p, q]).all()
    ):
        raise ValueError("invalid scene")
    if not (0 < sigma < np.inf and min(p.min(), q.min()) >= 0):
        raise ValueError("invalid uncertainty or template")

    def normalize(v):
        return ((v - v.mean()) if background else v).ravel() / sigma

    y = normalize(d)

    def fit(v):
        x = normalize(v)
        if x @ x <= 0:
            raise ValueError("empty template")
        z = max(0.0, (x @ y) / np.linalg.norm(x))
        return z, y @ y - z * z

    z1, a = fit(p)
    z2, b = fit(q)
    if min(a, b) > (4 * (len(y) - 2) if background else 16):
        return "conflict"
    if max(z1, z2) < 5 or abs(a - b) < 25:
        return "unresolved"
    return "target" if a < b else "neighbour"


def inspect(rolls=(), bands=None, visits=None, orbit=None, min_primary=None):
    """Accept independent event images, an optional colour measurement and target velocities.

    The caller must validate the source, propagation, roll identities, time
    system and calibration. Host catalogue flags are deliberately absent.
    """
    if len({name for name, *_ in rolls}) != len(rolls):
        raise ValueError("repeated roll")
    images = [locate(*r[1:], background=True) for r in rolls]
    colour = locate(*bands, background=False) if bands is not None else "absent"
    rv = velocity(visits, orbit, min_primary)
    evidence = set(images + [colour])
    choices = evidence & {"target", "neighbour"}
    if (
        "conflict" in evidence
        or rv == "conflict"
        or len(choices) > 1
        or (rv in ("large", "variable") and "neighbour" in choices)
    ):
        status = "conflict"
    elif images.count("neighbour") >= 2:
        status = "inspect offset"
    elif images.count("target") >= 2 and rv == "large":
        status = "inspect mass"
    else:
        status = "open"
    return {"action": status, "images": images, "colour": colour, "velocity": rv}


def identity(rolls, anchors, plates):
    """Check both templates against independent tangent-plane astrometry in pixel units.

    Anchor = (position_xy, motion_xy_per_year, epoch, pos_err, motion_err, epoch_err).
    Plate = (origin_xy, rotation_radians, epoch, registration_err, epoch_err).
    Errors are independent isotropic standard deviations except shared plate errors.
    """
    if (
        not anchors
        or len(anchors) != 2
        or any(a is None for a in anchors)
        or not plates
    ):
        return "missing"
    if len(rolls) < 2 or len({r[0] for r in rolls}) != len(rolls):
        return "missing"
    ambiguous = False
    for roll, _, _, p, q in rolls:
        if plates.get(roll) is None:
            return "missing"
        origin, angle, t, s_plate, s_t = plates[roll]
        if not np.isfinite([angle, t, s_plate, s_t]).all() or s_plate <= 0 or s_t < 0:
            return "invalid"
        c, s = np.cos(angle), np.sin(angle)
        rotation = np.array([[c, -s], [s, c]])
        centres = []
        for image in (p, q):
            if (
                image.ndim != 2
                or not np.isfinite(image).all()
                or image.min() < 0
                or image.sum() <= 0
            ):
                return "invalid"
            y, x = np.indices(image.shape)
            centres.append(
                np.array([np.average(x, weights=image), np.average(y, weights=image)])
                - (np.array(image.shape[::-1]) - 1) / 2
            )
        for i, (xy, mu, epoch, s_pos, s_mu, s_epoch) in enumerate(anchors):
            if (
                any(np.shape(v) != (2,) for v in (xy, mu, origin))
                or not np.isfinite([xy, mu, origin]).all()
            ):
                return "invalid"
            if (
                not np.isfinite([epoch, s_pos, s_mu, s_epoch]).all()
                or min(s_pos, s_mu, s_epoch) < 0
            ):
                return "invalid"
            dt = t - epoch
            expected = origin + rotation @ (np.asarray(xy) + np.asarray(mu) * dt)
            # Largest variance along any axis. The time-motion product contributes
            # an additional variance even if the measured motion is zero.
            variance = (
                s_plate**2
                + s_pos**2
                + (s_mu * dt) ** 2
                + (s_t**2 + s_epoch**2) * (np.dot(mu, mu) + s_mu**2)
            )
            radius = sqrt(variance)
            if not np.isfinite(radius) or not np.isfinite(expected).all():
                return "invalid"
            if np.linalg.norm(expected - centres[i]) > 3 * radius:
                return "conflict"
            if np.linalg.norm(expected - centres[1 - i]) <= 5 * radius:
                ambiguous = True
    return "ambiguous" if ambiguous else "consistent"


def anchored(rolls, anchors=None, plates=None, **measurements):
    """Abstain before event attribution if either projected source is uncertain."""
    try:
        state = identity(rolls, anchors, plates)
    except (TypeError, ValueError, AttributeError, ArithmeticError):
        # A partial plate solution or missing astrometric field cannot be used.
        state = "invalid"
    if state != "consistent":
        return {"action": "abstain", "identity": state}
    return dict(identity=state, **inspect(rolls, **measurements))
