"""Short topocentric trajectory ensemble for three dates, all coordinates ICRS."""

import numpy as np
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u

iers.conf.auto_download = False
D = 180 / np.pi * 3600
MU = 0.01720209895**2  # AU^3/day^2
lon = np.deg2rad(243.14022)
xyz = 6378.137 * np.array([0.836322 * np.cos(lon), 0.836322 * np.sin(lon), 0.546875])
ztf = EarthLocation.from_geocentric(*xyz, unit=u.km)


def site(jd):
    t = Time(jd, format="jd", scale="utc")
    earth = get_body_barycentric("earth", t).xyz.to_value(u.au)
    sun = get_body_barycentric("sun", t).xyz.to_value(u.au)
    topo = ztf.get_gcrs_posvel(t)[0].xyz.to_value(u.au)
    return (earth - sun + topo).T


def basis(ra, dec):
    a, d = np.deg2rad([ra, dec])
    return np.array(
        [
            [np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)],
            [-np.sin(a), np.cos(a), 0.0],
            [-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)],
        ]
    )


def angles(v):
    a = np.arctan2(v[..., 1], v[..., 0])
    d = np.arctan2(v[..., 2], np.hypot(v[..., 0], v[..., 1]))
    return np.stack([np.rad2deg(a) % 360, np.rad2deg(d)], axis=-1)


def tangent(xy, center):
    return (np.asarray(xy) - center) * [3600 * np.cos(np.deg2rad(center[1])), 3600]
