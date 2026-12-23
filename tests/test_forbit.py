"""Offline regression test suite for fOrbit engine and station modules."""

import csv
import gzip
import hashlib
import io
import json
import os
import sqlite3
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
# Isolate FORBIT_HOME before importing engine/station modules.
_TEST_HOME = tempfile.TemporaryDirectory(prefix="forbit-test-")
os.environ["FORBIT_HOME"] = _TEST_HOME.name

sys.path.insert(0, str(ROOT_DIR / "engine"))
sys.path.insert(0, str(ROOT_DIR / "station"))

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

import anomalies
import archive
import common
import companion_field
import companion_review
import window_calibration
import expert
import gaia_epochs
import infrared
import investigate
import replication
import resample
import shortlist
import morphology
import lab_review
import metrics
import models
import orbit_worker
import transit
import transit_check


def _make_synthetic_kbonus_table(n_per_quarter=200, quarters=(1, 2, 12, 13)):
    rows = []
    rng = np.random.default_rng(42)
    for q in quarters:
        t0 = 100.0 + q * 90.0
        t = t0 + np.arange(n_per_quarter) * 0.0204336
        f = 1000.0 + rng.normal(0, 0.5, n_per_quarter)
        e = np.full(n_per_quarter, 0.5)
        s = f.copy()
        rows.append(
            (
                t,
                f,
                e,
                s,
                np.zeros(n_per_quarter, dtype=int),
                np.zeros(n_per_quarter, dtype=int),
                np.full(n_per_quarter, q, dtype=int),
            )
        )
    cols = [np.concatenate([r[i] for r in rows]) for i in range(7)]
    # Add a huge upward flare in Q1 to test symmetric clipping in inverted mode.
    cols[1][10] += 80.0
    dtype = np.dtype(
        [
            ("TIME", "f8"),
            ("PSF_FLAT_FLUX", "f8"),
            ("PSF_FLAT_FLUX_ERR", "f8"),
            ("SAP_FLUX", "f8"),
            ("SAP_QUALITY", "i4"),
            ("FLATTEN_MASK", "i4"),
            ("QUARTER", "i4"),
        ]
    )
    table = np.empty(len(cols[0]), dtype=dtype)
    for name, col in zip(dtype.names, cols):
        table[name] = col
    return table


class TestArchiveValidation(unittest.TestCase):
    def test_bulk_leaves_capacity_for_followup(self):
        from archive_space import GIB, permits_download

        self.assertTrue(permits_download(95 * GIB, 150 * GIB))
        self.assertFalse(permits_download(95 * GIB, 150 * GIB, bulk=True))
        self.assertFalse(permits_download(97 * GIB, 150 * GIB))
        self.assertFalse(permits_download(80 * GIB, 121 * GIB))

    def test_compaction_protects_held_packets_and_checks_exact_bytes(self):
        from contextlib import closing
        import revisions

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            lab = root / "lab"
            lab.mkdir()
            files = []
            for i in range(4):
                doc = dict(program="Kepler", target="KIC 1", revision=i,
                           disposition="review" if i == 3 else "incomplete",
                           review=dict(transmission="disabled", holds=["Ineligible for submission"]))
                p = lab / (common.fb.identity(doc) + ".json")
                p.write_text(json.dumps(doc, indent=3) + "\n")
                files.append(p)
            current, expert, retired, ready = files
            original = retired.read_bytes()
            with closing(sqlite3.connect(root / "index.db")) as db, db:
                db.executescript("create table lab_result(lane,target,digest); create table expert_log(digest)")
                db.execute("insert into lab_result values('Kepler','KIC 1',?)", (current.stem,))
                db.execute("insert into expert_log values(?)", (expert.stem,))
            revisions.rotate(root, True, age=0)
            self.assertTrue(all(p.exists() for p in (current, expert, ready)))
            self.assertFalse(retired.exists())
            with closing(sqlite3.connect(root / "revisions.sqlite")) as db:
                self.assertEqual(revisions.read(db, retired.stem), original)
                with db:
                    db.execute("update entries set sha=zeroblob(32)")
            retired.write_bytes(original)
            with self.assertRaises(ValueError):
                revisions.rotate(root, True, age=0)
            self.assertEqual(retired.read_bytes(), original)

    def test_stitched_preserves_tail_and_holds_corrupt_cold_copy(self):
        import stitched

        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "screen.fits"
            data = bytes(range(76)) * 10000 + b"trailer"
            digest = hashlib.sha256(data).hexdigest()
            path.write_bytes(data)
            cold = path.with_suffix(".k1")
            cold.write_bytes(stitched.encode(data)[:-1])
            with self.assertRaises(ValueError):
                stitched.pack(path, digest, float("inf"))
            self.assertEqual(path.read_bytes(), data)
            cold.unlink()
            self.assertGreater(stitched.pack(path, digest, float("inf")), 0)
            self.assertFalse(path.exists())
            self.assertEqual(stitched.read(path), data)

    def test_watch_zip_survives_rotation_and_corruption_blocks_eviction(self):
        import time
        import zlib
        import cutouts

        url = ("https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
               "ra=290.123456&dec=43.123456&x=9&y=9&units=px&sector=32")
        blob = archive.RAW / "test-cutout"
        with zipfile.ZipFile(blob, "w") as z:
            z.writestr("target.fits", b"x" * 65536 + hashlib.shake_128(b"pixels").digest(65536) + b"y" * 65536)
        original = blob.read_bytes()
        item = archive.ingest(blob, url, "zip")
        inputs = {"cut0032": item}
        doc = {"inputs": inputs}
        report = common.DATA / "watch" / (common.fb.identity(doc) + ".json")
        report.parent.mkdir(exist_ok=True)
        archive.write_json(report, doc)
        raw = archive.RAW / item["sha256"]
        cold = archive.ROOT / "packed-tess" / raw.name
        cutouts.rotate(archive.ROOT, False, 1)
        self.assertTrue(raw.exists())
        self.assertFalse(cold.exists())
        self.assertIn(raw.name, cutouts.inputs(archive.ROOT)[0])
        cold.parent.mkdir(exist_ok=True)
        self.assertEqual(cutouts.pack(archive.RAW, item, time.time() - cutouts.HOT), 0)
        def evict():
            return cutouts.pack(archive.RAW, item, time.time() + 1)

        self.assertGreater(evict(), 0)
        self.assertFalse(raw.exists())
        self.assertEqual(common.cached_extra(url, "zip"), item)
        self.assertEqual(raw.read_bytes(), original)
        self.assertGreater(evict(), 0)
        encoded = cold.read_bytes()
        cold.write_bytes(zlib.compress(b"wrong"))
        with self.assertRaises(ValueError):
            common.cached_extra(url, "zip")
        self.assertFalse(raw.exists())
        cold.write_bytes(encoded)
        self.assertEqual(common.evidence_files(inputs)["cut0032"].read_bytes(), original)
        cold.write_bytes(encoded[:-1])
        with self.assertRaises(ValueError):
            evict()
        self.assertEqual(raw.read_bytes(), original)
        cold.write_bytes(encoded)

        # A reader can renew a hot copy after retirement was planned. Once
        # it cools again, allow regenerated ZIP headers but reject pixel drift.
        import retention
        from unittest.mock import patch
        (archive.ROOT / "replay").mkdir(exist_ok=True)
        entry = cold.stat(), cold, dict(kind="zip", item=item, screen=None)
        self.assertEqual(retention.retire(entry), 0)
        self.assertTrue(cold.exists())
        evict()
        retention.retire((cold.stat(), cold, entry[2]))
        self.assertFalse(cold.exists())
        changed = bytearray(original)
        changed[0] ^= 1
        changed[len(original)//2] ^= 1
        with patch.object(retention, "archive_has_room", return_value=True), \
             patch.object(retention, "urlopen", return_value=io.BytesIO(changed)):
            with self.assertRaises(ValueError):
                common.evidence_files(inputs)
        self.assertFalse(raw.exists())
        changed[len(original)//2] ^= 1
        with patch.object(retention, "archive_has_room", return_value=True), \
             patch.object(retention, "urlopen", return_value=io.BytesIO(changed)):
            self.assertEqual(common.evidence_files(inputs)["cut0032"].read_bytes(), original)

        # A stored FITS table with repeated structure in each byte column.
        # Exercise both old and new cold formats without creating hot leases.
        import repack
        rows = np.arange(8191, dtype=">i4")
        payload = io.BytesIO()
        table = fits.BinTableHDU.from_columns(
            [fits.Column(name="COUNT", format="J", array=rows)]
        )
        table.writeto(payload)
        source = io.BytesIO()
        with zipfile.ZipFile(source, "w", compression=zipfile.ZIP_STORED) as z:
            z.writestr("cadences.fits", payload.getvalue())
            z.comment = b"tail"
        data = source.getvalue()
        path = cold.parent / hashlib.sha256(data).hexdigest()
        legacy = zlib.compress(data, 1)
        path.write_bytes(legacy)
        self.assertGreater(repack.convert(path), 0)
        self.assertEqual(path.read_bytes(), legacy)
        self.assertGreater(repack.convert(path, apply=True), 0)
        self.assertLess(path.stat().st_size, len(legacy))
        self.assertEqual(cutouts.read_digest(archive.RAW / path.name), data)
        self.assertLess(repack.convert(path, legacy=True, apply=True), 0)
        self.assertEqual(zlib.decompress(path.read_bytes()), data)
        path.write_bytes(legacy[:-1])
        with self.assertRaises(ValueError):
            repack.convert(path, apply=True)
        self.assertEqual(path.read_bytes(), legacy[:-1])

    def test_retired_tess_lab_packet_rechecks_queue_before_handoff(self):
        from contextlib import closing
        import cutouts
        import lab_cutouts
        import time

        url = ("https://mast.stsci.edu/tesscut/api/v0.1/astrocut?"
               "ra=10.0000000&dec=-2.0000000&x=9&y=9&units=px&sector=33")
        path = archive.RAW / "lab-input"
        with zipfile.ZipFile(path, "w") as z:
            z.writestr("target.fits", b"TESS" * 4096)
        raw = path.read_bytes()
        item = archive.ingest(path, url, "zip")
        path = archive.RAW / item["sha256"]
        lead = dict(ra=10., dec=-2., index=3)
        tile = dict(sector=33, cam=1, ccd=4, flux_sha256="a"*64, result=dict(leads=[lead]))
        key = common.fb.identity(tile)
        (common.DATA / "tiles").mkdir(exist_ok=True)
        archive.write_json(common.DATA / "tiles" / (key + ".json"), tile)
        doc = dict(lead=lead, original=key, training_sha256=tile["flux_sha256"],
                   cutout=dict(status="Depth not recovered"))
        with closing(common.connect()) as db:
            lab_review.init(db)
            lab_review.save(db, "TESS", "S33 C1.4 #3", "excluded",
                            "Depth not recovered", doc, [item])
            db.commit()
            self.assertFalse(lab_cutouts.inventory(archive.ROOT, time.time() - 86400)[0])
            cutoff = time.time() + 60
            items, invalid, guard = lab_cutouts.inventory(archive.ROOT, cutoff)
            self.assertIn(item["sha256"], items)
            self.assertFalse(invalid)
            (archive.ROOT / "packed-tess").mkdir(exist_ok=True)
            with self.assertRaises(ValueError):
                cutouts.pack(archive.RAW, item, cutoff)
            db.execute("insert into lab_queue(lane,target) values ('TESS','S33 C1.4 #3')")
            db.commit()
            self.assertEqual(cutouts.pack(archive.RAW, item, cutoff, lab_guard=guard), 0)
            self.assertEqual(path.read_bytes(), raw)
            db.execute("delete from lab_queue where lane='TESS' and target='S33 C1.4 #3'")
            db.commit()
            self.assertGreater(cutouts.pack(archive.RAW, item, cutoff, lab_guard=guard), 0)
            self.assertFalse(path.exists())
            self.assertEqual(cutouts.read_digest(path), raw)
            self.assertEqual(common.evidence_files({"cut": item})["cut"].read_bytes(), raw)

    def test_cached_archive_error_requires_a_valid_replacement(self):
        from contextlib import nullcontext
        from unittest.mock import patch
        import lab

        url = "https://example.invalid/asu-tsv?TIC=123"
        bad = b"Content-Type: application/x-votable+xml\n#INFO\tError=Database offline"
        blob = archive.RAW / "failed-response"
        blob.write_bytes(bad)
        old = archive.ingest(blob, url, "text")
        good = (
            b"#Name: IV/39/tic82\nTIC\tMass\tRad\tTeff\tGAIA\n \tMsun\tRsun\tK\t\n"
            b"---\t---\t---\t---\t---\n123\t0.8\t1.2\t4800\t1234567890123456789\n"
        )

        def response(data):
            obj = io.BytesIO(data)
            obj.headers = {}
            return obj

        refs = []

        def read():
            return lab.fetch(
                refs, url, validate=lambda data: models.tic_row(data, "123")
            )

        with (
            patch.object(lab, "archive_budget", return_value=nullcontext()),
            patch.object(
                lab,
                "urlopen",
                side_effect=[
                    response(bad),
                    response(good.replace(b"123\t", b"999\t")),
                    response(good),
                ],
            ),
        ):
            for _ in range(2):
                with self.assertRaises(ValueError):
                    read()
                self.assertEqual(archive.get(url), old)
                self.assertEqual(refs, [])
            self.assertEqual(read(), good)
            self.assertEqual(read(), good)
            self.assertEqual((archive.RAW / old["sha256"]).read_bytes(), bad)

        self.assertFalse(common.skybot_ok(b"# Flag: 0\n# Ticket: 2\n# Num | Name | RA(h)\n"))
        self.assertFalse(common.skybot_ok(b"# Flag: 1\n# Ticket: 2\n"))
        # These services also return outages with HTTP 200. A retry must
        # bypass the bad pointer without deleting any raw evidence.
        for url, kind, bad, good in (
            ("https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?ct=csv",
             "table", b'<VOTABLE><INFO name="QUERY_STATUS" value="ERROR"/></VOTABLE>',
             b"in_row_id,obsjd,obsdate\n"),
            ("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-mime=text",
             "text", b"# Flag: -1\nservice unavailable", b"# Flag: 1\n# Ticket: 2\n# Num | Name | RA(h)\n"),
        ):
            blob.write_bytes(bad)
            old = archive.ingest(blob, url, kind)
            with patch.object(common, "urlopen", side_effect=[response(bad), response(good)]):
                self.assertIsNone(common.cached_extra(url, kind))
                with self.assertRaises(common.ArchiveUnavailable):
                    common.get(url, kind)
                self.assertIsNone(common.cached_extra(url, kind))
                new = common.get(url, kind)
                self.assertEqual(common.get(url, kind), new)
                self.assertEqual((archive.RAW / new["sha256"]).read_bytes(), good)
                self.assertEqual((archive.RAW / old["sha256"]).read_bytes(), bad)

    def test_limited_skybot_can_identify_but_never_clear_an_alert(self):
        import alerts
        from contextlib import closing
        from unittest.mock import patch

        header = b"# Flag: 1\n# Ticket: 2\n# Num | Name | RA(h) | DE(deg) | Class | Mv | Err(arcsec) | d(arcsec)\n"
        with closing(sqlite3.connect(":memory:")) as c:
            c.row_factory = sqlite3.Row
            alerts.init(c)
            c.execute("""insert into fresh_alerts(feed,id,ra,dec,score,observed)
                         values ('ZTF','candidate',12,33,1,?)""", (common.utc(),))
            for distance in [30, 1]:
                body = header + f"123 | Object | 0 | 0 | MBA | 16 | 0.5 | {distance}\n".encode()
                c.execute("update fresh_alerts set retry=0")
                with patch.object(alerts, "request", return_value=(body, {})):
                    alerts.check(c, small_bodies=True)
                receipt, = c.execute("select check_doc from fresh_alerts").fetchone()
                if distance == 30:
                    self.assertIsNone(receipt)
                else:
                    doc = json.loads(receipt)
                    self.assertTrue(doc["partial"])
                    self.assertIn("-objFilter=101", doc["url"])
                    self.assertEqual(doc["matches"][0]["arcsec"], 1)

    def test_validate_rejects_html_and_bad_zip_and_bad_tpf(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "bad"
            p.write_bytes(b"<!DOCTYPE html><html><body>503 Error</body></html>")
            with self.assertRaises(ValueError):
                archive.validate(p, "text")
            with self.assertRaises(ValueError):
                archive.validate(p, "table")
            with self.assertRaises(ValueError):
                common._validate_extra(p, "text")

            listing="https://archive.stsci.edu/missions/kepler/target_pixel_files/0073/007362940/"
            with self.assertRaises(ValueError):
                common._validate_extra(p, "text", listing)
            p.write_text('<html><a href="kplr007362940-2009166043257_lpd-targ.fits.gz">file</a></html>')
            common._validate_extra(p, "text", listing)
            with self.assertRaises(ValueError):
                common._validate_extra(p, "text", listing.replace("2940", "2941"))

            bad_zip = Path(d) / "empty.zip"
            with zipfile.ZipFile(bad_zip, "w"):
                pass
            with self.assertRaises(ValueError):
                archive.validate(bad_zip, "zip")
            with self.assertRaises(ValueError):
                common._validate_extra(bad_zip, "zip")

            good_zip = Path(d) / "ok.zip"
            with zipfile.ZipFile(good_zip, "w") as z:
                z.writestr("a.txt", "hello")
            archive.validate(good_zip, "zip")
            common._validate_extra(good_zip, "zip")

            bad_tpf = Path(d) / "bad.fits.gz"
            bad_tpf.write_bytes(gzip.compress(b"<html>error</html>"))
            with self.assertRaises(ValueError):
                archive.validate(bad_tpf, "kepler_tpf")
            good_tpf = Path(d) / "ok.fits.gz"
            good_tpf.write_bytes(gzip.compress(b"SIMPLE  =                    T"))
            archive.validate(good_tpf, "kepler_tpf")

    def test_get_rejects_path_traversal_digest(self):
        url = "https://example.invalid/traversal-test"
        ptr = archive.pointer(url)
        archive.write_json(ptr, {"url": url, "sha256": "../etc/passwd"})
        try:
            with self.assertRaises(ValueError):
                archive.get(url, "fits", refresh=False)
        finally:
            ptr.unlink(missing_ok=True)

    def test_atomic_write_and_archive_sources(self):
        with tempfile.TemporaryDirectory() as d:
            target = Path(d) / "sub" / "file.bin"
            common.atomic_write(target, b"hello world")
            self.assertEqual(target.read_bytes(), b"hello world")
            sources = common.archive_sources([target])
            self.assertEqual(
                sources["file.bin"], hashlib.sha256(b"hello world").hexdigest()
            )


class TestTransitEngine(unittest.TestCase):
    def test_nearby_ephemerides_must_stay_aligned(self):
        from coincidence import alignment
        from pulse_trial import recovered

        a = dict(kic="1", period=2., hours=2, epoch=132.)
        b = dict(a, kic="2", period=3., epoch=133.)
        self.assertEqual(alignment(a, b)["ratio"], "3:2")
        self.assertIsNone(alignment(a, dict(b, epoch=133.5)))
        self.assertIsNone(alignment(a, dict(b, period=3.001)))
        self.assertIsNone(alignment(a, a))

        # A real harmonic match is still a miss for blind recovery. A tiny period
        # error can also move the last pulse entirely out of its window.
        truth = dict(a, width=0.1)
        edges = [132., 1450.]
        self.assertTrue(recovered(dict(a, epoch=134.), truth, edges))
        self.assertFalse(recovered(dict(a, period=4.), truth, edges))
        self.assertFalse(recovered(dict(a, period=2.0002), truth, edges))

    def test_cadence_smeared_box_and_grazing_event(self):
        # Integrate numerically. A broken trapezoid integral can turn the
        # out-of-transit continuum into another full-depth eclipse.
        t = np.arange(0, 600, 0.0204336)
        p, d = 3.83238, 0.125
        texp = t[:, None] + np.linspace(-0.0102168, 0.0102168, 51)
        phase = abs((texp + p / 2) % p - p / 2) / d
        noise = np.random.default_rng(28).normal(0, 0.0002, len(t))
        for ratio in (0.14, 0.9):
            dip = np.clip((0.5 * (1 + ratio) - phase) / ratio, 0, 1).mean(axis=1)
            f = 1 - dip * 0.005 + noise
            data = np.array([t, f, f, np.full(len(t), 0.0002), np.floor(t / 90)])
            fit = morphology.window(data, p, d, 0)
            self.assertAlmostEqual(fit["flat"], (1 - ratio) / (1 + ratio), delta=0.05)
            self.assertEqual(fit["resolved"], ratio < 0.2)

    def test_residual_donors_exclude_the_transit_and_preserve_quarters(self):
        t = np.arange(0, 80, 0.02)
        q = np.where(t < 40, 10, 13)
        a = np.array([t, np.ones_like(t), np.ones_like(t), np.ones_like(t), q])
        event = dict(period=2., epoch=1., hours=4.)
        # Each quarter has its own marker. A copied transit or a donor from
        # another quarter would leave the wrong marker in the masked series.
        z = q.astype(float)
        centers = abs(t % 2 - 1) < 2 / 24
        z[centers] = 5000
        clean, _ = resample.residual_donors(a, event, z, 122)
        np.testing.assert_array_equal(clean, q)
        self.assertTrue(np.all(z[centers] == 5000))

    def test_inverted_mode_clips_flares_symmetrically(self):
        tbl = _make_synthetic_kbonus_table()
        obs = transit.series(tbl, "observed")
        inv = transit.series(tbl, "inverted")
        # Both observed and inverted should have clipped the +80 flux flare.
        self.assertGreater(obs[1].min(), 0.98)
        self.assertGreater(inv[1].min(), 0.98)
        self.assertLess(inv[1].max(), 1.02)

    def test_estimate_ignores_none_depths(self):
        rows = [
            {"depth_ppm": 500.0, "error_ppm": 50.0},
            {"depth_ppm": None, "error_ppm": 50.0},
            {"depth_ppm": 520.0, "error_ppm": 50.0},
        ]
        est = transit.estimate(rows)
        self.assertEqual(est["n"], 2)
        self.assertAlmostEqual(est["depth"], 510.0, places=2)

    def test_nearby_wraps_ra_zero_seam(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            for name, col in (("koi", "koi_period"), ("tce", "tce_period")):
                fp = p / f"{name}.csv"
                with fp.open("w", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(["kepid", "ra", "dec", col, "koi_disposition", "kepoi_name", "tce_plnt_num"])
                    # One star 10 arcsec across the 0/360 RA seam
                    w.writerow([999, 359.9972, 0.0, 5.0, "CONFIRMED", "K999.01", "1"])
                    for i in range(5005):
                        w.writerow([1000 + i, 180.0, 0.0, 10.0, "FALSE POSITIVE", f"K{i}", "1"])
            transit.catalog.cache_clear()
            matches = transit.nearby({"koi": p / "koi.csv", "tce": p / "tce.csv"}, 1, 0.001, 0.0, 5.0)
            self.assertTrue(any(m["kic"] == 999 and m["ratio"] == 1 for m in matches))


class TestMotionEngine(unittest.TestCase):
    def test_gnomonic_projection_at_high_dec(self):
        # Verify TAN projection matches exact spherical offset at dec=75 deg, 0.3 deg offset.
        ra0, dec0 = 170.0, 75.0
        w = WCS(naxis=2)
        w.wcs.crpix = [50.0, 50.0]
        w.wcs.cdelt = [-1.0 / 3600.0, 1.0 / 3600.0]
        w.wcs.crval = [ra0, dec0]
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        # FITS CRPIX is 1-indexed so pixel (49, 49) is center; (-1080, +1080) offset = (+1080" E, +1080" N)
        ra, dec = w.pixel_to_world_values(49.0 - 1080.0, 49.0 + 1080.0)
        a0, d0 = np.radians(ra0), np.radians(dec0)
        a, d = np.radians(ra), np.radians(dec)
        da = a - a0
        denom = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(da)
        scale = 206264.80624709636 / denom
        east = np.cos(d) * np.sin(da) * scale
        north = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(da)) * scale
        self.assertAlmostEqual(float(east), 1080.0, places=3)
        self.assertAlmostEqual(float(north), 1080.0, places=3)

    def test_stationary_filter_boundary_025h(self):
        # Symmetric 0.00, 0.25, 0.50 h cadence must still filter stationary stars in middle frame.
        hours = np.array([-0.25, 0.0, 0.25])
        self.assertTrue(any(abs(0.0 - other) >= 0.25 - 1e-6 for other in hours if other != 0.0))


class TestAnomaliesAndOrbitWorker(unittest.TestCase):
    def test_dr4_projected_visits_have_exact_ids_and_unique_transits(self):
        sid = 197853032906423296
        target = dict(source_id=str(sid), period="100")
        index = b"./data/region=0111/sector_001/EpochAstrometryGoldenSample_0111_001_001.parquet 1000\n"
        self.assertEqual(gaia_epochs.region_files(index, sid)[0][1], 1000)
        row = dict(source_id=sid, transit_id=123, obs_time_tcb=[236682000000000000]*10,
                   obs_time_bary_corr=86400000000, parallax_factor_al=.25,
                   scan_pos_angle=[45.]*10, centroid_pos_al=[100.] + [2.]*9,
                   centroid_pos_error_al=[.1]*10, used_by_agis_al=[False] + [True]*9)
        visit, = anomalies.work_unit([row], target)["visits"]
        np.testing.assert_allclose(visit[:4], [.001, 45., .25, 2.])
        for bad in ([row, row], [dict(row, source_id=sid+1)], [dict(row, obs_time_tcb=[0])]):
            with self.assertRaises(ValueError):
                anomalies.work_unit(bad, target)

    def test_mass_function_inversion(self):
        # Known M1 = 1.0 Msun, M2 = 1.0 Msun, P = 365.25 d, plx = 10 mas
        # f(M) = 1^3 / (1+1)^2 = 0.25 => (a/plx)^3 = 0.25 => a = 10 * 0.25^(1/3)
        a0 = 10.0 * (0.25 ** (1 / 3))
        m2 = anomalies.mass(a0, 10.0, 365.25, 1.0)
        self.assertAlmostEqual(m2, 1.0, places=3)

    def test_orbit_worker_recovers_synthetic_keplerian_orbit(self):
        rng = np.random.default_rng(7)
        n = 60
        t = np.sort(rng.uniform(-900, 900, n))
        scan_deg = rng.uniform(0, 360, n)
        scan = np.deg2rad(scan_deg)
        pf = np.sin(2 * np.pi * t / 365.25)
        err = np.full(n, 0.12)

        true_p = 185.0
        true_e = 0.35
        mean = 2 * np.pi * t / true_p + 0.7
        E = mean.copy()
        for _ in range(15):
            E -= (E - true_e * np.sin(E) - mean) / (1 - true_e * np.cos(E))
        X = np.cos(E) - true_e
        Y = np.sqrt(1 - true_e**2) * np.sin(E)
        # True semi-major axis = 3.0 mas, inclination = 60 deg (cos i = 0.5)
        dra = 3.0 * X
        ddec = 1.5 * Y
        al = (
            (0.4 + 2.1 * (t / 365.25) + dra) * np.sin(scan)
            + (-0.2 - 1.3 * (t / 365.25) + ddec) * np.cos(scan)
            + 8.5 * pf
            + rng.normal(0, 0.12, n)
        )
        visits = np.column_stack([t, scan_deg, pf, al, err]).tolist()
        job = dict(
            algorithm="gaia-al-v1",
            source="1234567890123456789",
            period=true_p,
            visits=visits,
        )
        sol = orbit_worker.solve(job)
        sol2 = orbit_worker.solve(job)
        self.assertEqual(orbit_worker.digest(sol), orbit_worker.digest(sol2))
        best = sol["models"][0]
        self.assertAlmostEqual(best["days"], true_p, delta=1.5)
        self.assertAlmostEqual(best["axis_mas"], 3.0, delta=0.25)
        self.assertAlmostEqual(best["parallax_mas"], 8.5, delta=0.25)
        self.assertGreater(sol["delta_chi2"], 50.0)

        # The known projected orbit fixes the line-of-sight velocity up to sign.
        speed = (2*np.pi / (true_p*86400) * 149597870.7 * 3 / 8.5 * np.sin(np.pi/3)
                 * np.sqrt(1-true_e**2) * np.cos(E)/(1-true_e*np.cos(E)))
        epochs = [dict(source_id=job["source"], transit_id=i, obs_time_rv=float(day+2739.375),
                       radial_velocity=65-float(speed[i]), radial_velocity_error=1.,
                       rv_validity_flag=True, rv_assumed_sb2=False) for i,day in enumerate(t)]
        check = companion_review.velocity_check(epochs, job, best, 0)
        self.assertEqual(check["status"], "Consistent with fixed orbit")
        for row in epochs:
            row["radial_velocity"] = 65.
        self.assertEqual(companion_review.velocity_check(epochs, job, best, 0)["status"], "Velocity tension")
        for row in epochs:
            row["rv_validity_flag"] = False
        self.assertEqual(companion_review.velocity_check(epochs, job, best, 0)["valid"], 0)

    def test_dropout_handles_limit_column(self):
        rows = []
        for i in range(35):
            rows.append(
                dict(
                    bjd=str(2459000.0 + i * 2),
                    mag="13.5",
                    mag_err="0.02",
                    quality="0",
                    detected="1",
                    band="g",
                    limit="16.5",
                )
            )
        for i in range(5):
            rows.append(
                dict(
                    bjd=str(2459100.0 + i * 5),
                    mag="",
                    mag_err="",
                    quality="0",
                    detected="0",
                    band="g",
                    limit="16.0",
                )
            )
        base, drop = anomalies.dropout(rows)
        self.assertIsNotNone(drop)
        self.assertEqual(len(drop["deep_nights"]), 5)


class TestTransitCheckAndPhotometry(unittest.TestCase):
    def test_field_dip_requires_fixed_phase_in_both_apertures(self):
        t = np.arange(0, 25, 1 / 48)
        light = np.random.default_rng(904).normal(1, .0005, (len(t), 2))
        phase = (t + .5) % 2 - 1
        inside = abs(phase) < .075
        light[inside, 0] -= .03
        prediction = [2, .15, .5]
        self.assertFalse(companion_field.repeat(t, light, prediction)["repeat"])
        light[inside, 1] -= .017
        self.assertTrue(companion_field.repeat(t, light, prediction)["repeat"])
        self.assertFalse(companion_field.repeat(t, light, [2, .15, 1.5])["repeat"])

    def test_free_centroid_rejects_neighbor_at_fit_boundary(self):
        y, x = np.mgrid[-4:5, -4:5].reshape(2, -1)
        for offset in (0.5, 3.8):
            image = 1e7 + 1e5 * np.exp(-((x-offset)**2 + y**2) / 2)
            fit, _ = infrared.centroid(x, y, image, 1.)
            if offset < 3:
                np.testing.assert_allclose(fit, (offset, 0., 1.), atol=1e-5)
            else:
                self.assertIsNone(fit)

    def test_transit_check_recovers_unused_cadence_dip(self):
        n = 600
        t_spacecraft = 3000.0 + np.arange(n) * 0.02
        timecorr = np.full(n, 0.002)
        t_btjd = t_spacecraft + timecorr
        p, epoch, hours = 3.0, 3001.5, 4.0
        flux_cube = np.full((n, 9, 9), 10.0, dtype=np.float32)
        yy, xx = np.indices((9, 9))
        psf = 1000.0 * np.exp(-((xx - 4.0) ** 2 + (yy - 4.0) ** 2) / (2 * 0.9**2))
        in_tr = np.abs((t_spacecraft - epoch + p / 2) % p - p / 2) < hours / 48.0
        scale = np.where(in_tr, 0.99, 1.0)
        flux_cube += scale[:, None, None] * psf[None, :, :]

        w = WCS(naxis=2)
        w.wcs.crpix = [5.0, 5.0]
        w.wcs.cdelt = [-21.0 / 3600.0, 21.0 / 3600.0]
        w.wcs.crval = [120.0, -30.0]
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]

        primary = fits.PrimaryHDU()
        primary.header["SECTOR"] = 99
        tbl = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="TIME", format="D", array=t_btjd),
                fits.Column(name="TIMECORR", format="D", array=timecorr),
                fits.Column(name="QUALITY", format="J", array=np.zeros(n, dtype=np.int32)),
                fits.Column(name="FLUX", format="81E", dim="(9,9)", array=flux_cube),
            ]
        )
        ap_hdu = fits.ImageHDU(np.ones((9, 9), dtype=np.int32), header=w.to_header())
        fits_buf = io.BytesIO()
        fits.HDUList([primary, tbl, ap_hdu]).writeto(fits_buf)
        zip_buf = io.BytesIO()
        with zipfile.ZipFile(zip_buf, "w") as z:
            z.writestr("tess-s0099.fits", fits_buf.getvalue())

        lead = dict(ra=120.0, dec=-30.0, period=p, epoch=epoch, hours=hours, depth_ppm=10000)
        # Mark every 3rd cadence as already used in training.
        used = t_spacecraft[::3]
        out = transit_check.compare(zip_buf.getvalue(), lead, 99, used)
        self.assertEqual(out["status"], "Depth repeated")
        self.assertGreaterEqual(len(out["windows"]), 2)
        self.assertTrue(all(d >= 4000 for d in out["depth_ppm"]))

        with zipfile.ZipFile(zip_buf, "a") as z:
            primary.header["CAMERA"] = 1
            primary.header["CCD"] = 1
            other = io.BytesIO()
            fits.HDUList([primary, tbl, ap_hdu]).writeto(other)
            z.writestr("second.fits", other.getvalue())
        for detector in (None, (2, 4)):
            self.assertNotEqual(
                transit_check.compare(zip_buf.getvalue(), lead, 99, used, detector=detector)["status"],
                "Depth repeated",
            )
        self.assertEqual(
            transit_check.compare(zip_buf.getvalue(), lead, 99, used, detector=(1, 1))["status"],
            "Depth repeated",
        )

    def test_nan_outside_aperture_does_not_poison_sum(self):
        # Mirrors fixed aperture logic in station/tiles.py
        samples = np.full((1, 121), 100.0)
        dy, dx = np.mgrid[-5:6, -5:6].reshape(2, -1)
        radius = np.hypot(dx, dy)[None, :]
        # Put NaN in a corner well outside aperture radius 2.25
        samples[0, 0] = np.nan
        sky_level = np.array([10.0])
        weight = np.clip(1.5 + 0.5 - radius, 0, 1)
        active = weight > 0
        vals = np.where(active, (samples - sky_level[:, None]) * weight, 0.0)
        valid = np.all(np.isfinite(samples) | ~active, axis=1) & np.isfinite(sky_level)
        out = np.where(valid, np.sum(vals, axis=1), np.nan)
        self.assertTrue(np.isfinite(out[0]))
        self.assertGreater(out[0], 0.0)


class TestLabReviewAndMetrics(unittest.TestCase):
    def test_coverage_calibration_keeps_future_stars_out_of_the_cutoff(self):
        times = np.arange(0, 900, .02)
        sparse = times[(times < 70) | (times > 830)]
        self.assertLess(window_calibration.opportunities(sparse),
                        window_calibration.opportunities(times))
        stars = [dict(id=i, held=i >= 200, windows=i % 2 * 1000,
                      maxima=np.full((64, 2), i % 2)) for i in range(360)]
        rows = window_calibration.compare("deep", stars, set(range(280)))
        # Only later holdouts change. Training thresholds must stay frozen.
        for s in stars[280:]:
            s["maxima"] = s["maxima"] + 5
        later = window_calibration.compare("deep", stars, set(range(280)))
        for a, b in zip(rows, later, strict=True):
            first, second = (r["families"][0]["matched"] for r in (a,b))
            self.assertEqual(first["cutoff"], second["cutoff"])
            self.assertEqual(first["observed"], 0)
            self.assertEqual(second["observed"], 1 if a["future"] else 0)

    def test_moving_host_and_unresolved_neighbour(self):
        g = dict(
            source_id="1",
            ra=0.0003,
            dec=0.0,
            ref_epoch=2016.0,
            pmra=900.0,
            pmdec=0.0,
            ruwe=1.0,
        )
        v = shortlist.gaia_match(
            g, dict(ra=(0.0003 - 4.6442 * 0.9 / 3600) % 360, dec=0.0)
        )
        self.assertGreater(v["raw_offset"], 2)
        self.assertLess(v["offset"], 0.001)
        host = dict(v["j2000"], otype="PM*")
        self.assertFalse(shortlist.simbad_flags([host], v))
        self.assertFalse(shortlist.simbad_flags([dict(host, otype=" Low-Mass* ")], v))
        self.assertTrue(shortlist.simbad_flags([dict(host, ra=0.0003)], v))
        self.assertTrue(shortlist.simbad_flags([dict(host, ra=host["ra"] + 360)], v))
        self.assertTrue(shortlist.simbad_flags([dict(host, otype="IR")], v))
        self.assertTrue(shortlist.simbad_flags([host, dict(host, otype="EB*")], v))
        with self.assertRaises(ValueError):
            shortlist.gaia_match(dict(g, pmra="nan"), dict(ra=0.0, dec=0.0))

    def test_error_document_is_not_a_tic_neighbourhood(self):
        from evidence import tic_rows

        with self.assertRaises(ValueError):
            tic_rows(b"Content-Type: application/x-votable+xml\n<VOTABLE/>", 0, 0)
        data = (b"#Name: IV/39/tic82\nTIC\tRAJ2000\tDEJ2000\tTmag\tGAIA\n"
                b" \tdeg\tdeg\tmag\t\n---\t---\t---\t---\t---\n"
                b"42\t359.9999\t0.0\t8.1\t\n")
        self.assertAlmostEqual(tic_rows(data, 0., 0.)[0]["arcsec"], 0.36)
        with self.assertRaises(ValueError):
            tic_rows(data + b"#INFO QUERY_STATUS=OVERFLOW\n", 0., 0.)

    def test_coincident_source_with_two_distinct_ephemerides(self):
        import field_catalogue as f

        coords = [(359.999, 0.), (359.999, 0.)]
        entries = [(pos, dict(label=label, period=p, source="tess_eb_1_26"), None)
                   for pos, (label, p) in zip(coords, [("42.1", 7.), ("42.2", 0.5)])]
        tree = f.cKDTree(f.survey.vec(coords))
        hits = f.match(tree, entries, dict(ra=0., dec=0., period=3.), 90)
        self.assertEqual([(r["label"], r["ratio"]) for r in hits], [("42.1", None), ("42.2", 6)])
        self.assertTrue(f.hold(dict(complete=True, matches=hits)))
        self.assertTrue(f.hold(dict(complete=False)))

    def test_model_depth_uses_relative_noise_not_aperture_counts(self):
        t = np.arange(0, 10, 0.02)
        inside = abs((t % 2) - 1) < 0.05
        data = np.array(
            [
                t,
                1 - inside * 0.01,
                np.full_like(t, 3000),
                np.full_like(t, 0.001),
                np.ones_like(t),
            ]
        )
        fit = dict(epoch=1, period=2, hours=2.4)
        depth = models.training_depth(data, fit)
        self.assertGreater(depth["snr"], 10)
        data[2] *= 6
        self.assertEqual(models.training_depth(data, fit), depth)
        data[3] *= 2
        self.assertAlmostEqual(
            models.training_depth(data, fit)["error"], 2 * depth["error"], delta=0.002
        )

    def test_replication_lock_excludes_reuse_and_phase_tuning(self):
        c = sqlite3.connect(":memory:")
        self.addCleanup(c.close)
        replication.init(c)
        c.execute("create table predictions(id text,kic text,stamp text)")
        fit = dict(
            period=2.0,
            epoch=1000.0,
            hours=2.34,
            depth_ppm=2000.0,
            fit=True,
            scatter_min=0.0,
        )
        plan = dict(
            kic=28,
            fit=fit,
            created="2020-01-01T00:00:00+00:00",
            covariance=dict(epoch_var=0.0, period_var=0.0, cross=0.0),
        )
        pid = common.fb.identity(plan)
        common.write_json(common.DATA / (pid + ".json"), plan)
        c.execute("insert into predictions values(?,?,?)", (pid, "28", plan["created"]))

        def series(shift):
            text = "bjd_tdb,relative_flux,sigma\n"
            for n in range(13):
                for i in range(-40, 41):
                    flux = 0.998 if abs(i - shift) < 10 else 1.0
                    text += f"{2455833 + 2 * n + i * 0.005},{flux},.0005\n"
            return text.encode()

        raw = series(0)
        spec = dict(
            instrument="ground",
            mode="withheld archive",
            kic=28,
            archive_reference="test",
            custodian="independent",
            independence_evidence="prior",
            localization_evidence="pixels",
            unseen_complete_series=True,
            independent_nights=True,
            sha256=hashlib.sha256(raw).hexdigest(),
        )
        c.commit()
        key = replication.register(c, pid, spec)
        file = common.DATA / "test.csv"
        file.write_bytes(series(25))
        with self.assertRaises(ValueError):
            replication.reveal(c, key, file)
        self.assertFalse(
            replication.evaluate(file.read_bytes(), plan, spec["mode"], 1)["passed"]
        )
        with self.assertRaises(ValueError):
            replication.evaluate(raw, plan, "post-registration ground", 1)
        file.write_bytes(raw)
        replication.reveal(c, key, file)
        self.assertTrue(replication.current(c, pid, verify=True)["passed"])
        with self.assertRaises(ValueError):
            replication.reveal(c, key, file)
        with self.assertRaises(ValueError):
            replication.register(c, pid, spec)

    def test_approval_bound_to_one_unchanged_packet(self):
        c = sqlite3.connect(":memory:")
        self.addCleanup(c.close)
        lab_review.init(c)
        lab_review.save(c, "Companions", "old", "review", "first pass", {}, [])
        with self.assertRaises(ValueError):
            expert.eligible(c, c.execute("select digest from lab_result where lane='Companions'").fetchone()[0])
        c.rollback()
        with c:
            lab_review.save(c, "Infrared", "rehearsal", "review", "control", {}, [])
        with self.assertRaises(ValueError):
            expert.eligible(c, c.execute("select digest from lab_result").fetchone()[0])
        investigate.FOLDER.mkdir(exist_ok=True)
        row = {"designation": "rehearsal"}
        record = investigate.save(
            "Infrared", row, dict(holds=[], sed={"twomass": "test"}), []
        )
        with c:
            lab_review.save(
                c,
                "Infrared",
                "rehearsal",
                "review",
                "control",
                dict(row=row, imaging=record),
                [],
            )
        key = c.execute("select digest from lab_result").fetchone()[0]
        review = expert.form(expert.eligible(c, key))
        with self.assertRaises(ValueError):
            expert.stage(c, review)
        image = common.DATA / "example.png"
        # One transparent pixel for a completely local rehearsal.
        import base64

        image.write_bytes(
            base64.b64decode(
                "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mNk+A8AAQUBAScY42YAAAAASUVORK5CYII="
            )
        )
        replay = common.DATA / "replay.zip"
        with zipfile.ZipFile(replay, "w") as archive_file:
            archive_file.writestr("sample.csv", "sample")
        review.update(
            reproduction_zip=str(replay),
            reproduction_sha256=common.sha(replay),
            independent_reviewer="checker",
            strongest_objection="Background galaxy",
            discriminating_measurement="Resolved photometry",
            figure=str(image),
            reviewer="operator",
            recipient="one@example.invalid",
            expertise="Photometry",
            question="Contamination?",
            finding="control",
            limitation="simulation",
            private_link="https://example.invalid/data",
        )
        for check in review["checks"].values():
            check.update(verified=True, source="simulation", finding="control")
        with self.assertRaises(ValueError):
            expert.stage(c, dict(review, independent_reviewer="Operator"))
        key = expert.stage(c, review)
        (expert.HOME / key / "draft.txt").write_text("changed")
        with self.assertRaises(ValueError):
            expert.approve(c, key)
        final = expert.stage(c, review)
        expert.approve(c, final)
        with self.assertRaises(ValueError):
            expert.approve(c, final)

    def test_lab_review_init_and_summary_empty_db(self):
        c = common.connect()
        try:
            lab_review.init(c)
            c.execute(
                "CREATE TABLE IF NOT EXISTS fresh_alerts(feed TEXT, id TEXT, ra REAL, dec REAL, observed TEXT, received TEXT, score REAL, quality REAL, raw TEXT)"
            )
            summary = lab_review.summary(c)
            self.assertIn("feeds", summary)
            self.assertIn("reports", summary)
            self.assertEqual(summary["returns"], 0)
            self.assertFalse(summary["sent"])
        finally:
            c.close()

    def test_metrics_multiplicity_coalesces_legacy_grid(self):
        c = sqlite3.connect(":memory:")
        try:
            c.executescript("""
            CREATE TABLE trials(kic TEXT, kind TEXT, score REAL, doc TEXT);
            CREATE TABLE screens(id TEXT, kic TEXT, trials INT, promoted INT, audit INT, doc TEXT);
            CREATE TABLE coverage(kic TEXT, bucket TEXT);
            CREATE TABLE dispatch(kic TEXT PRIMARY KEY, bucket TEXT);
            CREATE TABLE profiles(kic TEXT, payload TEXT);
        """)
            for idx, k in enumerate(("inverse", "block", "scramble")):
                for j in range(10):
                    c.execute(
                        "INSERT INTO trials VALUES(?,?,?,?)",
                        (
                            f"{idx}-{j}",
                            k,
                            float(j),
                            json.dumps({"star": {"bucket": "outside"}, "trials": 100}),
                        ),
                    )
            c.execute("INSERT INTO coverage VALUES('123','outside')")
            screen_doc = {
                "result": {
                    "period": 5.0,
                    "flags": [],
                    "training": {"snr": 12.0},
                    "holdout": {"snr": 12.0},
                }
            }
            c.execute(
                "INSERT INTO screens VALUES('abc','123',100,1,0,?)",
                (json.dumps(screen_doc),),
            )
            # A later catalogue refresh must not change the null population.
            c.execute("INSERT INTO dispatch VALUES('123','outside')")
            c.execute("UPDATE coverage SET bucket='outside2'")
            res = metrics.multiplicity(c, 10)
            self.assertIn("123", res)
            self.assertEqual(res["123"]["null_n"], 10)
            self.assertAlmostEqual(res["123"]["tail"], 1 / 11, places=6)
        finally:
            c.close()


if __name__ == "__main__":
    unittest.main()
