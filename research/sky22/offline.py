"""Regression for an observatory response silently using Earth's centre."""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "station"))
from ephemeris_check import evaluate


class TestObserver(unittest.TestCase):
    def test_three_topocentric_epochs_required(self):
        # Synthetic positions across RA zero. A geocentric response must fail
        # even if the numbers alone would have passed the angular test.
        plan = {
            "numbers": ["63982"],
            "site": "I41",
            "samples": [
                {"jd": 2461395.6, "ra": 359.99995, "dec": 0},
                {"jd": 2461395.7, "ra": 0.001, "dec": 0},
                {"jd": 2461395.8, "ra": 0.002, "dec": 0},
            ],
        }
        reply = """Target body name: 63982 (2001 SR104)
Center body name: Earth (399)
Center-site name: Palomar Mountain--ZTF
RA format       : DEG
Date_________JDUT, , , R.A.___(ICRF), DEC____(ICRF),
$$SOE
2461395.6, ,m, 0.00005, 0,
2461395.7, ,m, 0.001, 0,
2461395.8, ,m, 0.002, 0,
$$EOE"""

        def check(body):
            return evaluate(
                plan,
                json.dumps(
                    {
                        "signature": {
                            "source": "NASA/JPL Horizons API",
                            "version": "1.2",
                        },
                        "result": body,
                    }
                ).encode(),
            )

        self.assertAlmostEqual(check(reply)["max_arcsec"], 0.36)
        self.assertEqual(
            check(reply.replace("0.002,", "0.003,"))["state"], "unresolved"
        )
        for old, new in (
            ("Palomar Mountain--ZTF", "GEOCENTRIC"),
            ("2461395.7,", "2461395.71,"),
            ("63982", "4641"),
            ("2461395.8, ,m, 0.002, 0,", ""),
        ):
            with self.assertRaises(ValueError):
                check(reply.replace(old, new))


if __name__ == "__main__":
    unittest.main()
