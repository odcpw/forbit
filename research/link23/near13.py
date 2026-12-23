"""Measure the event groups that distinguish 8.736 days from a 10-cycle alias."""

from pathlib import Path
import sys
import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parent))
from binaries import OUT, ROOT, S, check, db, read, require, save, verified
from seven import fit_events, vetting, photometry

KEY = "5241964f4ba89e81da03549ea478e9adee708d9bb52dfb69b9ce316b6feea717"


def measure(c):
    row = check(c, "8655357", KEY, "8655354", 6.71969089)
    save(OUT / "near13.json", [row])
    doc = read(ROOT / "runs" / (KEY + ".json"))
    r = doc["result"]
    path = verified(doc["inputs"]["curve"])
    with fits.open(path, memmap=False) as hd:
        t, y, _, err, _ = vetting.samples(hd[1].data)
    vals, _, n = fit_events(
        t, y[:, None], err[:, None], r["period"], r["epoch"], r["hours"] / 24
    )
    groups = [
        dict(
            n=int(sum(n % 10 == i)),
            median_ppm=round(float(1e6 * np.median(vals[n % 10 == i])), 1),
        )
        for i in range(10)
    ]
    (watch,) = c.execute("select digest from visits where kic='8655357'").fetchone()
    v = read(S / "watch" / (watch + ".json"))
    require(v["info"]["run"] == KEY, "different Kepler prediction")
    return dict(
        run=KEY,
        medians=groups,
        n=len(n),
        positive=int(sum(vals[:, 0] > 0)),
        photometry=photometry(path, r),
        watch=watch,
        checks=v["result"]["tests"],
        sectors=[s["sector"] for s in v["result"]["sectors"] if s.get("used")],
        unresolved=[s["sector"] for s in v["result"]["sectors"] if s.get("unresolved")],
        promoted=False,
    )


if __name__ == "__main__":
    with db() as c:
        result = measure(c)
    save(OUT / "cycles.json", result)
    print(result["n"], result["positive"], result["sectors"], result["unresolved"])
