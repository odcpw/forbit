"""Document known-period recovery and selection losses separately from the live survey."""

from common import DATA, HERE, connect, fb, get, json, sha, utc, write_json
from archive import kbonus
import gpu
import screen
import science

PATH = DATA / "references"


def measure(info, raw, fixed=None):
    k = info["kic"]
    a = screen.unpack(k, raw)[0]
    planet = info["planet"]
    if info["search"] == "pair":
        # Unmasked control. No period or reference epoch is used to select events.
        profile = science.summarize(a, True)
        return dict(
            pairs=profile["pairs"],
            events=profile["events"],
            recovered=any(
                abs(p / planet["period"] - 1) < 0.002
                for pair in profile["pairs"]
                for p in pair["periods"]
            ),
        )
    a, _ = science.subtract(a, info["others"])
    peaks, _ = gpu.scan(a[:, a[4] <= 11], 60, 300)
    if fixed and abs(peaks[0] / fixed[0] - 1) > 0.00005:
        raise ValueError("Reference GPU peak changed")
    r = screen.extended(a, fixed or peaks)
    return dict(r, recovered=abs(r["period"] / planet["period"] - 1) < 0.002)


def produce():
    c = connect()
    PATH.mkdir(exist_ok=True)
    for k, name, search in [
        ("3239945", "Kepler-167 e", "pair"),
        ("6541920", "Kepler-11 g", "periodic"),
    ]:
        planets = json.loads(
            c.execute("select planets from stars where kic=?", (k,)).fetchone()[0]
        )
        info = dict(
            kic=k,
            search=search,
            planet=next(p for p in planets if p["name"] == name),
            others=[p for p in planets if p["name"] != name]
            if search == "periodic"
            else [],
        )
        inputs = {
            "curve": get(kbonus(k)),
            "koi": json.loads((DATA / "programs.json").read_text())["koi"],
        }
        raw = fb.files(inputs)["curve"].read_bytes()[: screen.LIMIT]
        doc = dict(
            screen.snapshot(),
            created=utc(),
            inputs=inputs,
            info=info,
            reference_code=sha(HERE / "reference.py"),
            result=measure(info, raw),
        )
        digest = fb.identity(doc)
        write_json(PATH / (digest + ".json"), doc)
        check(digest)
        write_json(PATH / (k + ".json"), dict(digest=digest))


def check(digest):
    doc = fb.read(PATH / (digest + ".json"))
    if (
        doc["versions"] != fb.versions()
        or sha(HERE / "reference.py") != doc["reference_code"]
    ):
        raise ValueError("Reference program or dependencies changed")
    for name, h in doc["source"].items():
        if sha(DATA / "versions" / fb.identity(doc["source"]) / name) != h:
            raise ValueError("Archived code changed")
    raw = fb.files(doc["inputs"])["curve"].read_bytes()[: screen.LIMIT]
    r = measure(doc["info"], raw, doc["result"].get("peaks"))
    if fb.identity(r) != fb.identity(doc["result"]):
        raise ValueError("Reference result changed")
    print(
        doc["info"]["planet"]["name"],
        digest,
        r["recovered"],
        r.get("flags"),
        r.get("pairs", r.get("period")),
    )


if __name__ == "__main__":
    produce()
