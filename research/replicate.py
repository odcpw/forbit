"""Second disjoint group from the next eligible buffered targets."""

from pathlib import Path
import json
import trial

if __name__ == "__main__":
    old = {r["kic"] for r in json.loads(Path("../targets.json").read_text())}
    items = [i for i in trial.reserve.inventory() if i.kic not in old]
    trial.reserve.inventory = lambda: items
    trial.freeze()
