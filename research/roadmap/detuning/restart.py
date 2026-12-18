"""Pre-reveal technical restart. Give zero retained events zero support."""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT), str(ROOT.parent / "joint17")]
import model

import predict
from trial import LOCK, bind, check, settings


class Events(model.Events):
    def fit(self, shape, noise):
        # Empty weighted bincount returns integers. The projected fit cannot
        # pass its requirement of two anchors and three intervening events.
        if self.anchor.size == 0:
            return None
        return super().fit(shape, noise)


def measure(job):
    with settings(model, Events=Events):
        return predict.measure(job)


def verify():
    manifest = bind.read(ROOT / "restart.json")
    names = ("receipt.json", "Restart.md", "restart.py")
    if manifest != {k: bind.sha(ROOT / k) for k in names}:
        raise ValueError("restart commitment changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packet", type=Path)
    parser.add_argument("station", type=Path)
    args = parser.parse_args()
    verify()
    with settings(predict.prior, LOCK=LOCK, check=check, measure=measure):
        predict.prior.run(args.packet.resolve(), args.station.resolve())
    verify()
