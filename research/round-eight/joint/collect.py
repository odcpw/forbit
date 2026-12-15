"""Admit disjoint K2 campaigns using the same archive and cadence checks as round seven."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "round-seven/transit"
sys.path.insert(0, str(PRIOR))
import acquire

CAMPAIGNS = {2: 21, 3: 26, 7: 36, 13: 24, 14: 40, 16: 23, 17: 25}
acquire.require(CAMPAIGNS.keys().isdisjoint(acquire.CAMPAIGNS), "campaign overlap")
acquire.CAMPAIGNS = CAMPAIGNS
acquire.COUNT = 245

if __name__ == "__main__":
    acquire.collect(Path(sys.argv[1]))
