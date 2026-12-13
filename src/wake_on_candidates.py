"""Exit (to wake the assistant) when the triage shows new unreviewed candidates worth a look,
or when the search stalls or finishes. Polls every 10 minutes.

interesting = not artefact/known/known variable/impostor, no verdict yet, not seen before, and
              not colour-inconsistent, and (>= 3 Gaia visits in the event, or colour-consistent, or G < 16)
"""
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parent.parent
TRI = ROOT / "data" / "search" / "triage"
SEEN = TRI / "seen.txt"
STATUS = ROOT / "data" / "logs" / "status.log"


def remaining():
    c = pd.read_csv(TRI / "review.csv")
    v = pd.read_csv(ROOT / "docs" / "followup" / "verdicts.csv")
    f = c[~c.artefact & ~c.known & ~c.known_variable & ~c.impostor & ~c.source_id.isin(v.source_id)]
    return f[(f.colour_ok != 0) & ((f.n_vis >= 3) | (f.colour_ok == 1) | (f.g_med < 16))]


def main():
    if "--init" in sys.argv:
        SEEN.write_text("\n".join(str(s) for s in remaining().source_id))
        print(f"marked {len(remaining())} as seen")
        return
    seen = set(int(x) for x in SEEN.read_text().split()) if SEEN.exists() else set()
    while True:
        lines = [l for l in STATUS.read_text(encoding="utf-8", errors="ignore").splitlines() if "[search]" in l]
        last = lines[-1] if lines else ""
        if "DONE" in last or "finished" in last.lower():
            print("SEARCH FINISHED:", last); return
        try:
            age = time.time() - time.mktime(time.strptime(last[:19], "%Y-%m-%d %H:%M:%S"))
            if age > 45 * 60:
                print(f"SEARCH STALLED: last search log line {age / 60:.0f} min ago: {last}"); return
        except ValueError:
            pass
        try:
            r = remaining()
            new = r[~r.source_id.isin(seen)]
        except Exception as ex:  # file being rewritten
            new = []
        if len(new):
            print(f"NEW CANDIDATES ({len(new)}):")
            print(new[["rank", "source_id", "zone", "l", "b", "g_med", "tE", "u0", "fs", "amax", "dchi2", "n_vis", "colour_ok"]].round(2).to_string(index=False))
            SEEN.write_text("\n".join(str(s) for s in seen | set(new.source_id)))
            return
        time.sleep(600)


if __name__ == "__main__":
    main()
