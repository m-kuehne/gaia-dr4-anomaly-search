# Gaia DR4 anomaly hunt

Human + AI feedback loop on Gaia Data Release 4 (published 2026-12-02):
the PC runs queries/pipelines, Claude reviews candidates and diagnostics, decides the next run.

Goal: find variable or astrometric objects that the DPAC pipelines left
unclassified or mis-handled, vet them against known catalogues, and publish
short notes (RNAAS / arXiv) or a small catalogue.

## Setup

```powershell
py -3.12 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt --extra-index-url https://download.pytorch.org/whl/cu128
```

Hardware: i7-11700F, RTX 3060 Ti (8 GB). GPU-heavy runs are only started after the owner agrees.

## Layout

- `src/` – pipeline code
- `docs/dr4_notes.md` – what DR4 contains, what DPAC already did, caveats, access notes
- `data/` – local downloads (git-ignored)
