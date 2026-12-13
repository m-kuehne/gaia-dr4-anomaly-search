"""Thin helpers around the ESA Gaia archive (TAP + DataLink) for DR4."""
from __future__ import annotations

import time

from astroquery.gaia import Gaia

DR4 = "gaiadr4"


def query(adql: str, async_job: bool = False, retries: int = 3):
    """Run an ADQL query and return an astropy Table. Retries on transient errors."""
    for attempt in range(retries):
        try:
            job = Gaia.launch_job_async(adql) if async_job else Gaia.launch_job(adql)
            return job.get_results()
        except Exception:  # archive is flaky right after release
            if attempt == retries - 1:
                raise
            time.sleep(10 * (attempt + 1))


def epoch_photometry(source_ids, retries: int = 3):
    """Fetch DR4 epoch photometry via DataLink. Returns {key: astropy Table}."""
    for attempt in range(retries):
        try:
            d = Gaia.load_data(
                ids=list(source_ids),
                data_release="Gaia DR4",
                retrieval_type="EPOCH_PHOTOMETRY",
                data_structure="INDIVIDUAL",
                format="votable",
                valid_data=False,  # keep rejected epochs; filter ourselves
            )
            return {k: v[0].to_table() for k, v in d.items()}
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(10 * (attempt + 1))
