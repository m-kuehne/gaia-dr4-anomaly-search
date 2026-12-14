"""Download small Gaia DR4 bulk products (non-single stars, black holes) in full to data/ext/nss/<Product>/.

usage: python src/nss_download.py Non-single_stars/NssTwoBodyOrbit [more products ...]
Skips files already present with the right size; 8 parallel downloads."""
from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

ROOT = Path(__file__).parent.parent
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"


def get(product: str, rel: str, size: int) -> int:
    out = ROOT / "data" / "ext" / "nss" / product.split("/")[-1] / Path(rel).name
    if out.exists() and out.stat().st_size == size:
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(3):
        try:
            r = requests.get(CDN + product + "/" + rel.lstrip("./"), timeout=300)
            r.raise_for_status()
            tmp = out.with_suffix(".part")
            tmp.write_bytes(r.content)
            tmp.replace(out)
            return 1
        except requests.RequestException:
            continue
    print("FAILED", rel, flush=True)
    return 0


def main():
    for product in sys.argv[1:]:
        lst = requests.get(CDN + product + "/_data_file_sizes.txt", timeout=120).text.split("\n")
        items = [(ln.split("\t")[0], int(ln.split("\t")[1])) for ln in lst if "\t" in ln]
        with ThreadPoolExecutor(8) as ex:
            n = sum(ex.map(lambda it: get(product, *it), items))
        print(f"{product}: {n} new of {len(items)} files", flush=True)


if __name__ == "__main__":
    main()
