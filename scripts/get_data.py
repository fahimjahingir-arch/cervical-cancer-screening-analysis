"""Download the UCI Cervical Cancer (Risk Factors) dataset and verify its checksum.

Usage: python scripts/get_data.py [--out data/risk_factors_cervical_cancer.csv]

Fails loudly rather than analysing an unexpected file: if the checksum does not match, the
download is discarded. Run from the repository root.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import sys
import urllib.request
import zipfile
from pathlib import Path

URL = "https://archive.ics.uci.edu/static/public/383/cervical+cancer+risk+factors.zip"
MEMBER = "risk_factors_cervical_cancer.csv"
SHA256 = "8df193ad5c9ff4288fb4c401eef70dcd2cbda404ce7f82ac74c68cfc960ab063"
CITATION = ("Fernandes, K., Cardoso, J., & Fernandes, J. (2017). Cervical Cancer (Risk Factors) "
            "[Dataset]. UCI Machine Learning Repository. https://doi.org/10.24432/C5Z310 "
            "(CC BY 4.0)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("data") / MEMBER)
    ap.add_argument("--force", action="store_true", help="re-download even if the file exists")
    args = ap.parse_args()

    if args.out.exists() and not args.force:
        digest = hashlib.sha256(args.out.read_bytes()).hexdigest()
        if digest == SHA256:
            print(f"{args.out} already present and verified.")
            return 0
        print(f"{args.out} exists but its checksum is {digest}; re-downloading.", file=sys.stderr)

    print(f"Downloading {URL}")
    with urllib.request.urlopen(URL, timeout=120) as resp:
        blob = resp.read()
    try:
        data = zipfile.ZipFile(io.BytesIO(blob)).read(MEMBER)
    except (zipfile.BadZipFile, KeyError) as exc:
        print(f"Could not read {MEMBER} from the download: {exc}", file=sys.stderr)
        return 1

    digest = hashlib.sha256(data).hexdigest()
    if digest != SHA256:
        print(f"Checksum mismatch.\n  expected {SHA256}\n  got      {digest}\n"
              "The upstream file may have changed; not writing it.", file=sys.stderr)
        return 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes(data)
    print(f"Wrote {args.out} ({len(data):,} bytes, sha256 verified).")
    print("Data citation:", CITATION)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
