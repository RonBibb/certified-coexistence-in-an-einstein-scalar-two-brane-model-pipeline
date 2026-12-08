"""Verify the frozen connection records and repeat their rational audit in a temporary copy."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ARCHIVE_SHA256 = "d72f08c5d7748c311b1c5413e19dcab78b4e384a50b56df9fca42b66190b92d1"
NAME = "PAIR_FOLD_CONNECTION_REVIEW.zip"
DEFAULT = Path(__file__).resolve().parents[1] / "data" / NAME


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, default=DEFAULT)
    archive = parser.parse_args().archive
    require(digest(archive.read_bytes()) == ARCHIVE_SHA256, "Archive digest mismatch")
    with ZipFile(archive) as bundle, tempfile.TemporaryDirectory() as directory:
        manifest = json.loads(bundle.read("PACKET_MANIFEST.json"))
        require(set(bundle.namelist()) == set(manifest) | {"PACKET_MANIFEST.json"}, "Archive inventory mismatch")
        for name, expected in manifest.items():
            require(digest(bundle.read(name)) == expected, f"Digest mismatch for {name}")
        bundle.extractall(directory)
        native = Path(directory) / "native"
        audit_path = native / "CONNECTION_AUDIT.json"
        expected_audit = json.loads(audit_path.read_bytes())
        accepted = native / "ACCEPTED_CONNECTION_RESULT.json"
        expected_rows = accepted.read_bytes()
        subprocess.run([sys.executable, "-I", str(native / "audit_connection_v6.py"), str(native)],
                       check=True, stdout=subprocess.DEVNULL)
        new_audit = json.loads(audit_path.read_bytes())
        for record in (expected_audit, new_audit):
            del record["audit_utc"]
        require(new_audit == expected_audit, "Rational audit results changed")
        require(expected_rows == accepted.read_bytes(), "Accepted records changed")
        rows = json.loads(expected_rows)["rows"]
        for row in rows:
            lo, hi = map(Fraction, row["R_A"]["exact"])
            require(-2201 < lo <= hi < -634, "Residual derivative outside displayed bounds")
            lo, hi = map(Fraction, row["positive_fold_factor"]["exact"])
            require(Fraction("1.734") < lo <= hi < Fraction("1.879"), "Slope factor outside displayed bounds")
            require(Fraction(row["y_floor"]) > Fraction("0.997"), "Profile floor outside displayed bound")
            require(Fraction(row["g_s"]["exact"][1]) < Fraction("-0.388"), "Event derivative exceeds bound")
        print(f"Verified {len(manifest)} archived files and {len(rows)} accepted whole launch intervals.")
        print("All rational audit results and article display inequalities agree.")


if __name__ == "__main__":
    main()
