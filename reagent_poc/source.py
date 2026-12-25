"""Reproducible access to the plate-resolved Roche v2.1 source snapshot."""

import hashlib
import io
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

import pyarrow.parquet as pq
from pyarrow import Table

SOURCE_URL = (
    "https://raw.githubusercontent.com/georg-wuitschik-Roche/zScore-App/"
    "2cec293e65bbfc0b3c6a1be4784eb7dc6fca6ee6/frontend/public/data/v2.1.parquet"
)
SOURCE_SHA256 = "d941aa215df81b8034fac16011cd18e90b90b5b18bcc2b32ea9762ac4d0ca809"
DEFAULT_SOURCE = (
    Path(__file__).resolve().parents[1] / "datasets/reagent_poc/roche-v2.1.parquet"
)


def _verify(blob: bytes) -> None:
    if hashlib.sha256(blob).hexdigest() != SOURCE_SHA256:
        raise ValueError(
            "Roche v2.1 checksum mismatch. Check the file against the pinned source."
        )


def fetch_source(path: Path = DEFAULT_SOURCE) -> Path:
    """Download once and install atomically after verifying the release checksum."""
    if path.exists():
        _verify(path.read_bytes())
        return path
    with urlopen(SOURCE_URL, timeout=45) as response:
        blob = response.read()
    _verify(blob)
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        temp_path = Path(temp.name)
    try:
        temp_path.write_bytes(blob)
        temp_path.replace(path)
    finally:
        temp_path.unlink(missing_ok=True)
    return path


def read_source(path: Path = DEFAULT_SOURCE) -> Table:
    """Read the verified snapshot locally. Network access is explicit via fetch."""
    if not path.is_file():
        raise ValueError(f"Missing {path}. Run 'python -m reagent_poc fetch' first.")
    blob = path.read_bytes()
    _verify(blob)
    return pq.read_table(io.BytesIO(blob))
