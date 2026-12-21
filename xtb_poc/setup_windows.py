"""Install the pinned official Windows x64 release into the pilot only."""

import hashlib
import io
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile

_NAME = "xtb-6.8.0-windows-x86_64-openblas.zip"
_URL = f"https://github.com/grimme-lab/xtb/releases/download/v6.8.0/{_NAME}"
_ARCHIVE = "abd7f74d60908925a7e88a030f83d448253ff4e087451f9b13aeda755eb7b98d"
_EXE = "9e825df458f43e2bb4b48a58a269cc6c40d2228ecc127eb23bd7b87373c8c0a1"


def install(folder: Path) -> Path:
    """Verify before extraction and never overwrite an existing stage."""
    relative = Path("stage/bin/xtb.exe")
    if not (folder / "stage").exists():
        folder.mkdir(parents=True, exist_ok=True)
        with urlopen(_URL, timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != _ARCHIVE:
            raise RuntimeError("Archive checksum mismatch.")
        with TemporaryDirectory(dir=folder) as temp, ZipFile(io.BytesIO(data)) as archive:
            archive.extractall(temp)
            (Path(temp) / "stage").rename(folder / "stage")
    exe = folder / relative
    if not exe.is_file() or hashlib.sha256(exe.read_bytes()).hexdigest() != _EXE:
        raise RuntimeError("Unexpected local installation. Check .runtime/stage.")
    return exe


if __name__ == "__main__":
    if os.name != "nt":
        raise SystemExit("Use the native xTB distribution and set XTB_EXE on this platform.")
    print(install(Path(__file__).parent / ".runtime"))
