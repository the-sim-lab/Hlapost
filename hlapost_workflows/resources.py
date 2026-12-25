"""Resolve bundled inputs for both a checkout and an installed wheel."""
import hashlib
import os
from pathlib import Path
import tempfile
import zipfile

from .digests import SHA256

HERE = Path(__file__).resolve().parent
ASSETS = HERE / "references"
if not ASSETS.is_dir():  # The original repository layout keeps references in the root.
    ASSETS = HERE.parent / "references"


def _valid(path, digest):
    return path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == digest


def reference_dir():
    """Use explicit external inputs as-is, or atomically unpack verified built-in data."""
    override = os.environ.get("HLAPOST_REFERENCE_DIR")
    if override:
        return Path(override).expanduser().resolve()
    cache = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
    dest = cache / "hlapost" / ("3.46.0-" + hashlib.sha256(
        "".join(SHA256.values()).encode()).hexdigest()[:12])
    dest.mkdir(exist_ok=True, parents=True)
    for name, digest in SHA256.items():
        target = dest / name
        if _valid(target, digest):
            continue
        if name == "hla_nuc.fasta":
            with zipfile.ZipFile(ASSETS / (name + ".zip")) as archive:
                data = archive.read(name)
        else:
            data = (ASSETS / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch in bundled reference {name}")
        with tempfile.TemporaryDirectory(dir=dest) as tmp:
            staged = Path(tmp) / name
            staged.write_bytes(data)
            staged.replace(target)
    return dest.resolve()


if __name__ == "__main__":
    print(reference_dir())
