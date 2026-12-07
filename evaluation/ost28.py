"""Run the FoldBench v1.1 scoring actions on a pinned OpenStructure 2.8.0."""

import hashlib
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory


ORIGINAL_SHA256 = {
    "compare-ligand-structures": "e226a1906b9beee16b188f34f354c99dbd592710a5e1949ffab08e9b165c8116",
    "compare-structures": "6c18e0ae53fce2275199154fce1332c191b692c4227379ea92ca270ff3371596",
}


@lru_cache(maxsize=None)
def _check_version(executable):
    version = subprocess.check_output([executable, "--version"], text=True).strip()
    if version != "OpenStructure 2.8.0":
        raise ValueError(f"FoldBench v1.1 requires OpenStructure 2.8.0. Found {version!r}")


@lru_cache(maxsize=None)
def _patched_action(executable, action, cache):
    filename = f"ost-{action}"
    source = Path(executable).parent.parent / "libexec" / "openstructure" / filename
    patch = Path(__file__).with_name("patches") / f"{filename}.patch"
    original_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    if original_hash != ORIGINAL_SHA256[action]:
        raise ValueError(f"Unexpected OpenStructure action source for {action}: {source}")
    patch_hash = hashlib.sha256(patch.read_bytes()).hexdigest()
    directory = Path(cache) / f".ost28-{patch_hash}"
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / filename
    if not destination.is_file():
        with TemporaryDirectory(dir=directory) as temporary:
            staged = Path(temporary) / filename
            with patch.open("rb") as changes:
                subprocess.run(
                    ["patch", "--batch", "--fuzz=0", "-o", str(staged), str(source)],
                    stdin=changes, check=True, capture_output=True,
                )
            os.replace(staged, destination)
    return str(destination)


def ost_command(mode, cache):
    executable = shutil.which(os.environ.get("FOLDBENCH_OST", "ost"))
    if executable is None:
        raise FileNotFoundError("Set FOLDBENCH_OST or activate the OpenStructure 2.8.0 environment")
    executable = str(Path(executable).resolve())
    _check_version(executable)
    if mode == "structure":
        return [executable, "compare-structures"]
    action = "compare-ligand-structures" if mode == "ligand" else "compare-structures"
    return [executable, _patched_action(executable, action, str(Path(cache).resolve()))]
