"""Shared settings. The runner exports absolute paths to worker processes."""
import os, json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so that science checks are enforced")

ROOT = Path(__file__).resolve().parents[1]
BASE = Path(os.environ["WFI_RUN"])
CONTEXT = os.environ["CRDS_CONTEXT"]


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2))
    tmp.replace(path)


settings = read(BASE / "settings.json")
SCALE = settings["scale"]
TILES = settings["tiles"]
WORKERS = settings["workers"]


def products():
    return read(BASE / "manifest.json")["files"]


def calibrated(stem):
    folder = BASE / stem.split("_")[-1].upper()
    info = read(folder / "receipts" / (stem + ".json"))
    f = folder / "stage2" / (stem + "_bkgsub.asdf")
    assert f.stat().st_size == info["bytes"] and info["raw"] == stem + "_uncal.asdf"
    assert info["reference"] == "Gaia DR3" and info["nmatch"] >= 15
    assert info["context"] == CONTEXT and info["romancal"] == "1.2.0"
    assert (folder / "background" / (stem + "_background.fits")).exists()
    assert not (folder / "receipts" / (stem + ".FAILED")).exists()
    return f
