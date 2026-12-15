"""Run a field from a list of public MAST Roman WFI imaging dataset IDs."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
from importlib.metadata import version
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


def datasets(path):
    names = [line.partition("#")[0].strip() for line in path.read_text().splitlines()]
    names = [n for n in names if n]
    if not names or len(set(names)) != len(names):
        raise ValueError("Provide unique, nonempty MAST fileSetName values")
    for n in names:
        if not re.fullmatch(r"r[0-9]+_[0-9]+_wfi(0[1-9]|1[0-8])_f[0-9]{3}", n):
            raise ValueError(f"Invalid imaging detector dataset: {n}")
    return names


def reference(folder, cone):
    import pyvo

    dest = folder / "gaia.fits"
    if dest.exists():
        return
    ra, dec, radius = cone
    query = f"""SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,pmra_error,pmdec_error
    FROM gaia_dr3_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius}))=1
    AND ruwe<1.4 AND pmra IS NOT NULL AND pmdec IS NOT NULL AND phot_g_mean_mag>12"""
    table = (
        pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
        .search(query, maxrec=500000)
        .to_table()
    )
    if not 15 <= len(table) < 500000 or len(set(table["source_id"])) != len(table):
        raise ValueError("Check Gaia reference cone, duplicates or TAP row limit")
    table.meta.clear()
    table.meta["query"] = query
    tmp = folder / "gaia.tmp.fits"
    table.write(tmp, overwrite=True)
    tmp.replace(dest)


def calibrate(names, bands):
    from config import BASE, WORKERS, calibrated, save
    from stage import process

    for b in bands:
        for sub in ["stage2", "receipts", "background", "catalogs", "logs"]:
            (BASE / b / sub).mkdir(exist_ok=True, parents=True)
    pending = []
    done = Counter()
    for n in names:
        b = n.split("_")[-1].upper()
        if (BASE / b / "receipts" / (n + ".json")).exists():
            calibrated(n)
            done[b] += 1
        else:
            pending.append(n)
    for attempt in range(1, 4):
        if not pending:
            return
        failures = {}
        with ProcessPoolExecutor(WORKERS) as pool:
            jobs = {pool.submit(process, n + "_uncal.asdf"): n for n in pending}
            for job in as_completed(jobs):
                n = jobs[job]
                try:
                    job.result()
                    calibrated(n)
                except Exception as exc:
                    failures[n] = repr(exc)
                else:
                    done[n.split("_")[-1].upper()] += 1
                save(
                    BASE / "calibration.json",
                    dict(completed=done, attempt=attempt, errors=failures),
                )
        pending = list(failures)
        if pending and attempt < 3:
            time.sleep(30 * attempt)
    if pending:
        raise RuntimeError(
            f"{len(pending)} failed, see calibration.json and detector logs"
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ids", type=Path, help="One fileSetName per line")
    p.add_argument("output", type=Path, help="Dedicated run directory")
    p.add_argument(
        "--cone",
        type=float,
        nargs=3,
        required=True,
        metavar=("RA", "DEC", "RADIUS"),
        help="Gaia cone in degrees",
    )
    p.add_argument("--scale", type=float, default=0.06, help="Arcsec per pixel")
    p.add_argument("--tiles", type=int, default=4, help="Tiles per axis")
    p.add_argument("--workers", type=int, default=2)
    p.add_argument(
        "--through",
        choices=["plan", "download", "calibrate", "grid", "export"],
        default="plan",
    )
    args = p.parse_args()
    ra, dec, radius = args.cone
    if not (
        0 <= ra < 360
        and -90 <= dec <= 90
        and 0 < radius <= 180
        and math.isfinite(args.scale)
        and args.scale > 0
        and min(args.tiles, args.workers) > 0
    ):
        p.error("Check cone, pixel scale, workers and tiles")
    if not __debug__ or version("romancal") != "1.2.0":
        p.error("Use romancal 1.2.0 without Python optimization")
    names = datasets(args.ids)
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ["WFI_RUN"] = str(out)
    os.environ.setdefault("CRDS_CONTEXT", "roman_0104.pmap")
    os.environ.update(
        CRDS_OBSERVATORY="roman",
        CRDS_SERVER_URL="https://roman-crds.stsci.edu",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        MPLBACKEND="Agg",
    )
    os.environ.setdefault("CRDS_PATH", str(Path.home() / ".cache/roman-crds"))
    os.environ["CRDS_PATH"] = str(Path(os.environ["CRDS_PATH"]).resolve())
    lock = (out / "run.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    settings = out / "settings.json"
    import json

    cfg = dict(
        ids=names,
        cone=args.cone,
        scale=args.scale,
        tiles=args.tiles,
        workers=args.workers,
        context=os.environ["CRDS_CONTEXT"],
        romancal=version("romancal"),
    )
    if settings.exists():
        if json.loads(settings.read_text()) != cfg:
            p.error("Settings changed. Use a new run directory.")
    else:
        if any(x != out / "run.lock" for x in out.iterdir()):
            p.error("Choose an empty output directory")
        settings.write_text(json.dumps(cfg, indent=2))
    from config import save
    from archive import inventory, fetch

    phase = "plan"
    try:
        files = inventory(names)
        bands = sorted(set(f["filters"] for f in files))
        print(
            Counter(f["filters"] for f in files),
            sum(f["size"] for f in files),
            "bytes",
            flush=True,
        )
        if args.through != "plan":
            phase = "download"
            save(out / "status.json", dict(phase=phase))
            fetch(files)
        if args.through in ("calibrate", "grid", "export"):
            phase = "calibrate"
            save(out / "status.json", dict(phase=phase))
            if not shutil.which(os.environ.get("SEXTRACTOR_EXECUTABLE", "sex")):
                raise RuntimeError("Set SEXTRACTOR_EXECUTABLE")
            reference(out, args.cone)
            calibrate(names, bands)
        if args.through in ("grid", "export"):
            phase = "grid"
            from mosaic import master

            ny, nx = master().array_shape
            if args.tiles > min(ny, nx):
                raise ValueError("Too many tiles")
            print(
                nx, ny, "pixels. Minimum FITS bytes per band", 24 * nx * ny, flush=True
            )
        if args.through == "export":
            for band in bands:
                for action in ("mosaic", "export"):
                    phase = f"{band} {action}"
                    save(out / "status.json", dict(phase=phase))
                    subprocess.run(
                        [
                            sys.executable,
                            "-u",
                            str(Path(__file__).with_name("mosaic.py")),
                            action,
                            band,
                        ],
                        check=True,
                    )
        save(out / "status.json", dict(phase="complete", through=args.through))
    except Exception as exc:
        save(out / "status.json", dict(phase="failed", stage=phase, error=repr(exc)))
        raise


if __name__ == "__main__":
    main()
