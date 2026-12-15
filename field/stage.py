from config import BASE, ROOT, save, read, CONTEXT
from pathlib import Path
from tempfile import TemporaryDirectory
import os, subprocess, numpy as np, traceback, shutil
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.stats import SigmaClip
from photutils.background import Background2D, MedianBackground
from photutils.segmentation import detect_threshold, detect_sources
from photutils.utils import circular_footprint
import roman_datamodels as rdm
from romancal.pipeline import ExposurePipeline
from romancal.flux import FluxStep
from romancal.lib.basic_utils import compute_var_rnoise
from romancal.tweakreg import TweakRegStep
from romancal.datamodels import ModelLibrary
from importlib.metadata import version
from contextlib import contextmanager
import copy

T = Table.read(BASE / "gaia.fits")
G = SkyCoord(T["ra"], T["dec"])
assert version("romancal") == "1.2.0" and os.environ["CRDS_CONTEXT"] == CONTEXT


def reference(center, epoch):
    s = T[center.separation(G).deg < 0.13]
    ra, dec, dt = s["ra"].value, s["dec"].value, epoch - s["ref_epoch"].value
    return Table(
        dict(
            RA=ra + s["pmra"].value * dt / 3.6e6 / np.cos(np.deg2rad(dec)),
            DEC=dec + s["pmdec"].value * dt / 3.6e6,
            source_id=s["source_id"],
        )
    )


def extract(m, bad, tmp):
    cfg = ROOT / "sextractor/config"
    fits.writeto(tmp / "s.fits", np.where(bad, 0, m.data))
    fits.writeto(
        tmp / "e.fits", np.where(bad, 1.0e30, np.asarray(m.err, dtype=np.float32))
    )
    (tmp / "params").write_text(
        "NUMBER\nXWIN_IMAGE\nYWIN_IMAGE\nFLUX_ISO\nFLUXERR_ISO\nMAGERR_ISO\nISOAREA_IMAGE\n"
    )
    subprocess.run(
        [
            os.environ.get("SEXTRACTOR_EXECUTABLE", "sex"),
            str(tmp / "s.fits"),
            "-c",
            "sex.sex",
            "-PARAMETERS_NAME",
            str(tmp / "params"),
            "-CATALOG_NAME",
            str(tmp / "cat"),
            "-WEIGHT_IMAGE",
            str(tmp / "e.fits"),
            "-DETECT_THRESH",
            "4",
            "-ANALYSIS_THRESH",
            "4",
            "-WEIGHT_THRESH",
            "1e20",
            "-MAG_ZEROPOINT",
            "21",
            "-PIXEL_SCALE",
            "0.11",
            "-CHECKIMAGE_TYPE",
            "NONE",
            "-VERBOSE_TYPE",
            "QUIET",
        ],
        cwd=cfg,
        check=True,
    )
    i, x, y, f, e, mag, a = np.loadtxt(tmp / "cat", ndmin=2).T
    x -= 1
    y -= 1
    h, w = bad.shape
    ok = (
        (x >= 10)
        & (x < w - 10)
        & (y >= 10)
        & (y < h - 10)
        & (f > 0)
        & (e > 0)
        & (mag <= 0.2)
        & (a >= 10)
    )
    ok[ok] = ~bad[np.rint(y[ok]).astype(int), np.rint(x[ok]).astype(int)]
    return Table(dict(id=i[ok].astype(int), x=x[ok], y=y[ok], flux=f[ok]))


def align(m, cat, ref, tmp, folder, stem):
    original = copy.deepcopy(m.meta.wcs)
    xy = folder / "catalogs" / (stem + "_xy.ecsv")
    cat.write(xy, overwrite=True)
    refpath = folder / "catalogs" / (stem + "_gaia.ecsv")
    ref[["RA", "DEC"]].write(refpath, overwrite=True)
    m.meta.source_catalog = {"tweakreg_catalog_name": str(xy)}
    lib = TweakRegStep.call(
        ModelLibrary([m]),
        save_results=False,
        abs_refcat=str(refpath),
        enforce_user_order=True,
        expand_refcat=False,
        minobj=10,
        use2dhist=False,
        fitgeometry="shift",
        separation=0.2,
        tolerance=0.1,
        searchrad=3.0,
        nclip=1,
        sigma=0.7,
        abs_minobj=15,
        abs_searchrad=1.0,
        abs_nclip=3,
        abs_sigma=3.0,
        abs_separation=0.5,
        abs_tolerance=0.15,
        abs_use2dhist=False,
        abs_fitgeometry="general",
        update_source_catalog_coordinates=False,
    )
    with lib:
        a = lib.borrow(0)
        assert a.meta.cal_step.tweakreg == "COMPLETE", str(
            a.meta.get("wcs_fit_results")
        )
        sky = SkyCoord(ref["RA"], ref["DEC"], unit="deg")

        def coords(w):
            return SkyCoord(*w(cat["x"], cat["y"]), unit="deg")

        after = coords(a.meta.wcs)
        idx, sep, _ = after.match_to_catalog_sky(sky)
        order = np.argsort(sep.mas)
        _, ii = np.unique(idx[order], return_index=True)
        j = order[ii]
        j = j[sep.mas[j] < 100]
        assert len(j) >= 15, len(j)
        before = coords(original)[j].separation(sky[idx[j]]).mas
        residual = sep.mas[j]
        Table(
            dict(
                source_id=ref["source_id"][idx[j]],
                id=cat["id"][j],
                before_mas=before,
                after_mas=residual,
            )
        ).write(folder / "catalogs" / (stem + "_matches.ecsv"), overwrite=True)
        info = dict(
            nmatch=len(j),
            before_mas=float(np.median(before)),
            after_mas=float(np.median(residual)),
            p90_mas=float(np.percentile(residual, 90)),
        )
        lib.shelve(a, 0)
    return a, info


def subtract(m, bad, tmp):
    mask = bad | (m.data == 0)
    est = np.where(mask, np.nan, m.data)
    clip = SigmaClip(3, maxiters=10)
    seg = detect_sources(
        est, detect_threshold(est, 3, mask=mask, sigma_clip=clip), 10, mask=mask
    )
    if seg is not None:
        mask |= seg.make_source_mask(footprint=circular_footprint(radius=10))
    bg = Background2D(
        est,
        (128, 128),
        filter_size=(5, 5),
        mask=mask,
        sigma_clip=clip,
        bkg_estimator=MedianBackground(),
        exclude_percentile=80,
    ).background.astype(m.data.dtype)
    assert np.isfinite(bg).all()
    fits.writeto(
        tmp / "background.fits",
        bg,
        header=fits.Header({"BUNIT": "MJy/sr"}),
        checksum=True,
    )
    m.data = m.data - bg
    return dict(
        background=float(np.median(bg)),
        masked=float(mask.mean()),
        residual=float(np.median(m.data[~mask])),
    )


@contextmanager
def log_to(path):
    import sys

    with path.open("a") as out:
        old = [os.dup(i) for i in (1, 2)]
        try:
            for i in (1, 2):
                os.dup2(out.fileno(), i)
            yield
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            for i, fd in enumerate(old, 1):
                os.dup2(fd, i)
                os.close(fd)


def process(name):
    stem = name.removesuffix("_uncal.asdf")
    folder = BASE / stem.split("_")[-1].upper()
    dest = folder / "stage2" / (stem + "_bkgsub.asdf")
    bg = folder / "background" / (stem + "_background.fits")
    receipt = folder / "receipts" / (stem + ".json")
    failed = receipt.with_suffix(".FAILED")
    raw = BASE / "uncal" / name
    if receipt.exists():
        info = read(receipt)
        assert dest.stat().st_size == info["bytes"] and bg.exists()
        return
    with log_to(folder / "logs" / (stem + ".log")), TemporaryDirectory(
        dir=folder
    ) as work:
        tmp = Path(work)
        try:
            assert shutil.disk_usage(folder).free > 2 * 2**30
            m, _, _ = ExposurePipeline.call(
                str(raw),
                save_results=False,
                output_dir=work,
                steps={"source_catalog": {"skip": True}, "tweakreg": {"skip": True}},
            )
            c = m.meta.cal_step
            print(dict(c), flush=True)
            assert (
                c.photom == c.flat_field == "COMPLETE" and c.get("flux") != "COMPLETE"
            )
            assert m.meta.instrument.optical_element == folder.name
            m = FluxStep.call(m, save_results=False)
            assert m.meta.cal_step.flux == "COMPLETE"
            epoch = float(Time(m.meta.exposure.start_time).jyear)
            assert np.isfinite(epoch)
            bad = (
                ~np.isfinite(m.data)
                | ~np.isfinite(m.err)
                | (m.err <= 0)
                | ((m.dq & 1) != 0)
            )
            cat = extract(m, bad, tmp)
            ref = reference(SkyCoord(*m.meta.wcs(2043.5, 2043.5), unit="deg"), epoch)
            m, info = align(m, cat, ref, tmp, folder, stem)
            info.update(subtract(m, bad, tmp))
            m.meta.filename = dest.name
            m.save(str(tmp / dest.name))
            with rdm.open(str(tmp / dest.name)) as check:
                assert all(
                    check.meta.cal_step[k] == "COMPLETE"
                    for k in ("photom", "flat_field", "flux", "tweakreg")
                )
                x = np.array([10.0, 2043.0, 4077.0])
                u, v = check.meta.wcs.invert(*check.meta.wcs(x, x[::-1]))
                err = float(np.max(np.hypot(u - x, v - x[::-1])))
                assert err < 0.01
                for key in (
                    "data",
                    "dq",
                    "err",
                    "var_poisson",
                    "var_flat",
                    "var_dark",
                    "var_rnoise",
                ):
                    assert hasattr(check, key) == hasattr(m, key), key
                    if key in ("var_dark", "var_flat", "var_rnoise") and not hasattr(
                        m, key
                    ):
                        continue
                    assert np.array_equal(check[key], m[key], equal_nan=True)
                assert np.array_equal(
                    compute_var_rnoise(check), compute_var_rnoise(m), equal_nan=True
                )
            (tmp / "background.fits").replace(bg)
            (tmp / dest.name).replace(dest)
            info.update(
                raw=name,
                reference="Gaia DR3",
                epoch=epoch,
                detected=len(cat),
                roundtrip=err,
                bytes=dest.stat().st_size,
                romancal=version("romancal"),
                context=os.environ["CRDS_CONTEXT"],
            )
            save(receipt, info)
            failed.unlink(missing_ok=True)
        except Exception:
            failed.write_text(traceback.format_exc())
            raise
