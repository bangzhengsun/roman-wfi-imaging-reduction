"""Build the common grid and process a single filter in a fresh interpreter."""
from config import BASE, ROOT, read, save, products, calibrated, SCALE, TILES
from collections import Counter

all_inputs = {p["dataset"]: p["filters"] for p in products()}
BANDS = sorted(set(all_inputs.values()))
from pathlib import Path
import os, sys, shutil, tempfile, copy
import asdf, numpy as np, roman_datamodels as rdm
from astropy.coordinates import SkyCoord
from romancal.associations.asn_from_list import asn_from_list
from romancal.resample.resample import make_output_wcs
from romancal.pipeline import MosaicPipeline

sys.path.insert(0, str(ROOT / "procedure"))
from SBWFI_16_mosaic import ExposureGroupedLibrary

grid = BASE / "grid.asdf"


def members(b):
    return [k for k, v in all_inputs.items() if v == b]


def library(bands, path, product):
    stems = [s for b in bands for s in members(b)]
    files = [str(calibrated(s)) for s in stems]
    groups = Counter(s.rsplit("_", 2)[0] for s in stems)
    assert all(1 <= n <= 18 for n in groups.values())
    assert len(set(files)) == len(stems)
    a = asn_from_list(files, product_name=product)
    for m in a["products"][0]["members"]:
        m["group_id"] = "_".join(Path(m["expname"]).name.split("_")[:2])
    path.write_text(a.dump()[1])
    lib = ExposureGroupedLibrary(str(path), on_disk=True)
    assert {k: len(g) for k, g in lib.group_indices.items()} == dict(groups)
    return lib


def master():
    if not grid.exists():
        lib = library(BANDS, BASE / "grid_asn.json", "grid")
        w, _, _ = make_output_wcs(lib, pscale=SCALE / 3600, rotation=0.0)
        ny, nx = w.array_shape
        w = subgrid(w, -2, -2, nx + 4, ny + 4)
        temp = grid.with_suffix(".tmp.asdf")
        asdf.AsdfFile({"wcs": w}).write_to(temp)
        temp.replace(grid)
    with asdf.open(grid) as af:
        w = copy.deepcopy(af["wcs"])
    # Align image center with the north-up TAN tangent point by padding only.
    w = center_grid(w)
    return w


def center_grid(w, write=True):
    ny, nx = w.array_shape
    dx, dy = map(
        int, np.rint(np.array([nx - 1, ny - 1]) - 2 * w.forward_transform.crpix.value)
    )
    if dx or dy:
        w = subgrid(w, -max(dx, 0), -max(dy, 0), nx + abs(dx), ny + abs(dy))
    ny, nx = w.array_shape
    x, y = (nx - 1) / 2, (ny - 1) / 2
    c = SkyCoord(*w(x, y), unit="deg")
    up = SkyCoord(*w(x, y + 1), unit="deg")
    assert (
        abs((c.position_angle(up).deg + 180) % 360 - 180) < 0.01
        and abs(c.separation(up).arcsec - SCALE) < 1e-5
    )
    if write and (dx or dy):
        assert not any((BASE / b / "mosaic" / "tiles.json").exists() for b in BANDS)
        temp = grid.with_suffix(".centered.asdf")
        asdf.AsdfFile({"wcs": w}).write_to(temp)
        temp.replace(grid)
    return w


from astropy.io import fits
from astropy.wcs import WCS
import gc

planes = dict(
    sci="data",
    err="err",
    wht="weight",
    var_poisson="var_poisson",
    var_rnoise="var_rnoise",
    var_flat="var_flat",
)


def subgrid(w, x, y, nx, ny):
    import gwcs
    from astropy.modeling.models import Pix2Sky_TAN

    m = w.forward_transform
    model = gwcs.FITSImagingWCSTransform(
        Pix2Sky_TAN(),
        crpix=m.crpix.value - [x, y],
        crval=m.crval.value,
        cdelt=m.cdelt.value,
        pc=m.pc.value,
    )
    t = gwcs.WCS([(w.input_frame, model), (w.output_frame, None)])
    t.bounding_box = ((-0.5, nx - 0.5), (-0.5, ny - 0.5))
    t.pixel_shape = (nx, ny)
    check_grid(t, w, x, y)
    return t


def check_grid(t, w, x, y):
    ny, nx = t.array_shape
    i, j = np.meshgrid(np.linspace(0, nx - 1, 9), np.linspace(0, ny - 1, 9))
    a = SkyCoord(*t(i, j, with_bounding_box=False), unit="deg")
    b = SkyCoord(*w(i + x, j + y, with_bounding_box=False), unit="deg")
    assert a.separation(b).mas.max() < 0.01


def tiles(w, n):
    ny, nx = w.array_shape
    for a in range(n):
        for b in range(n):
            yield f"tile{a}_{b}", nx * b // n, ny * a // n, nx * (b + 1) // n, ny * (
                a + 1
            ) // n


def mosaic(b, out, product, w):
    if (out / "tiles.json").exists():
        return
    assert shutil.disk_usage(out).free > w.array_shape[0] * w.array_shape[1] * 32
    ny, nx = w.array_shape
    with tempfile.TemporaryDirectory(dir=out) as work:
        os.chdir(work)
        tempfile.tempdir = work
        lib = library([b], out / (product + "_asn.json"), product)
        print(
            "outlier_detection", b, len(members(b)), len(lib.group_indices), flush=True
        )
        p = MosaicPipeline()
        p.on_disk = True
        p.output_dir = work
        od = p.outlier_detection
        od.in_memory = od.resample_on_skycell = False
        flagged = od.run(lib)
        bounds = []
        paths = []
        with flagged:
            for i, m in enumerate(flagged):
                assert m.meta.instrument.optical_element == b
                assert all(
                    m.meta.cal_step[k] == "COMPLETE"
                    for k in [
                        "photom",
                        "flat_field",
                        "flux",
                        "tweakreg",
                        "outlier_detection",
                    ]
                )
                x, y = w.invert(*m.meta.wcs.footprint().T, with_bounding_box=False)
                assert (
                    np.isfinite([x, y]).all()
                    and max(x) >= 0
                    and max(y) >= 0
                    and min(x) < nx
                    and min(y) < ny
                )
                bounds.append([min(x), min(y), max(x), max(y)])
                path = Path(work) / ("flagged_" + str(i) + ".asdf")
                m.save(str(path))
                paths.append(str(path))
                flagged.shelve(m, modify=False)
        assert len(paths) == len(members(b))
        allmembers = read(out / (product + "_asn.json"))["products"][0]["members"]
        records = []
        for name, x, y, right, top in tiles(w, TILES):
            ids = [
                i
                for i, (l, d, r, u) in enumerate(bounds)
                if r >= x - 64 and l < right + 64 and u >= y - 64 and d < top + 64
            ]
            if not ids:
                continue
            dest = out / (product + "_" + name + ".asdf")
            records.append(
                dict(path=str(dest), x=x, y=y, right=right, top=top, ids=ids)
            )
            if dest.exists():
                continue
            t = subgrid(w, x, y, right - x, top - y)
            wp = out / (name + "_wcs.asdf")
            asdf.AsdfFile({"wcs": t}).write_to(wp)
            a = asn_from_list(
                [paths[i] for i in ids], product_name=product + "_" + name
            )
            for member, i in zip(a["products"][0]["members"], ids):
                member["group_id"] = allmembers[i]["group_id"]
            ap = Path(work) / (name + "_asn.json")
            ap.write_text(a.dump()[1])
            sub = ExposureGroupedLibrary(str(ap), on_disk=True)
            step = MosaicPipeline().resample
            step.in_memory = step.resample_on_skycell = False
            step.output_wcs = str(wp)
            step.output_shape = [right - x, top - y]
            step.kernel = "square"
            step.pixfrac = 1.0
            step.weight_type = "ivm"
            step.include_var_flat = True
            print(name, len(ids), flush=True)
            model = step.run(sub)
            assert model.data.shape == (top - y, right - x)
            check_grid(model.meta.wcs, w, x, y)
            tmp = Path(work) / dest.name
            model.meta.filename = dest.name
            model.save(str(tmp))
            model.close()
            tmp.replace(dest)
            del model, step, sub
            gc.collect()
        assert records and set().union(*(set(r["ids"]) for r in records)) == set(
            range(len(paths))
        )
        save(out / "tiles.json", records)
        os.chdir(out)
        tempfile.tempdir = None


def header_for(w, b):
    ny, nx = w.array_shape
    m = w.forward_transform
    fw = WCS(naxis=2)
    fw.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    fw.wcs.crpix = m.crpix.value + 1
    fw.wcs.crval = m.crval.value
    fw.wcs.cdelt = m.cdelt.value
    fw.wcs.pc = m.pc.value
    h = fw.to_header()
    x, y = np.meshgrid(np.linspace(0, nx - 1, 43), np.linspace(0, ny - 1, 41))
    i, j = WCS(h).all_world2pix(*w(x, y), 0)
    err = float(np.hypot(x - i, y - j).max())
    assert err < 0.01, err
    h["WCSERR"] = err
    h["FILTER"] = b
    h["HISTORY"] = "Roman common TAN grid. Background uncertainty not propagated."
    return h


def export(b, out, product, w):
    from matplotlib import pyplot as plt

    ny, nx = w.array_shape
    records = read(out / "tiles.json")
    header = header_for(w, b)
    stats = []
    for r in records:
        with rdm.open(r["path"]) as m:
            assert (
                m.meta.instrument.optical_element == b
                and m.meta.cal_step.resample == "COMPLETE"
            )
            assert m.data.shape == (r["top"] - r["y"], r["right"] - r["x"])
            check_grid(m.meta.wcs, w, r["x"], r["y"])
    for suffix, key in planes.items():
        dest = out / (product + "_coadd_" + suffix + ".fits")
        receipt = dest.with_suffix(".json")
        if (
            receipt.exists()
            and dest.exists()
            and dest.stat().st_size == read(receipt)["bytes"]
        ):
            with fits.open(dest, checksum=True) as hd:
                assert hd[0].verify_checksum() == hd[0].verify_datasum() == 1
                assert hd[0].shape == (ny, nx)
                assert WCS(hd[0].header).to_header() == WCS(header).to_header()
            stats.append(read(receipt))
            continue
        with tempfile.TemporaryDirectory(dir=out) as d:
            arr = np.memmap(Path(d) / "plane", dtype=">f4", mode="w+", shape=(ny, nx))
            arr[:] = 0 if key == "weight" else np.nan
            for r in records:
                with rdm.open(r["path"]) as m:
                    arr[r["y"] : r["top"], r["x"] : r["right"]] = getattr(m, key)
            arr.flush()
            h = header.copy()
            h["EXTNAME"] = suffix.upper()
            if key != "weight":
                h["BUNIT"] = "MJy/sr" if key in ["data", "err"] else "(MJy/sr)^2"
            tmp = Path(d) / dest.name
            fits.writeto(tmp, arr, h, checksum=True)
            with fits.open(tmp, checksum=True) as hd:
                assert hd[0].verify_checksum() == hd[0].verify_datasum() == 1
                for j in range(0, ny, 128):
                    assert np.array_equal(
                        hd[0].data[j : j + 128], arr[j : j + 128], equal_nan=True
                    )
            del arr
            tmp.replace(dest)
        save(receipt, dict(path=str(dest), bytes=dest.stat().st_size))
        stats.append(read(receipt))
    sci, err, wt = [fits.getdata(s["path"], memmap=True) for s in stats[:3]]
    count = 0
    weighted = 0
    for j in range(0, ny, 128):
        sl = slice(j, j + 128)
        weighted += int(np.count_nonzero(wt[sl] > 0))
        count += int(
            np.count_nonzero(
                (wt[sl] > 0)
                & np.isfinite(sci[sl])
                & np.isfinite(err[sl])
                & (err[sl] > 0)
            )
        )
    assert count > 0
    stride = max(1, min(nx, ny) // 1600)
    sample = sci[::stride, ::stride]
    good = (wt[::stride, ::stride] > 0) & np.isfinite(sample)
    if good.any():
        lo, hi = np.percentile(sample[good], [5, 99.8])
        plt.imsave(
            out / "overview.png",
            sample,
            cmap="gray_r",
            origin="lower",
            vmin=lo,
            vmax=hi,
        )
    save(
        out / "qa.json",
        dict(
            input_files=len(members(b)),
            area_deg2=count * (SCALE / 3600) ** 2,
            weighted_pixels=weighted,
            invalid_sci_or_err_with_weight=weighted - count,
            shape=[int(ny), int(nx)],
            wcs_error_pix=header["WCSERR"],
            files=stats,
        ),
    )


if __name__ == "__main__":
    action, b = sys.argv[1:]
    assert b in BANDS
    out = BASE / b / "mosaic"
    out.mkdir(parents=True, exist_ok=True)
    product = f"{b}_northup"
    w = master()
    assert action in ("mosaic", "export")
    if action == "mosaic":
        mosaic(b, out, product, w)
    else:
        export(b, out, product, w)
