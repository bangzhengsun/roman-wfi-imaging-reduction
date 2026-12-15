"""Offline tests. Run python -m unittest discover -s field."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import subprocess
import sys
from run import datasets

NAME = "r0104207001001022001_0001_wfi01_f062"


class FieldTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.ids = self.root / "ids"
        self.ids.write_text(NAME + " # WFI01\n")

    def test_ids(self):
        self.assertEqual(datasets(self.ids), [NAME])
        for invalid in (
            "",
            NAME + "\n" + NAME,
            "../" + NAME,
            NAME.replace("f062", "grism"),
        ):
            self.ids.write_text(invalid)
            with self.assertRaises(ValueError):
                datasets(self.ids)

    def test_lock_settings(self):
        out = self.root / "out"
        out.mkdir()
        (out / "settings.json").write_text("{}")
        r = subprocess.run(
            [
                sys.executable,
                str(Path(__file__).with_name("run.py")),
                str(self.ids),
                str(out),
                "--cone",
                "268",
                "64",
                "1",
            ],
            capture_output=True,
            text=True,
        )
        self.assertIn("Settings changed", r.stderr)
        self.assertEqual(r.returncode, 2)

    def test_resume_and_digest(self):
        (self.root / "settings.json").write_text(
            json.dumps(dict(workers=1, scale=0.06, tiles=2))
        )
        with patch.dict(
            os.environ, WFI_RUN=str(self.root), CRDS_CONTEXT="roman_0104.pmap"
        ), patch.dict(sys.modules):
            import archive

            name = NAME + "_uncal.asdf"
            product = dict(
                filename=name,
                dataset=NAME,
                filters="F062",
                access="PUBLIC",
                size=8,
                file_suffix="_uncal",
                jdaviz_uri="mast:ROMAN/product/" + name,
            )
            with patch.object(archive.requests, "post") as post:
                post.return_value.json.return_value = {"products": [product]}
                files = archive.inventory([NAME])
                self.assertEqual(archive.inventory([NAME]), files)
                post.assert_called_once()
            (self.root / "uncal").mkdir()
            dest = self.root / "uncal" / name
            dest.with_suffix(".asdf.part").write_bytes(b"#ASDF")
            with patch.object(archive, "session") as session:
                response = session.return_value.get.return_value.__enter__.return_value
                response.status_code = 206
                response.headers = {"Content-Range": "bytes 5-7/8"}
                response.iter_content.return_value = [b"abc"]
                archive.fetch(files)
                self.assertEqual(
                    session.return_value.get.call_args.kwargs["headers"],
                    {"Range": "bytes=5-"},
                )
                self.assertEqual(dest.read_bytes(), b"#ASDFabc")
                archive.fetch(files)
                session.return_value.get.assert_called_once()
                dest.write_bytes(b"#ASDFxyz")
                with self.assertRaises(ValueError):
                    archive.fetch(files)

    def test_common_grid(self):
        import gwcs
        import numpy as np
        from astropy.modeling.models import Pix2Sky_TAN
        from astropy.coordinates import ICRS
        from gwcs.coordinate_frames import Frame2D, CelestialFrame

        (self.root / "settings.json").write_text(
            json.dumps(dict(workers=1, scale=0.06, tiles=2))
        )
        (self.root / "manifest.json").write_text('{"files":[]}')
        with patch.dict(
            os.environ, WFI_RUN=str(self.root), CRDS_CONTEXT="roman_0104.pmap"
        ), patch.dict(sys.modules):
            import mosaic

            transform = gwcs.FITSImagingWCSTransform(
                Pix2Sky_TAN(),
                crpix=[50, 40],
                crval=[268, 64.66],
                cdelt=[0.06 / 3600] * 2,
                pc=[[-1.0, 0.0], [0.0, 1.0]],
            )
            w = gwcs.WCS(
                [
                    (Frame2D(name="detector"), transform),
                    (CelestialFrame(reference_frame=ICRS(), name="world"), None),
                ]
            )
            w.pixel_shape = (101, 81)
            seen = np.zeros(w.array_shape, dtype=int)
            names = set()
            for name, x, y, r, t in mosaic.tiles(w, 12):
                names.add(name)
                seen[y:t, x:r] += 1
            self.assertEqual(len(names), 144)
            self.assertTrue(np.all(seen == 1))
            mosaic.subgrid(w, 21, 35, 37, 18)
            a, b = [mosaic.header_for(w, band) for band in ("F062", "F146")]
            self.assertEqual(mosaic.WCS(a).to_header(), mosaic.WCS(b).to_header())
            self.assertLess(a["WCSERR"], 0.01)
