# Roman WFI imaging reduction

Reduce public Roman WFI imaging exposures from MAST `uncal` ASDF files to aligned, background-subtracted frames and north-up FITS mosaics. The field runner uses **romancal 1.2.0** and defaults to **roman_0104.pmap** and **0.06 arcsec/pixel**. It builds one TAN grid across the selected filters. Coverage can differ by band.

- [Field runner](field/run.py) — public imaging data, Gaia DR3 and tiled drizzle on Linux.
- [Original staged procedure](#original-i-sim-procedure) — separate Roman I-Sim F106 research templates and historical validation.
- [Original 1.1.0 checkout](https://github.com/bangzhengsun/roman-wfi-imaging-reduction/tree/b15955cefc7673828e2169379c013b33359c1515) — use a separate environment and output directory for historical runs.

This research workflow supports imaging only. Inspect the astrometry, background and weight maps before using a product for science.

## Install

Run from the repository root. Install SExtractor separately, including its executable. The field runner uses the configuration in [sextractor/config](sextractor/config).

```bash
conda create -n roman12 python=3.12 pip
conda activate roman12
python -m pip install -r requirements.txt
python -m pip check
source procedure/roman_env.sh
export SEXTRACTOR_EXECUTABLE="$(command -v sex || command -v source-extractor)"
test -x "$SEXTRACTOR_EXECUTABLE"
python -m unittest discover -s field
```

Use a dedicated Roman CRDS cache. The default is `$HOME/.cache/roman-crds`. Set `CRDS_PATH` and `CRDS_CONTEXT` before sourcing the script to override them. The full snapshot and simulation notes document the older environment.

## Run a field

Prepare a text file with one public MAST Roman WFI detector `fileSetName` per line, without the `_uncal.asdf` suffix. Include all filters in this file before starting. The runner resolves these IDs into products. Selection of the sky footprint and exposures remains under your control.

This example uses three F062 detector records near NEXUS to illustrate the commands. It samples a single detector in three exposures. Choose overlapping exposures for outlier rejection and include every detector you want in the final field.

```bash
mkdir -p field-runs
cat > field-runs/example.txt <<'IDS'
r0104201002001004001_0001_wfi01_f062
r0104202002001004001_0001_wfi01_f062
r0104203002001004001_0001_wfi01_f062
IDS
args=(field-runs/example.txt field-runs/example --cone 268 64.66 1.25
      --scale 0.06 --tiles 4 --workers 2)
python field/run.py "${args[@]}"                  # MAST inventory and raw bytes only
python field/run.py "${args[@]}" --through grid   # download, calibrate, show dimensions
python field/run.py "${args[@]}" --through export # resume, drizzle and verify FITS
```

`--cone` gives the Gaia center (ICRS RA and Dec) and radius in degrees. Cover all detector centers with at least 0.13 degrees of margin. It does not crop the mosaic. `--scale` is in arcsec/pixel. `--tiles N` splits each axis into N parts. `--workers` sets the download thread count and calibration process count. The stages run sequentially. Use `--through download` or `--through calibrate` for intermediate stops.

**Check capacity before export.** The runner prints a lower bound of 24 bytes per grid pixel per band for six float32 FITS planes. Allow extra space for raw and calibrated frames, CRDS, ASDF tiles, scratch files and outlier detection. A 103775 × 91724 grid needs about 228 GB per band for FITS alone. Tiling reduces resampling memory. Outlier detection still works on the whole band.

### Processing and quality checks

1. MAST product lookup checks public access, dataset, filter, URI and length. HTTP downloads resume from partial files. Local SHA-256 receipts detect later changes. They are computed locally and do not authenticate the archive.
2. ExposurePipeline uses the selected CRDS context. The runner skips the pipeline catalog and alignment steps, checks flat-field and photometry completion, then runs FluxStep once.
3. SExtractor centroids are converted to zero-based pixels. An IRSA Gaia DR3 cone query selects sources with RUWE below 1.4, G above 12 and measured proper motions. Positions are propagated linearly to each exposure epoch. The model omits parallax and perspective acceleration. A general TweakReg fit requires at least 15 unique matches within 100 mas after fitting. These residuals describe the fitted stars.
4. Source masking and sigma-clipped background estimation precede ASDF round-trip checks. Inspect extended galaxies for oversubtraction. Background uncertainty is not propagated.
5. Each exposure groups its detectors for outlier rejection. Each band uses the same grid, square drizzle kernel, pixfrac 1 and inverse-variance weighting. Subgrid sky coordinates must agree within 0.01 mas. FITS WCS round-trip error must stay below 0.01 pixel.

### Outputs and recovery

| Path under the run directory | Contents |
| --- | --- |
| `settings.json`, `manifest.json`, `status.json`, `calibration.json` | Configuration, selected products, last requested stage and calibration counts |
| `uncal/`, `receipts/`, `gaia.fits`, `grid.asdf` | Raw frames, local digests, Gaia catalog and common WCS |
| `FILTER/{logs,catalogs,background,stage2,receipts}/` | Detector logs, matches, background maps, calibrated frames and diagnostics |
| `FILTER/mosaic/` | ASDF tiles, SCI, ERR, WHT, VAR_POISSON, VAR_RNOISE and VAR_FLAT FITS, overview and `qa.json` |

Repeat the same command with the same directory to resume. A run lock prevents concurrent writers. Use a fresh directory if inputs, context, settings or code change. Keep the directory in place because associations use absolute paths. Run Python with assertions enabled. Each detector gets up to three calibration attempts. Investigate `.FAILED` files and logs before retrying. A successful plan or grid stage does not imply export has run.

New FITS files are read back and compared to assembled pixels. Reused files are checked for size, checksums and WCS. Read `invalid_sci_or_err_with_weight` in each QA report. Mask zero weights, nonfinite SCI or ERR and nonpositive ERR. The reported area is a nominal pixel-scale estimate.

### Field validation scope

A separate real F062 detector test started with a cached uncal file and Gaia catalog. Its calibrated science, error, DQ and Poisson variance arrays matched the original processing run pixel for pixel. The README sample IDs were checked against MAST. Starting with three previously calibrated F062 frames, a 2 × 2 tile run at 0.06 arcsec/pixel produced six verified FITS planes on a 9192 × 9041 grid. The maximum WCS round-trip error was 1.1e-7 pixel. Resampling emitted a variance square-root warning. All 55,183,493 positive-weight pixels had finite SCI and finite positive ERR. This small test does not establish full-field photometric accuracy or validate every filter.

## Original I-Sim procedure

The original workflow was adapted from Bangzheng Sun's JWST NIRCam pipeline (`bangzhengsun/sb_jwnrc_imaging_reduction_v3`). The original authors reported human review and assistance from Claude (Fable 5.1) in migration, tests and documentation. Those validation statements apply to the historical workflow. The field runner and this documentation were prepared with Codex assistance.

Earlier stages are research templates with explicit `/path/to/` placeholders, F106/72-frame assumptions and output conventions. Review each script's arguments and paths before execution. Search with `rg '/path/to|/opt/homebrew' procedure sextractor utilities`. Configure `roman_env.sh` with your cache. It defaults to `roman_0104.pmap` and the Roman CRDS server. Supply your own inputs and truth catalog. Never run the entire set blindly.

The final mosaic and FITS runners accept portable paths. Copy `procedure/` into your reduction root alongside `F106/stage2_flux/` (72 prepared ASDF images). From that root:

```bash
conda activate roman
bash procedure/SBWFI_16_do_mosaic.sh
bash procedure/SBWFI_16_do_mosaic.sh --run --in-memory
python procedure/SBWFI_17_asdf_to_fits.py \
  F106/stage3_60mas/Roman_ISim_F106_60mas_northup_coadd.asdf \
  --output-dir F106/stage3_60mas/fits
```

The first command is preflight only. Omit `--in-memory` for disk-backed inputs. Output arrays still require substantial RAM. Full 72-image peak RAM was estimated at 160–240 GiB, not measured. Allow 384–512 GiB headroom. Output is north-up, 0.06 arcsec/pixel, automatic footprint.

### I-Sim step map

| Step | Operation |
|---|---|
| 00 | Sort uncalibrated images and synchronize CRDS references |
| 01–06 | DQ initialization, saturation, reference pixels, dark decay, WFI18 transient, linearity |
| 07–11 | Ramp fit, dark current, WCS, PHOTOM metadata, flat field |
| 12 | Source catalog using SExtractor with a photutils comparison |
| 13 | Truth-reference astrometry |
| 14 | Per-detector 2D background subtraction |
| 15 | Flux conversion |
| 16 | Outlier rejection and drizzle mosaic |
| 17 | ASDF arrays to FITS with checked celestial WCS |

Historical numbering preserves the tested checkpoints. Future reductions should place FluxStep immediately after PHOTOM. Do not reinterpret or silently reorder existing checkpoints. SExtractor windowed coordinates are converted to zero-based exactly once.

### Historical I-Sim validation and limitations

All 72 frames completed astrometry, background subtraction and flux conversion in the original workflow. Actual outlier rejection plus drizzle succeeded for WFI01–05 (20 frames). Full 72-frame drizzling has not been executed. The subset FITS export passed exact pixel/checksum checks. Packaging changes have syntax validation only, not a fresh scientific run.

Large initial WCS offsets remain an unresolved simulation/reference compatibility issue. Existing background masks can subtract extended galaxy outskirts. Background-estimate uncertainties are not propagated. Flat variance is absent, and five covered subset mosaic pixels have invalid errors. Read the detailed docs before science use. No science data, reference cache, credentials or local run receipts are shipped.

## Collaboration and licensing

See CONTRIBUTING.md and UPLOAD.md. Original project code is licensed under the [BSD 3-Clause License](LICENSE), copyright 2026 Bangzheng Sun. Retain third-party notices in the SExtractor configuration resources. This repository does not grant licenses to upstream packages or data.
