# Reproducing the original two-cell benchmark

Run the commands from the directory containing this file. The six modules used by the CT correction are included in `software/r103/`. Their upstream revision is `33c21a07e8e9d6eaa58d7b32d5f7d4ad62d292d3`.

## 1. Check the reported numbers

```sh
python3 verify_results.py
```

Python's standard library suffices. The command rebuilds all 176 summary rows from 1,584 case records and prints the combined results. Each row is checked against the registered panel, case identifier, region, direction and gap length. Each [case row](evidence/cases.csv) identifies a panel, a gap, an algorithm and the processing stage. RAW denotes the candidate before the final geometry check. ACCEPTED denotes the returned surface. The [summary](evidence/summary.csv) gives both stages at gap lengths 10, 20 and 30 and across all lengths. Each row in a gap supplies seven interior evaluation points.

The target count uses all planned points. Mean absolute error uses returned points with an eligible reference. Errors are radial distances in local voxels. For S018, a second metric compares each prediction with the withheld UCL mask. For S019, that second reference is the withheld CT-derived trace. Regions, directions and gap lengths overlap within a cell.

## 2. Run the tracker

The adapter needs NumPy. The flat-sheet example checks installation and the code path. To reproduce published measurements use the real-data commands below.

```sh
python3 software/h13.py --demo --method R103
```

From the repository root, Python applications can also run `from software.h13 import fill_gap`. A call such as `filled, status = fill_gap(ct, visible, 21, 41, method="R103")` returns a new array and the acceptance status. To check the import, input-grid validation and case pairing, run `python3 -m unittest discover -s tests` with NumPy installed.

The command line defaults to `GEOMETRY`, including when a scan is supplied. The Python function defaults to `R103`. For the same CT correction in both interfaces, pass `R103` explicitly.

For your own matching arrays, choose an unused output filename.

```sh
python3 software/h13.py --method R103 --ct cell.npy --visible chart.npy --gap 21 41 --out filled.npy
```

| Input | Contract |
| --- | --- |
| Scan | Normalized uint8 array of shape (128, 224, 128). The GEOMETRY variant ignores the scan. |
| Surface | Little-endian float32 array of shape (63, 9, 3). Coordinates are Z, Y, X. Z is fixed by column. Consecutive rows are three local Y indices apart in either direction. |
| Gap | The half-open interval [start, stop) contains 10, 20 or 30 entirely missing rows (NaN). At least 13 preceding rows and a visible row after the gap are required. All other positions must be finite. |
| Output | A completed chart or the original chart with the gap preserved when a geometry check rejects the prediction. The terminal prints the status. |

Use `--method GEOMETRY`, `--method R094` or `--method R103`. For comparison with another copy of the same core, `--core-dir` accepts a directory containing the pinned `r103/` package.

## 3. Rebuild from source scans

Panel A (S018) was verified on Linux with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0 and Pillow 13.0.0. To recreate this environment with Python 3.12, run the following commands.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 scipy==1.17.0 pillow==13.0.0
```

**UCL cell.** Obtain `data/cell_vol/` from the [pinned UCL workflow](https://github.com/MPJ-Imaging/battery_xct_workflows/tree/49f42311cbe3b74a2dcf492e5a632e1a395fbc36). The program checks the digests of all 100 source TIFFs, reconstructs the masks and CT crops, then checks the masked inputs and each algorithm's output. All 144 returned charts matched the archived arrays byte for byte, 48 per method.

```sh
python3 software/rebuild_panels.py --ucl-tiffs /path/to/battery_xct_workflows/data/cell_vol --method ALL
```

**18650 cell (S019).** Obtain the reconstructed RAW from the [Battery Imaging Library record](https://doi.org/10.5281/zenodo.17167559). The command accepts the 6,832,640,000-byte original or its exact 128-plane slab (byte-plane indices 1270–1397, counted from zero). The filename names 2,668 slices, while the byte count equals 2,669 blocks of 800 × 800 four-byte samples. The protocol interprets the chosen slab as contiguous little-endian float32. The extra block and the physical axial origin were unresolved. The scores use local coordinates. The current audit re-scored all archived predictions and reproduced the geometry-only baseline. A fresh prediction with R094 and R103 from this original RAW remains unverified. The program validates the four CT crops against their recorded hashes before running the predictors.

```sh
python3 software/rebuild_panels.py --bil-raw /path/to/20240604_d5_3917_AV_purp18650Li_overv_800x800x2668x32bit.raw --method ALL
```

`--method ALL` rebuilds all three H13 variants. The results table also includes classical controls. Their archived predictions were scored, including both graph paths. The published source-reconstruction command runs the H13 variants only. The [panel specification](evidence/panel_specification.json) records the geometry, source hashes and expected output hashes. A digest mismatch should be investigated before comparing results across numerical environments.

[Methods and references](SURFACE-103094_Research_Note_EN.pdf) · [CT sources and changes](DATA_LICENSES.md) · [Software credits](THIRD_PARTY.md)
