# SURFACE-103094 · CT-guided electrode surface completion

The scan is intact. Part of the line marking a battery electrode is missing. Can the software pick up the same electrode on the other side of the gap?

R094 and R103 began with a similar problem in rolled papyrus, where a trace can jump from one layer to the next. Here, SURFACE extends the last 13 traced rows of an electrode. R094 or R103 then uses the X-ray CT image to adjust that prediction.

![A real UCL profile showing the withheld electrode trace, the geometry-only prediction and the CT-corrected prediction](evidence/profile.png)

*One column from the first UCL region, with 30 rows withheld. Shading marks the missing trace. R103 could still use the CT. The lower plot shows radial error against the withheld mask. Source data and masking recipe by Jones et al.*

## What did CT correction add?

The test hides 10, 20 or 30 rows of an existing trace on two cells. The CT images stay available throughout. The table counts planned gap points within two radial voxels of a CT-derived reference. A missing prediction counts as a miss.

| Prediction | UCL cell · 48 gaps | 18650 cell · 24 gaps |
| --- | ---: | ---: |
| Geometry alone | 4,781 / 6,720 | 2,690 / 3,360 |
| Geometry + R094 | 6,720 / 6,720 | 3,360 / 3,360 |
| Geometry + R103 | 6,720 / 6,720 | 3,360 / 3,360 |

On the UCL cell, the Sato-weighted path lay closer to the withheld mask at the 6,300 points it shared with H13 + R103. On the 18650 cell, cubic interpolation and an intensity-weighted path also achieved 3,360/3,360. The test does not establish accuracy on natural gaps.

## When should the tracker leave a gap open?

In a follow-up on synthetic electrodes, checking H13 + R103 against the two neighboring layers reduced false joins from 19 to 8 among 60 terminated traces. The same check reduced returned surfaces from 41 to 33 among 60 visible, continuous traces. With the same check, cubic interpolation returned 34 continuous traces and made 9 false joins. [Experimental results, case tables and runnable comparison](evidence/continuity/README.md)

[original two-cell benchmark (0.1.0)](https://github.com/kljnepk/surface-103094/tree/432a71aa12858f940cd8fa7686e4fbc7c7f96288) · [continuity experiments and replay (0.2.0)](https://github.com/kljnepk/surface-103094/tree/38ea6ceecc26bdca5810f1aadeaf868f27d1d206)

## Wider gaps on a third cell

The wide-gap benchmark covers 72 masked charts from three axial windows of one 21700 cell. It compares 13 methods at widths of up to 33 sampled columns and gaps of up to 40 rows. On the two outer windows at the largest size, both H13 + R103 and the bidirectional R103 blend returned all 8 charts and located 9,858 of 9,920 planned points within two radial voxels of the CT-derived reference. On their shared 9,858 scored points, the blend reduced mean absolute radial error from 0.2304 to 0.1638 local voxels. [Case tables, classical controls and verification](evidence/wide_gaps/README.md)

Run `python3 -B -m software.verify_wide_gaps` to check the published measurements and their aggregation. The [public tracker](software/h13.py) accepts nine columns and gaps of 10, 20 or 30 rows. It cannot regenerate the 33-column, 40-row predictions from the raw scan.

## Verify the original two-cell benchmark

```sh
python3 verify_results.py
```

[Four-page research note](SURFACE-103094_Research_Note_EN.pdf) · [Run the tracker and reproduce the panels](REPRODUCING.md) · [Case data](evidence/cases.csv)

## Software and data terms

**This checkout.** [License 1.2](LICENSE.txt) permits noncommercial use of the covered software free of charge with attribution. Commercial use requires a separate paid agreement negotiated and signed with Piotr Wyszyński in advance. The software license grants no patent rights.

| Archived release | Software license supplied |
| --- | --- |
| [v0.3.0](https://github.com/kljnepk/surface-103094/blob/v0.3.0/LICENSE.txt) and [v0.2.1](https://github.com/kljnepk/surface-103094/blob/v0.2.1/LICENSE.txt) | SURFACE-103094 version 1.1 |
| [v0.2.0](https://github.com/kljnepk/surface-103094/blob/v0.2.0/LICENSE.txt) and [v0.1.0](https://github.com/kljnepk/surface-103094/blob/v0.1.0/LICENSE.txt) | SURFACE-103094 version 1.0 |

Earlier distributions retain their original terms. [CT data and figure credits](DATA_LICENSES.md) · [Component terms](THIRD_PARTY.md) · [Citation](CITATION.cff)

For research and licensing inquiries, email [kolejnaepoka@proton.me](mailto:kolejnaepoka@proton.me). Please describe the tracing problem without attaching scans or confidential information.
