# Wide masked gaps on the 21700_02 cell

How well do the electrode trackers extend across more missing rows and a wider axial region? This benchmark withholds 20 or 40 rows across charts of 9, 17 or 33 sampled columns. It uses four sectors in each of three axial windows of one reconstructed 21700 cell, for 72 masked charts. Each chart is evaluated with 13 methods, three tile layouts and two processing stages.

## Source and coordinate system

The Battery Imaging Library deposit identifies a 6,832,640,000-byte reconstructed file with MD5 `113ee4ee66d53966ce5d2fc633367e7b`. The source audit on the original file matched that MD5 and obtained SHA-256 `bfb25a972346de5e6bcf04df5269872bebd8ec92da12179964b4f4085cd6920f`. The filename labels 2,668 planes. The file comprises 2,669 contiguous blocks of 800 × 800 × 4 bytes, with identical first and second blocks. The protocol reads little-endian float32 and uses zero-based raw block indices. Physical Z origin, direction and spacing remain unresolved for this file. [Dataset and attribution](../../DATA_LICENSES.md#battery-imaging-library--reconstructed-21700-li-ion-volume)

| Window | Raw block interval [start, stop) | Run | Cases |
| --- | ---: | --- | ---: |
| Z0667 | [603, 731) | S034B | 24 |
| Z1334 | [1270, 1398) | S031 | 24 |
| Z2001 | [1937, 2065) | S034B | 24 |

S031 transferred a fixed tile protocol to the third specimen. S034B applied it at two additional windows specified before reconstruction. Guides were picked from each central preview and targets were derived from the reconstructed CT. Only the gap in the input trace was masked. The scan stayed visible to the CT-guided algorithms. Widths and gap lengths are nested, and the sectors and windows share one specimen. Independent expert traces and naturally occurring gaps remain outside the experiment.

## Coverage and radial error

The five classical controls are linear interpolation, PCHIP, cubic splines and minimum-cost paths weighted by intensity or Sato response. The remaining methods use the SURFACE geometry or CT corrections. The layout identifiers describe ownership or blending of overlapping tiles. Each layout applies the same assembly rules across methods. `RAW` records candidates before geometry checks. `ACCEPTED` records the resulting charts after these checks.

Full means every missing chart column was returned. Scoring uses only the interior columns. The denominator for the two-voxel hit count is all planned stations, so locations with missing predictions or uncertain reference count toward the denominator. The missing column in the table counts eligible stations without a prediction. Proxy MAE is the mean absolute radial error in local voxels on eligible returned stations.

The table gives the widest, longest gap in both outer windows, using the accepted `GRID4_BLEND` layout. There are 9,858 eligible stations among 9,920 planned.

| Method | Full charts | Within 2 / planned | Missing | Proxy MAE |
| --- | ---: | ---: | ---: | ---: |
| H13_R103 | 8/8 | 9,858/9,920 | 0 | 0.2304 |
| BI_BLEND_R094 | 8/8 | 9,858/9,920 | 0 | 0.2069 |
| BI_BLEND_R103 | 8/8 | 9,858/9,920 | 0 | 0.1638 |
| BI_REFINE_R103 | 8/8 | 9,858/9,920 | 0 | 0.1642 |
| CUBIC | 7/8 | 7,553/9,920 | 1,209 | 1.0084 |
| MCP_SATO | 5/8 | 7,399/9,920 | 1,317 | 1.0452 |

To compare errors directly, use the same eligible stations returned by both methods. On 8,649 shared stations for cubic splines, the two MAEs were 0.1662 for the R103 blend and 1.0084 for cubic. On 8,541 shared stations for the Sato-weighted path, they were 0.1635 and 1.0452. The R103 blend lowered MAE relative to forward H13 + R103 in each window at this width and gap length. The extra refinement changed the blend's MAE slightly, lowering it from 0.1585 to 0.1577 at Z0667 and raising it from 0.1690 to 0.1705 at Z2001. These comparisons measure agreement with the CT-derived reference under the specified masking and chart layout.

## Verify the published tables

Run from the repository root with Python 3.12. The standard library suffices.

```sh
python3 -B -m software.verify_wide_gaps
```

[Case measurements](cases.csv) provide the complete method, layout and stage matrix. [Summary rows](summary.csv) aggregate scores from each window and the combined outer windows. [Paired measurements](paired.csv) give the sample count and error totals on common support for the R103 blend and five comparisons under `GRID4_BLEND / ACCEPTED`. The command starts from these measurements and verifies their structure and aggregation. The release provides the original narrow-gap tracker and synthetic replay separately. [Original reproduction guide](../../REPRODUCING.md)
