# CT data, figures and attribution

The original SURFACE-103094 benchmark used two public battery CT datasets. The wide-gap benchmark adds a third dataset. The repository contains derived coordinates, counts, digests and plots. Obtain the source pixels from the providers below.

## UCL cell · 100 reduced example TIFFs

**Source.** Matthew P. Jones and colleagues, *battery_xct_workflows*. The tested input is `data/cell_vol/im001.tif` through `im100.tif` at commit `49f42311cbe3b74a2dcf492e5a632e1a395fbc36`. The authors identify the images in `data/` as the examples supplied with their project. The repository README and archival metadata specify MIT for the project. Its tree has no separate notice for these TIFFs. This finding applies to the 100 named files. [Example images](https://github.com/MPJ-Imaging/battery_xct_workflows/tree/49f42311cbe3b74a2dcf492e5a632e1a395fbc36/data/cell_vol) · [Source README](https://github.com/MPJ-Imaging/battery_xct_workflows/blob/49f42311cbe3b74a2dcf492e5a632e1a395fbc36/README.md) · [Methods paper](https://doi.org/10.1016/j.mex.2026.103856)

**Terms and credit.** Copyright (c) 2025 University College London, Department of Chemical Engineering. The MIT notice covers the software and accompanying documentation. The authors expressly provide their bundled example images for running and reproducing the workflows. We retain their complete notice and cite the authors. Anyone sharing copies of these example images should carry the source credit, link and MIT notice with them. [Original license](https://github.com/MPJ-Imaging/battery_xct_workflows/blob/49f42311cbe3b74a2dcf492e5a632e1a395fbc36/LICENSE) · [Included notice](third_party/UCL-MIT.txt)

**Processing.** SURFACE extracts local regions, interpolates axial slices, derives reference traces from the workflow's cathode masks and withholds selected trace rows. The plotted profiles are numerical coordinates. The underlying scan was acquired at the UCL Centre for Correlative X-ray Microscopy.

## Battery Imaging Library · reconstructed 18650 Li-ion volume

**Source.** A. Vamvakeros, K. Rankin and F. Alvarez Borges. *Battery Imaging Library: Laboratory X-ray micro-CT – 18650 Li-ion (reconstructed data)*, version 2 (2025), doi:10.5281/zenodo.17167559. Recorded at the MuVIS X-ray Imaging Centre, University of Southampton. The providers request citation of both the Battery Imaging Library website and the methods article by R. Docherty and colleagues. [Dataset record](https://doi.org/10.5281/zenodo.17167559) · [Battery Imaging Library](https://www.batteryimaginglibrary.com/) · [Methods paper](https://doi.org/10.1039/D6DD00321D)

**Terms and credit.** The record specifies Creative Commons Attribution 4.0 International. It permits sharing and adaptation, including for commercial purposes, with credit, a license link and an indication of modifications. Retain any supplied notices. The accompanying note asks users to discuss commercial data use with the authors. We preserve that request. The SURFACE software license places no restriction on rights granted by the data provider. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [License text](third_party/CC-BY-4.0.txt)

**Processing.** SURFACE selects byte planes 1270–1397, extracts and reorients four crops, maps intensities to an eight-bit scale, and computes profile guides and scores in local voxel coordinates. The record specifies the complete file name and MD5 digest. The audit used hashes of the selected inputs and did not verify the full-volume MD5.

## Battery Imaging Library · reconstructed 21700 Li-ion volume

The 21700_02 benchmark uses version 2 of the reconstructed 21700 volume by A. Vamvakeros, K. Rankin and F. Alvarez Borges. The scan was acquired at the MuVIS X-ray Imaging Centre, University of Southampton, on a Diondo D5 instrument. The dataset uses CC BY 4.0. The deposit asks users to cite the library and R. Docherty et al.'s methods paper and to discuss commercial use with the authors. [Dataset record](https://doi.org/10.5281/zenodo.17167572) · [License](https://creativecommons.org/licenses/by/4.0/) · [Battery Imaging Library](https://www.batteryimaginglibrary.com/) · [Methods paper](https://doi.org/10.1039/D6DD00321D)

The benchmark reads three windows of the reconstructed volume as little-endian float32, extracts and reorients local crops, quantizes intensities to uint8 and derives reference traces from profiles in the same scan. The result tables record the measured differences from those traces. Obtain the scan from the deposit. [Window indices and measurement protocol](evidence/wide_gaps/README.md)

## What appears in this release

| Asset | What it contains | Credit |
| --- | --- | --- |
| `evidence/profile.png` and Figure 2 of the research note | A plotted UCL reference trace and the predictions, with their radial errors | UCL workflow and Jones et al. for the input and mask recipe. Piotr Wyszyński for the calculation and graphic. |
| `evidence/completion.png` and Figure 1 of the research note | A bar chart of station counts on the two cells | Jones et al. and the Battery Imaging Library dataset creators for the input data. Piotr Wyszyński for the benchmark and graphic. |
| `evidence/panel_specification.json` | Acquisition identifiers, crop definitions, numerical guides and expected digests | Source-specific credits above. BIL-derived guide material retains CC BY 4.0. |
| `evidence/cases.csv` and `evidence/summary.csv` | Measured outcomes and their aggregates | Cite this release and the two source datasets when reporting these measurements. |
| `evidence/wide_gaps/*.csv` | Case, summary and paired measurements on 21700_02 | Vamvakeros, Rankin and Alvarez Borges for the cited 21700 volume. Piotr Wyszyński for the benchmark and tables. |

The research note and original drawing and writing are offered under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). This applies to the author's original expression. The original arrangement of the result tables and panel specification is offered under CC BY 4.0 to the extent protected. The source providers retain their own rights. [Component licenses](THIRD_PARTY.md)
