# Rights and attribution

| Material | Terms and provenance |
| --- | --- |
| H13 adapter, reconstruction and synthetic replay, score verification and regression tests | The [SURFACE research software license](LICENSE.txt), version 1.2, covers Piotr Wyszyński's original software components distributed under it, including future original modules and extensions. Previously issued releases remain subject to the license text accompanying each release. Commercial use requiring the author's permission needs a separate paid agreement negotiated and signed in advance. The software license grants no patent rights. The UCL notice applies to its contributions to the masking recipe. |
| Six original R094/R103 modules included under `software/r103/` | These six files are pinned copies of the numerical core used in this project. Each file is byte-identical to its namesake at [upstream commit 33c21a07](https://github.com/kljnepk/papyrus-surface-correction/tree/33c21a07e8e9d6eaa58d7b32d5f7d4ad62d292d3/r103). The SURFACE license governs this distribution to the extent of rights held by the licensor; it does not change the terms applicable to copies obtained from the separate papyrus-surface-correction repository. |
| Manuscript, original figures, README, reproduction guide and continuity study notes | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) for the author's original expression. Credit Piotr Wyszyński and the version. Underlying third-party material retains its own terms. |
| Case, decision and summary CSVs | Factual measurements. Any rights the author holds in their selection or arrangement are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the study and underlying datasets. |
| Panel specification | Replication coordinates, preprocessing parameters, expected hashes and reference guides. The author offers any rights in the arrangement under CC BY 4.0. Retain the Battery Imaging Library attribution for source-derived guides. |

## Source data and dependencies

The first cell uses the 100 TIFFs supplied with the UCL workflow. The 18650 and 21700 cells use Battery Imaging Library records 17167559 and 17167572 under CC BY 4.0. The dataset notices identify the sources, credits and transformations. [CT sources and figure credits](DATA_LICENSES.md) · [UCL MIT notice](third_party/UCL-MIT.txt) · [CC BY 4.0 text](third_party/CC-BY-4.0.txt) · [CC BY-NC 4.0 text for the author's documentation](third_party/CC-BY-NC-4.0.txt)

**Dependencies.** NumPy is used by the adapter. The UCL source reconstruction also uses SciPy and Pillow. The historical graph baselines used scikit-image. These packages are installed separately.

**Earlier work.** The numerical core originated in a separate Vesuvius Challenge project. The battery evaluation uses the two sources above. The archive contains no papyrus scans, image renderings, annotations or third-party VC3D binaries. Any reuse of material from the separate scroll project depends on its own source terms. [Scroll data terms](https://scrollprize.org/data) · [Data server terms](https://dl.ash2txt.org/LICENSE.txt)
