# When should an electrode trace stop?

An electrode can end inside the interval between two visible anchors. Returning a plausible surface across that interval can join two different layers. Experiments S021–S023 tested whether local CT contrast and the positions of neighboring layers help the tracker leave such gaps open.

## Continuations and false joins

S023 introduced 132 synthetic cases from 12 seeds. Each seed supplied five continuous traces with visible signal, five terminated traces and one continuous trace with the target signal removed. The table uses the first two groups. A return counts a case once. The final column separately measures position against the known synthetic surface at seven points per missing row. A rejected trace contributes zero hits.

| Reconstruction | Return policy | Visible continuations returned / 60 | False joins / 60 terminated | Points within 2 radial voxels / 8,400 visible |
| --- | --- | ---: | ---: | ---: |
| H13 + R103 | Relaxed contrast | 41 | 19 | 5,596 |
| H13 + R103 | Agreement with cubic interpolation | 37 | 10 | 4,760 |
| H13 + R103 | Neighbor check, allow unknown | 33 | 8 | 4,478 |
| H13 + R103 | Neighbor check, require confirmation | 18 | 7 | 2,380 |
| Cubic interpolation | Relaxed contrast | 40 | 11 | 4,970 |
| Cubic interpolation | Neighbor check, allow unknown | 34 | 9 | 4,270 |

The neighbor check traces two nearby ridges between the anchors and estimates where the target should lie between them. It uses the same CT as the candidate and a cubic interpolation to bound the search. Agreement requires a radial difference of at most two voxels at 80% or more of the interior points and at least four of seven points in each missing row. With insufficient neighbor evidence, the two policies differ on whether the tracker may return a surface. The checks select or discard whole candidates.

## What each experiment added

| Stage | Cases introduced | Observation |
| --- | --- | --- |
| S021 | 72 synthetic cases and 72 image variants from two real cells | With the original contrast check, H13 + R103 returned 24/24 masked traces on unmodified CT, 6/24 after reducing radial contrast to 25%, and 0/24 after flattening it. |
| S022 | 162 synthetic cases | Relaxing the contrast threshold increased H13 + R103 returns on visible continuations from 19/72 to 53/72 and false joins from 1/72 to 4/72. Cubic interpolation under the relaxed rule returned 61/72 with 0/72 false joins. |
| S023 | 132 synthetic cases | Unequal layer spacing, local bends, missing neighbors and near-touching decoys tested whether a candidate followed the intended layer. |

The combined tables cover 438 cases. Later stages reused earlier cases. The 72 real-image variants apply three contrast conditions to 24 masked traces on the same two cells. Naturally occurring breaks were outside the evaluation. Cases from the same synthetic seed also share geometry and noise. In 42 pairs, a continuous layer and a terminated layer had byte-identical CT and visible anchors. All ten methods made identical decisions within each pair. [Battery CT sources and credits](../../DATA_LICENSES.md)

## Reproduce the comparison

From the repository root, recompute all 400 panel, method and policy summaries with Python's standard library.

```sh
python3 verify_results.py --continuity
```

To regenerate all 132 S023 cases from their seeds and run both methods in the table, use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The replay checks both input hashes and five decisions per method, including the geometry check. Its directed shortest-path implementation reproduced the reported decisions from the original scikit-image graph search.

```sh
python3 -m software.replay_continuity
```

Before publication, the scores for all 35,040 recorded decisions were recomputed from the saved candidate surfaces and references. Running the public forward H13 + R103 tracker also reproduced the returned charts and statuses on all 366 synthetic cases and 48 UCL variants. For the 24 variants of the second cell, verification used archived predictions and reference arrays. [Original two-cell reconstruction instructions](../../REPRODUCING.md)

## Data files

- [Scenarios](scenarios.csv) records each seed or source trace, condition, label, gap length, eligible point count, and SHA-256 of the normalized CT and visible chart in NumPy file format. The visible group includes attenuated and patchy signals. Blind continuous traces have a separate denominator.
- [Decisions](decisions.csv) contains one row per case and method. A policy value of 1 means a surface was returned. `raw_hits2` counts eligible points within two radial voxels in the original candidate. Multiply by the return flag to score a policy. Negative cases contribute only to the false-join count.
- [Summaries](summary.csv) give all ten methods under all eight policies on each panel. `raw` indicates a candidate exists. `geometry` applies the geometry checks. `evidence`, `relaxed` and `coherent` test original, relaxed and noise-adjusted CT contrast. `cubic_veto`, `witness_veto` and `witness_strict` add the checks shown above to `relaxed`. A group with zero cases supplies no estimate.
