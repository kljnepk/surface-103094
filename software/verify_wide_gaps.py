"""Rebuild the public 21700_02 benchmark tables from the released measurements."""

from collections import defaultdict
import csv
from itertools import product
import math
from pathlib import Path

from verify_results import serialize


DIRECTORY = Path(__file__).resolve().parents[1] / "evidence" / "wide_gaps"
WINDOWS = ("Z0667", "Z1334", "Z2001")
SECTORS = ("E", "N", "S", "W")
WIDTHS = (9, 17, 33)
LENGTHS = (20, 40)
LAYOUTS = ("GRID8_OWNER", "GRID4_OWNER", "GRID4_BLEND")
METHODS = (
    "LINEAR", "PCHIP", "CUBIC", "MCP_INTENSITY", "MCP_SATO", "H13_GEOMETRY_ONLY",
    "BI_GEOMETRY_ONLY", "H13_R094", "BI_BLEND_R094", "H13_R103", "H13_R103_REVERSE",
    "BI_BLEND_R103", "BI_REFINE_R103",
)
ARMS = ("RAW", "ACCEPTED")
FOCAL_METHOD = "BI_BLEND_R103"
BASELINES = ("H13_R103", "BI_BLEND_R094", "CUBIC", "MCP_SATO", "BI_REFINE_R103")


def case_key(row):
    return row["window"], row["sector"], int(row["width"]), int(row["gap_rows"])


def read_cases(path):
    expected = set(product(WINDOWS, SECTORS, WIDTHS, LENGTHS, LAYOUTS, METHODS, ARMS))
    cases = {}
    eligibility = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            case = case_key(row)
            key = (*case, row["layout"], row["method"], row["arm"])
            if key not in expected:
                raise ValueError(f"Unregistered or duplicate case measurement {key}.")
            expected.remove(key)
            width, gap_rows = case[2:]
            planned = (width - 2) * gap_rows
            eligible = int(row["eligible"])
            columns = int(row["covered_columns"])
            hits = int(row["within_2"])
            missing = int(row["missing"])
            total_error = float(row["sum_abs_proxy_error"])
            scored = eligible - missing
            if (not 0 <= eligible <= planned or not 0 <= columns <= width
                    or not 0 <= hits <= scored <= min(eligible, columns * gap_rows)
                    or missing > (width - columns) * gap_rows
                    or not math.isfinite(total_error) or total_error < 0
                    or (scored == 0 and total_error != 0)):
                raise ValueError(f"Inconsistent case measurement {key}.")
            if eligibility.setdefault(case, eligible) != eligible:
                raise ValueError(f"Methods or layouts use different reference points for {case}.")
            cases[key] = dict(planned=planned, eligible=eligible, full=int(columns == width),
                              partial=int(0 < columns < width), within_2=hits,
                              missing=missing, scored=scored, error=total_error)
    if expected:
        raise ValueError(f"Missing {len(expected)} registered case measurements.")
    return cases


def summarize(cases):
    groups = defaultdict(list)
    for (window, _, width, length, layout, method, arm), case in cases.items():
        labels = (window, "OUTER") if window in ("Z0667", "Z2001") else (window,)
        for label in labels:
            groups[label, width, length, layout, method, arm].append(case)
    for (window, width, length, layout, method, arm), entries in sorted(groups.items()):
        planned, eligible, full, partial, within_2, missing, scored = (
            sum(row[field] for row in entries)
            for field in ("planned", "eligible", "full", "partial", "within_2", "missing", "scored")
        )
        mae = math.fsum(row["error"] for row in entries) / scored if scored else None
        yield dict(window=window, width=width, gap_rows=length, layout=layout,
                   method=method, arm=arm, cases=len(entries), full=full, partial=partial,
                   planned=planned, eligible=eligible, within_2=within_2, missing=missing,
                   scored=scored, proxy_mae=f"{mae:.9f}" if mae is not None else "")


def read_pairs(path, cases):
    expected = set(product(WINDOWS, SECTORS, WIDTHS, LENGTHS, BASELINES))
    pairs = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            case = case_key(row)
            baseline = row["baseline"]
            key = (*case, baseline)
            if key not in expected:
                raise ValueError(f"Unregistered or duplicate paired measurement {key}.")
            expected.remove(key)
            focal = cases[(*case, "GRID4_BLEND", FOCAL_METHOD, "ACCEPTED")]
            other = cases[(*case, "GRID4_BLEND", baseline, "ACCEPTED")]
            common = int(row["common_n"])
            errors = float(row["blend_sum_abs_error"]), float(row["baseline_sum_abs_error"])
            lower = max(0, focal["scored"] + other["scored"] - focal["eligible"])
            if not lower <= common <= min(focal["scored"], other["scored"]):
                raise ValueError(f"Invalid common support for {key}.")
            for error, single in zip(errors, (focal, other)):
                if not math.isfinite(error) or not 0 <= error <= single["error"] + 1e-10:
                    raise ValueError(f"Invalid paired error sum for {key}.")
                if ((common == 0 and error != 0)
                        or (common == single["scored"]
                            and not math.isclose(error, single["error"], abs_tol=1e-10))):
                    raise ValueError(f"Inconsistent paired error sum for {key}.")
            pairs[key] = common, *errors
    if expected:
        raise ValueError(f"Missing {len(expected)} registered paired measurements.")
    return pairs


def main():
    cases = read_cases(DIRECTORY / "cases.csv")
    summaries = list(summarize(cases))
    if serialize(summaries) != (DIRECTORY / "summary.csv").read_text(encoding="utf-8"):
        raise ValueError("The rebuilt wide-gap table differs from summary.csv.")
    pairs = read_pairs(DIRECTORY / "paired.csv", cases)
    print(f"Verified {len(cases)} case measurements, {len(summaries)} summary rows "
          f"and {len(pairs)} paired measurements.")
    print("Z0667 and Z2001 / 33 columns x 40 missing rows / GRID4_BLEND / ACCEPTED")
    print("Method                  Full    Within 2 / planned     Missing    Proxy MAE")
    for row in summaries:
        if (row["window"], row["width"], row["gap_rows"], row["layout"], row["arm"]) == (
                "OUTER", 33, 40, "GRID4_BLEND", "ACCEPTED"):
            mae = row["proxy_mae"] or "-"
            print(f"{row['method']:22} {row['full']:>2}/{row['cases']:<3} "
                  f"{row['within_2']:>7}/{row['planned']:<9} {row['missing']:>7} {mae:>12}")
    print("Baseline                 Common     Blend MAE   Baseline MAE")
    for baseline in BASELINES:
        matching = [value for (window, _, width, length, method), value in pairs.items()
                    if window != "Z1334" and (width, length, method) == (33, 40, baseline)]
        common = sum(n for n, _, _ in matching)
        blend_mae = f"{math.fsum(error for _, error, _ in matching) / common:.6f}" if common else "-"
        baseline_mae = f"{math.fsum(error for _, _, error in matching) / common:.6f}" if common else "-"
        print(f"{baseline:22} {common:>8} {blend_mae:>13} {baseline_mae:>14}")


if __name__ == "__main__":
    main()
