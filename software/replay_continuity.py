"""Recreate the S023 synthetic comparison between H13 + R103 and cubic interpolation."""
import csv
import hashlib
import io
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks

from .h13 import fill_gap, geometry_ok

EVIDENCE = Path(__file__).resolve().parents[1] / 'evidence' / 'continuity'
Y = np.arange(16, 203, 3)
Z = np.arange(56, 73, 2)
CONDITIONS = (
    'CLEAR', 'WEAK25', 'WEAK12', 'PATCHY', 'ONE_WITNESS_ABSENT', 'BLIND_GAP',
    'BLIND_END', 'END_SHORT', 'WRONG_ANCHOR_END', 'DECOY_END', 'DECOY_TOUCH',
)


def synthetic_cases(seed, gap_rows, family):
    """Yield the eleven matched CT/trace pairs; preserve the original random draw order."""
    rng = np.random.default_rng(seed)
    u = (np.arange(224, dtype=np.float32) - 109) / 93
    w = np.tanh((np.arange(128, dtype=np.float32) - 64) / 8)
    x = np.arange(128, dtype=np.float32)[None, None, :]
    phase = rng.uniform(-np.pi, np.pi)
    center = (rng.uniform(53, 67) + rng.choice([-1, 1]) * rng.uniform(6, 15) * u[None, :]**2
              + rng.uniform(-4, 4) * u[None, :]
              + rng.uniform(2, 5) * np.sin(rng.uniform(2, 4) * u[None, :] + phase)
              + rng.uniform(-1.6, 1.6) * w[:, None])
    if family >= 1:
        center += 1.6 * w[:, None] * np.sin(3 * u[None, :] + phase)
    center = np.clip(center, 26, 102).astype(np.float32)
    left_spacing = rng.uniform(9, 15) * (1 + .13*np.sin(2.4*u[None, :] + phase) + .06*w[:, None])
    right_spacing = rng.uniform(9, 15) * (1 + .14*np.cos(2.1*u[None, :] + phase) - .06*w[:, None])
    left = (center - left_spacing).astype(np.float32)
    right = (center + right_spacing).astype(np.float32)
    target = center.copy()
    if family == 2:
        target += (rng.choice([-1, 1]) * rng.uniform(2, 4) * np.exp(-((u[None, :]-.08)/.25)**2)
                   * (1 + .2*w[:, None])).astype(np.float32)

    def ridge(location, amplitude, width):
        return (amplitude * np.exp(-.5 * ((x-location[:, :, None])/width)**2)).astype(np.float32)

    amplitude = rng.uniform(70, 105) * (1 + .15*np.sin(2*u + phase))[None, :, None]
    signal = ridge(target, amplitude, rng.uniform(1.05, 1.65))
    left_signal = ridge(left, rng.uniform(55, 100), rng.uniform(1.0, 1.6))
    right_signal = ridge(right, rng.uniform(55, 100), rng.uniform(1.0, 1.6))
    sigma = rng.uniform(4, 10)
    noise = rng.normal(0, sigma, (128, 224, 128)).astype(np.float32)
    background = (36 + .055*x + 3*np.cos(2*u[None, :, None] + phase) + noise).astype(np.float32)
    start = (63 - gap_rows) // 2
    stop = start + gap_rows
    lo, hi = Y[start-1] + 1, Y[stop]
    middle = (lo + hi) // 2
    truth = np.empty((63, 9, 3), '<f4')
    truth[:, :, 0] = Z
    truth[:, :, 1] = Y[:, None]
    truth[:, :, 2] = target[np.ix_(Z, Y)].T
    decoy_sign = int(rng.choice([-1, 1]))
    decoy_amplitude = rng.uniform(65, 100)
    progress = np.linspace(0, 1, hi-lo, dtype=np.float32)

    for condition in CONDITIONS:
        visible = truth.copy()
        visible[start:stop] = np.nan
        layer = signal.copy()
        l_image, r_image = left_signal, right_signal
        if condition in ('WEAK25', 'WEAK12'):
            layer[:, lo:hi] *= .25 if condition == 'WEAK25' else .125
        elif condition == 'PATCHY':
            layer[:, lo:hi] *= (.15 + .45*(.5 + .5*np.sin(5.5*u[None, lo:hi] + phase + w[:, None])))[:, :, None]
        elif condition == 'ONE_WITNESS_ABSENT':
            if seed % 2:
                l_image = left_signal.copy()
                l_image[:, lo:hi] = 0
            else:
                r_image = right_signal.copy()
                r_image[:, lo:hi] = 0
        elif condition in ('BLIND_GAP', 'BLIND_END', 'DECOY_END', 'DECOY_TOUCH'):
            layer[:, lo:hi] = 0
        elif condition == 'END_SHORT':
            layer[:, middle-5:middle+5] = 0
        elif condition == 'WRONG_ANCHOR_END':
            layer[:, middle:] = 0
            visible[stop:, :, 2] = right[np.ix_(Z, Y[stop:])].T
        image = background + l_image + r_image + layer
        if condition in ('DECOY_END', 'DECOY_TOUCH'):
            base, bend = (1.5, 3.5) if condition == 'DECOY_END' else (.3, 1.2)
            offset = decoy_sign * (base + bend*np.sin(np.pi*progress)**2)
            distance = x - (target[:, lo:hi, None] + offset[None, :, None])
            image[:, lo:hi] += (decoy_amplitude * np.exp(-.5*(distance/1.35)**2)).astype(np.float32)
        yield condition, np.rint(image).clip(0, 255).astype(np.uint8), visible, truth, start, stop


def array_hash(array):
    stream = io.BytesIO()
    np.save(stream, array, allow_pickle=False)
    return hashlib.sha256(stream.getvalue()).hexdigest()


def sufficient(mask):
    return mask.mean() >= .8 and np.all(mask.sum(axis=1) >= 4)


def contrast(profile, x):
    indices = np.arange(len(profile))
    center, left, right = np.interp([x, x-3, x+3], indices, profile)
    return center - (left + right) / 2


def relaxed_support(ct, mesh, start, stop):
    def measurements(rows):
        values = np.full((len(rows), 7), np.nan)
        for i, row in enumerate(rows):
            for j, (z, y, x) in enumerate(row[1:-1].astype(float)):
                z, y = round(z), round(y)
                if 1 <= z <= 126 and 1 <= y <= 222 and 9 <= round(x) <= 118:
                    profile = ct[z-1:z+2, y-1:y+2, :].mean(axis=(0, 1))
                    values[i, j] = contrast(profile, np.clip(x, 9, 118))
        return values

    anchors = measurements(np.concatenate((mesh[start-3:start], mesh[stop:stop+3])))
    reference = np.median(anchors)
    return (np.isfinite(reference) and reference >= 4
            and sufficient(measurements(mesh[start:stop]) >= max(2, .1*reference)))


def endpoint_peaks(profile, x):
    peaks, _ = find_peaks(profile, prominence=max(4, .1*contrast(profile, x)), distance=3)
    left = peaks[(peaks >= x-24) & (peaks <= x-5)]
    right = peaks[(peaks >= x+5) & (peaks <= x+24)]
    if len(left) and len(right):
        return left[-1], right[0]
    return None


def shortest_path(cost, start, end):
    """Directed geometric path with radial moves -1, 0, +1 per axial step."""
    previous = np.full(cost.shape[1], np.inf)
    previous[start] = 0
    parents = np.zeros(cost.shape, dtype=np.int8)
    columns = np.arange(cost.shape[1])
    for i in range(1, len(cost)):
        candidates = np.full((3, len(columns)), np.inf)
        for j, delta in enumerate((-1, 0, 1)):
            dest = columns[(columns-delta >= 0) & (columns-delta < len(columns))]
            src = dest - delta
            edge = (cost[i-1, src] + cost[i, dest]) * (np.hypot(1, delta)/2)
            candidates[j, dest] = previous[src] + edge
        best = np.argmin(candidates, axis=0)
        parents[i] = best - 1
        previous = candidates[best, columns]
    if not np.isfinite(previous[end]):
        return None
    path = np.empty(len(cost), dtype=int)
    path[-1] = end
    for i in range(len(cost)-1, 0, -1):
        path[i-1] = path[i] - parents[i, path[i]]
    return path


def neighboring_layers(ct, visible, start, stop, spline):
    steps = np.linspace(start-1, stop, 3*(stop-start+1)+1)
    y = np.rint(np.linspace(visible[start-1, 0, 1], visible[stop, 0, 1], len(steps))).astype(int)
    fraction = np.linspace(0, 1, len(steps))
    interior = np.arange(3, len(steps)-1, 3)
    prior = spline(steps)[:, 1:-1]
    radial = np.arange(ct.shape[-1])[None, :]
    midpoint = np.full((stop-start, 7), np.nan)
    valid = np.zeros(midpoint.shape, dtype=bool)
    for col, z in enumerate(visible[start-1, 1:-1, 0].astype(int)):
        profiles = sum(ct[z+dz, y+dy].astype(np.float32) for dz in (-1, 0, 1) for dy in (-1, 0, 1)) / 9
        x0, x1 = map(float, visible[[start-1, stop], col+1, 2])
        ends = [endpoint_peaks(profiles[0], x0), endpoint_peaks(profiles[-1], x1)]
        if None in ends:
            continue
        anchor0, anchor1 = map(np.asarray, ends)
        offsets = ((1-fraction[:, None])*(anchor0-x0) + fraction[:, None]*(anchor1-x1))
        paths, supported = [], []
        for side in (0, 1):
            offset = offsets[:, side]
            center = prior[:, col] + offset
            width = np.clip(.4*np.abs(offset), 3, 8)
            allowed = np.abs(radial-center[:, None]) <= width[:, None]
            direction = 1 if side else -1
            allowed &= direction*(radial-prior[:, col, None]) >= 2
            allowed[0, anchor0[side]] = allowed[-1, anchor1[side]] = True
            cost = np.where(allowed, .001 + 1 - profiles/255, np.inf).astype(float)
            path = shortest_path(cost, anchor0[side], anchor1[side])
            if path is None:
                break
            floor = max(4, .1*min(contrast(profiles[0], path[0]), contrast(profiles[-1], path[-1])))
            paths.append(path[interior])
            supported.append(np.array([contrast(profiles[i], path[i]) >= floor for i in interior]))
        if len(paths) == 2:
            left, right = paths
            ratio0 = (x0-anchor0[0]) / (anchor0[1]-anchor0[0])
            ratio1 = (x1-anchor1[0]) / (anchor1[1]-anchor1[0])
            ratio = (1-fraction[interior])*ratio0 + fraction[interior]*ratio1
            midpoint[:, col] = left + ratio*(right-left)
            valid[:, col] = supported[0] & supported[1] & (right-left >= 10)
    return prior[interior], midpoint, valid


def verify_case(ct, visible, truth, start, stop, scenario, records):
    if (array_hash(ct), array_hash(visible)) != (scenario['ct_sha256'], scenario['visible_sha256']):
        raise ValueError(f"Input hash mismatch in {scenario['case_id']}")
    observed = np.r_[0:start, stop:len(visible)]
    spline = CubicSpline(observed, visible[observed, :, 2].astype(float), axis=0)
    cubic = visible.copy()
    cubic[start:stop, :, 0] = visible[start-1, :, 0]
    cubic[start:stop, :, 1] = np.linspace(visible[start-1, 0, 1], visible[stop, 0, 1], stop-start+2)[1:-1, None]
    cubic[start:stop, :, 2] = spline(np.arange(start, stop))
    prior, midpoint, valid = neighboring_layers(ct, visible, start, stop, spline)
    qualified = sufficient(valid)
    tracked, status = fill_gap(ct, visible, start, stop, method='R103')
    for method, mesh, usable in [('CUBIC', cubic, geometry_ok(cubic, 223)),
                                 ('H13_R103', tracked, status == 'ACCEPTED')]:
        record = records[scenario['case_id'], method]
        actual = dict(geometry=usable, relaxed=False, cubic_veto=False, witness_strict=False, witness_veto=False)
        if usable:
            x = mesh[start:stop, 1:-1, 2].astype(float)
            relaxed = relaxed_support(ct, mesh, start, stop)
            consistent = sufficient(valid & (abs(x-midpoint) <= 2))
            actual.update(relaxed=relaxed, cubic_veto=relaxed and sufficient(abs(x-prior) <= 2),
                          witness_strict=relaxed and qualified and consistent,
                          witness_veto=relaxed and (not qualified or consistent))
            hits = (int((abs(x-truth[start:stop, 1:-1, 2]) <= 2).sum())
                    if scenario['label'] != 'terminated' else 0)
            if hits != int(record['raw_hits2']):
                raise ValueError(f"Position score differs for {scenario['case_id']} {method}")
        for policy, passed in actual.items():
            if int(passed) != int(record[policy]):
                raise ValueError(f"Decision differs for {scenario['case_id']} {method} {policy}")


def main():
    with (EVIDENCE/'scenarios.csv').open(newline='', encoding='utf-8') as stream:
        cases = {(int(r['source']), r['condition']): r for r in csv.DictReader(stream) if r['panel'] == 'S023'}
    with (EVIDENCE/'decisions.csv').open(newline='', encoding='utf-8') as stream:
        records = {(r['case_id'], r['method']): r for r in csv.DictReader(stream)}
    total = 0
    for i in range(12):
        seed = 75201 + i
        for condition, ct, visible, truth, start, stop in synthetic_cases(seed, (10, 20, 30)[i % 3], (i//3+i) % 3):
            verify_case(ct, visible, truth, start, stop, cases[seed, condition], records)
            total += 1
    print(f"Verified {total} synthetic S023 cases from CT, two methods and five decisions per method.")


if __name__ == '__main__':
    main()
