"""Complete an internal gap on a fixed radial XCT chart. Coordinates are Z, Y, X."""
import argparse
from importlib import import_module
from pathlib import Path
import sys

import numpy as np


def faces(grid):
    p, q = grid[:-1, :-1], grid[1:, :-1]
    s, t = grid[:-1, 1:], grid[1:, 1:]
    return np.cross(q - p, s - p), np.cross(s - t, q - t)


def positive_dots(first, second, threshold=0):
    return bool(np.all(np.sum(first * second, axis=-1) > threshold))


def geometry_ok(mesh, max_y, reference=None):
    a = np.asarray(mesh, dtype=float)
    if a.ndim != 3 or a.shape[1:] != (9, 3) or len(a) < 3:
        return False
    if not np.isfinite(a).all() or np.any(a < 0) or np.any(a > (127, max_y, 127)):
        return False
    normals = np.cross(np.gradient(a, axis=0), np.gradient(a, axis=1))
    lengths = np.linalg.norm(normals, axis=-1)
    if np.any(lengths < 1e-6):
        return False
    normals = normals / lengths[..., None]
    if not positive_dots(normals[1:], normals[:-1]) or not positive_dots(normals[:, 1:], normals[:, :-1]):
        return False
    first, second = faces(a)
    if any(np.any(np.linalg.norm(face, axis=-1) <= 1e-8) for face in (first, second)):
        return False
    average = first + second
    if not (positive_dots(first, second) and positive_dots(average[1:], average[:-1])
            and positive_dots(average[:, 1:], average[:, :-1])):
        return False
    if reference is None:
        return True
    ref_first, ref_second = faces(np.asarray(reference, dtype=float))
    return positive_dots(first, ref_first, 1e-8) and positive_dots(second, ref_second, 1e-8)


def propose(history):
    times = np.arange(-12, 1, dtype=float)
    design = np.stack([times ** i for i in range(3)], axis=1)
    samples = history[-13:].astype(float).reshape(13, -1)
    coefficients = np.linalg.lstsq(design, samples, rcond=None)[0]
    future = np.arange(11, dtype=float)
    fit = np.stack([future ** i for i in range(3)], axis=1) @ coefficients
    steps = np.median(np.diff(fit.reshape(11, 9, 3), axis=0), axis=1)

    seed = history[:3].astype(float)
    seed_step = np.median((seed[2] - seed[0]) / 2, axis=0)
    goal = seed[2].mean(0)[:2] + (len(history) - 3 + 10) * seed_step[:2]
    step_zy = (goal - history[-1].astype(float).mean(0)[:2]) / 10
    norm = np.linalg.norm(step_zy)
    if norm > 4:
        step_zy *= 4 / norm
    radial_limit = np.sqrt(max(0., 16. - float(step_zy @ step_zy)))
    steps[:, :2] = step_zy
    steps[:, 2] = np.clip(steps[:, 2], -radial_limit, radial_limit)
    predicted = history[-1].astype(float)[None] + np.cumsum(steps, axis=0)[:, None, :]
    return np.concatenate((history[-3:], predicted.astype('<f4')))


def fill_gap(ct, visible, start, stop, method='R103', *, core_package=None):
    """Return (mesh, status). A refusal preserves the gap. Coordinates are local voxels.

    Supply a normalized uint8 (128, 224, 128) CT and a float32 (63, 9, 3)
    chart with one 10-, 20- or 30-row internal gap. GEOMETRY ignores CT.
    R094 and R103 use the six pinned core modules distributed in software/r103.
    """
    if method not in ('GEOMETRY', 'R094', 'R103'):
        raise ValueError('Choose GEOMETRY, R094 or R103.')
    visible = np.asarray(visible)
    if visible.shape != (63, 9, 3) or visible.dtype != np.dtype('<f4'):
        raise ValueError('Expected float32 chart (63, 9, 3).')
    if not (13 <= start < stop < len(visible)) or stop - start not in (10, 20, 30):
        raise ValueError('Expected 13 preceding rows, a supported gap length and a right anchor.')
    if not (np.isnan(visible[start:stop]).all() and np.isfinite(visible[:start]).all()
            and np.isfinite(visible[stop:]).all()):
        raise ValueError('Only the complete gap may contain NaNs.')
    if method != 'GEOMETRY':
        ct = np.asarray(ct)
        if ct.shape != (128, 224, 128) or ct.dtype != np.uint8:
            raise ValueError('Expected normalized uint8 CT (128, 224, 128).')
        package = core_package or (f'{__package__}.r103' if __package__ else 'r103')
        correct_uniform = import_module('.uniform', package).correct_uniform
        if method == 'R103':
            correct = import_module('.corrector', package).correct

    left, right = visible[start - 1], visible[stop]
    y0, y1 = float(left[0, 1]), float(right[0, 1])
    step_y = (y1 - y0) / (stop - start + 1)
    observed_rows = np.r_[0:start, stop:len(visible)]
    observed = visible[observed_rows]
    expected_y = y0 + (observed_rows - (start - 1)) * step_y
    if (abs(step_y) != 3 or not np.all(observed[:, :, 0] == left[:, 0])
            or not np.all(observed[:, :, 1] == expected_y[:, None])):
        raise ValueError('Visible rows must share one Z grid and a uniform Y step of three voxels.')
    y = np.linspace(y0, y1, stop - start + 2)[1:-1]
    history = visible[start-13:start].copy()
    for offset in range(0, stop - start, 10):
        block = propose(history)
        block[3:, :, 0] = left[:, 0]
        block[3:, :, 1] = y[offset:offset+10, None]
        crop_y = int(np.clip(round(float(block[:, :, 1].mean()) - 64), 0, 96))
        shift = np.array([0, crop_y, 0], dtype='<f4')
        base = (block - shift).astype('<f4')
        if not geometry_ok(base, 127):
            return visible.copy(), 'INVALID_PROPOSAL'
        corrected = base
        if method != 'GEOMETRY':
            crop = np.ascontiguousarray(ct[:, crop_y:crop_y+128, :])
            corrected = correct_uniform(crop, base[:3], base, np.ones((13, 9), dtype=bool))
            if method == 'R103':
                corrected, _, _ = correct(crop, base, corrected)
        if not np.array_equal(corrected[:3], base[:3]):
            raise RuntimeError('The correction moved a fixed anchor.')
        if not geometry_ok(corrected, 127, reference=base):
            return visible.copy(), 'INVALID_CORRECTION'
        block[3:, :, 2] = corrected[3:, :, 2]
        history = np.concatenate((history, block[3:])).astype('<f4')
        if not geometry_ok(history, 223):
            return visible.copy(), 'INVALID_HISTORY'
    output = visible.copy()
    output[start:stop] = history[13:]
    if not geometry_ok(output, 223):
        return visible.copy(), 'REJECT_GLOBAL_GUARD'
    return output, 'ACCEPTED'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--method', choices=['GEOMETRY', 'R094', 'R103'], default='GEOMETRY',
                        help='Default: GEOMETRY. Select R094 or R103 to use the CT scan.')
    parser.add_argument('--core-dir', type=Path, help='Checkout directory containing the upstream r103 package')
    parser.add_argument('--ct', type=Path)
    parser.add_argument('--visible', type=Path)
    parser.add_argument('--gap', type=int, nargs=2, metavar=('START', 'STOP'))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--demo', action='store_true')
    args = parser.parse_args()
    if args.core_dir:
        sys.path.insert(0, str(args.core_dir.resolve(strict=True)))
    if args.out and args.out.exists():
        parser.error('Choose an unused output filename.')
    if args.demo:
        if args.ct or args.visible or args.gap:
            parser.error('Use --demo on its own or with --method, --out and --core-dir.')
        z, y, x = np.ogrid[:128, :224, :128]
        ct = np.broadcast_to(np.rint(225 * np.exp(-0.5 * ((x - 52) / 1.1) ** 2)),
                             (128, 224, 128)).astype(np.uint8)
        visible = np.zeros((63, 9, 3), dtype='<f4')
        visible[:, :, 0] = np.arange(56, 73, 2)
        visible[:, :, 1] = (16 + 3 * np.arange(63))[:, None]
        visible[:, :, 2] = 52
        start, stop = 21, 41
        visible[start:stop] = np.nan
    else:
        if not (args.visible and args.gap and args.out) or (args.method != 'GEOMETRY' and not args.ct):
            parser.error('Supply --visible, --gap, --out and, for CT correction, --ct.')
        ct = np.load(args.ct, allow_pickle=False) if args.ct else None
        visible = np.load(args.visible, allow_pickle=False)
        start, stop = args.gap
    package = 'r103' if args.core_dir else None
    output, status = fill_gap(ct, visible, start, stop, args.method, core_package=package)
    if args.out:
        with args.out.open('xb') as f:
            np.save(f, output, allow_pickle=False)
    print(f'{args.method}: {status}; filled rows = {np.isfinite(output[start:stop]).all(axis=(1, 2)).sum()}/{stop-start}')
    if args.demo and (status != 'ACCEPTED' or not np.allclose(output[start:stop, :, 2], 52, atol=1e-4)):
        raise SystemExit('The analytical flat-sheet check failed.')


if __name__ == '__main__':
    main()
