"""Rebuild historical H13 charts and compare accepted predictions to archived SHA-256 digests."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np
if __package__:
    from .h13 import fill_gap
else:
    from h13 import fill_gap

BASE = Path(__file__).resolve().parents[1]
ROWS = np.arange(16, 203, 3)
RAW_BYTES = 6_832_640_000
PLANE_BYTES = 800 * 800 * 4
SLAB_FIRST = 1270
SLAB_PLANES = 128


def fingerprint(array):
    stream = io.BytesIO()
    np.save(stream, array, allow_pickle=False)
    return hashlib.sha256(stream.getvalue()).hexdigest()


def verify(array, expected, subject):
    observed = fingerprint(array)
    if observed != expected:
        raise ValueError(f'{subject}: expected {expected}, observed {observed}')


def cathode_mask(image):
    # Threshold and morphology recipe of Jones et al., notebook 04 (UCL, v1.0.3).
    from scipy import ndimage
    dy, dx = np.ogrid[-3:4, -3:4]
    star2 = ((abs(dy) <= 2) & (abs(dx) <= 2)) | (abs(dy) + abs(dx) <= 3)
    casing = ndimage.maximum_filter(image > 90, footprint=star2, mode='reflect')
    foreground = (image > 52) & ~casing
    opened = ndimage.maximum_filter(ndimage.minimum_filter(foreground, size=3, mode='reflect'), size=3, mode='reflect')
    labels, _ = ndimage.label(opened)
    sizes = np.bincount(labels.ravel())
    sizes[0] = 0
    return sizes[labels] >= 64


def ucl_volume(directory, spec):
    from PIL import Image
    slices = []
    for name, expected in sorted(spec['ucl_tiff_sha256'].items()):
        source = directory / name
        payload = source.read_bytes()
        if hashlib.sha256(payload).hexdigest() != expected:
            raise ValueError('Unexpected TIFF digest for ' + name)
        with Image.open(io.BytesIO(payload)) as img:
            a = np.array(img)
        if a.shape != (728, 728) or a.dtype != np.uint8:
            raise ValueError('Unexpected UCL frame ' + name)
        slices.append(a)
    volume = np.stack(slices)
    mask = np.stack([cathode_mask(frame) for frame in volume[35:99]])
    return volume, mask


def crop(volume, region):
    if region['transpose_xy']:
        volume = volume.transpose(0, 2, 1)
    y, x = region['y0'], region['x0']
    return volume[:, y:y+224, x:x+128]


def cell_b_slab(path):
    size = path.stat().st_size
    if size == RAW_BYTES:
        offset = SLAB_FIRST * PLANE_BYTES
    elif size == SLAB_PLANES * PLANE_BYTES:
        offset = 0
    else:
        raise ValueError('Expected the versioned 6,832,640,000-byte RAW or its 128-plane slab.')
    return np.memmap(path, dtype='<f4', mode='r', shape=(SLAB_PLANES, 800, 800), offset=offset)


def scan_and_mask(panel, volume, mask, r):
    if panel == 'S019':
        raw = crop(volume, r)
        if not np.isfinite(raw).all():
            raise ValueError('Non-finite values in battery volume.')
        scan = np.rint(np.clip(raw.astype(np.float64) / 1.582935180664067, 0, 1) * 255).astype(np.uint8)
        return scan, None
    a = crop(volume[35:100], r)
    scan = np.empty((128, 224, 128), np.uint8)
    scan[::2] = a[:64]
    scan[1::2] = np.rint((a[:64].astype(np.float32) + a[1:65].astype(np.float32)) / 2).astype(np.uint8)
    return scan, crop(mask, r)


def target_reference(scan, r, panel):
    ys = np.arange(8, 217)
    if panel == 'S018':
        zlist = np.arange(-8, 9, 2) + 2 * (r['axial_center'] - 35)
        guides = np.interp(ys, np.arange(8, 217, 16), r['guide'])
        radius = 4.
    else:
        zlist = np.arange(56, 73, 2)
        guides = np.interp(ys, np.arange(112) * 2, r['guide_x_at_even_y'][1])
        radius = 3.
    radial = np.arange(128, dtype=float)
    result = np.empty((9, len(ys)), dtype=float)
    for j, z in enumerate(zlist):
        for t, (y, guide) in enumerate(zip(ys, guides)):
            avg = scan[z-2:z+3, y-2:y+3].mean(axis=(0, 1))
            profile = np.convolve(avg, [.25, .5, .25], mode='same')
            indices = np.flatnonzero(abs(radial - guide) <= radius)
            floor = (profile[indices[0]] + profile[indices[-1]]) / 2
            w = np.maximum(profile[indices] - floor, 0.)
            result[j, t] = np.sum(indices*w) / w.sum() if w.sum()>1e-8 else guide
    return zlist, result


def visible_source(panel, zlist, ref, mask, direction):
    ys = ROWS if direction=='FWD' else ROWS[::-1]
    chart = np.empty((len(ys), 9, 3), dtype='<f4')
    chart[:, :, 0] = zlist
    chart[:, :, 1] = ys[:, None]
    if panel == 'S019':
        chart[:, :, 2] = ref[:, ys-8].T
        return chart

    from scipy import ndimage
    seeds = ref[:, ys[:3]-8].T
    chart[:3, :, 2] = seeds.mean(axis=0)[None, :] + np.arange(-1,2)[:, None] * (seeds[2] - seeds[0])[None, :] / 2
    for j, z in enumerate(zlist):
        plane = mask[z//2]
        components, _ = ndimage.label(plane, structure=np.ones((3,3), dtype=int))
        x_seed = chart[2, j, 2]
        supported = np.flatnonzero(plane[ys[2]])
        nearby = supported[abs(supported - float(x_seed)) <= 2.]
        if len(nearby) == 0 or len(np.unique(components[ys[2], nearby])) != 1:
            raise ValueError('Native chart lacks a unique anchor.')
        selected = components[ys[2],nearby[0]]
        for i, y in enumerate(ys[3:],3):
            runs = np.flatnonzero(components[y] == selected)
            if not len(runs) or np.any(np.diff(runs) > 1):
                raise ValueError('Native chart does not have a single continuous interval.')
            chart[i,j,2] = (int(runs[0]) + int(runs[-1])) / 2
    return chart


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--ucl-tiffs', type=Path, help='UCL data/cell_vol from the pinned source')
    source.add_argument('--bil-raw', type=Path, help='Public record 17167559 RAW or exact slab')
    parser.add_argument('--core-dir', type=Path, help='Directory containing the upstream r103 package')
    parser.add_argument('--method', choices=['GEOMETRY','R094','R103','ALL'], default='GEOMETRY')
    args = parser.parse_args()
    if args.core_dir:
        sys.path.insert(0, str(args.core_dir.resolve(strict=True)))
    spec = json.loads((BASE/'evidence'/'panel_specification.json').read_text())
    panel = 'S018' if args.ucl_tiffs else 'S019'
    volume, mask = ucl_volume(args.ucl_tiffs, spec) if args.ucl_tiffs else (cell_b_slab(args.bil_raw),None)
    methods = ('GEOMETRY','R094','R103') if args.method == 'ALL' else (args.method,)
    package = 'r103' if args.core_dir else None
    totals = {m:0 for m in methods}
    for roi,r in spec[panel]['regions'].items():
        scan, local_mask = scan_and_mask(panel,volume,mask,r)
        verify(scan,r['ct_npy_sha256'],roi+' CT')
        zlist,ref = target_reference(scan,r,panel)
        charts = {d:visible_source(panel,zlist,ref,local_mask,d) for d in ('FWD','REV')}
        for task in spec[panel]['tasks']:
            if task['roi'] != roi:
                continue
            lo,hi = task['gap']
            visible = charts[task['direction']].copy()
            visible[lo:hi] = np.nan
            verify(visible,task['visible_npy_sha256'],task['id']+' input')
            for m in methods:
                output,_ = fill_gap(scan, visible, lo, hi, m, core_package=package)
                verify(output,task['outputs'][m],task['id']+' '+m)
                totals[m] += 1
    print(panel, totals, 'all named input and prediction digests matched')


if __name__ == '__main__':
    main()
