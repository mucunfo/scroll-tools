#!/usr/bin/env python3
"""restack: put every turn of a finished spiral fit on its own sheet of papyrus.

    python restack.py --fit FIT --pred SURFACE_PREDICTION.zarr --out OUT

FIT   folder with one tifxyz per 360-degree turn, or one tifxyz holding the whole spiral
PRED  binary surface prediction (m7) on the same voxel grid, or see --scale; local path, https:// or s3://
OUT   the same tifxyz layout, repaired, plus  stability.tif  turn_shift.tif  state.tif  in every folder and  changes.csv  report.json
"""
import argparse, os, sys
a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument('--fit', required=True); a.add_argument('--pred', required=True); a.add_argument('--out', required=True)
a.add_argument('--umbilicus', help='scroll axis, json with control_points x, y, z in fit voxels (needed when the fit is one single grid)')
a.add_argument('--hand', type=int, choices=(1, -1), help='which way the spiral turns: 1 when the angle atan2(y, x) grows while a sheet is followed outwards; default: read from the fit, and the run stops if the fit does not say')
a.add_argument('--z', nargs=2, type=int, metavar=('Z0', 'Z1'), help='slices to repair, prediction voxels; default: the whole fit')
a.add_argument('--skip-z', nargs=2, type=int, action='append', default=[], metavar=('A', 'B'), help='slices never read nor changed (repeatable)')
a.add_argument('--scale', type=float, default=1., help='prediction voxels per fit voxel, e.g. 0.25 for a fit in 2.4 um voxels and a 9.6 um prediction')
a.add_argument('--um', type=float, default=9.6, help='prediction voxel in micrometres, only for the areas in the report')
a.add_argument('--band', type=int, default=384, help='height of one solve'); a.add_argument('--overlap', type=int, default=128, help='slices shared by consecutive bands')
a.add_argument('--refine', type=int, help='output nodes per input node and direction; default: enough for a step of 7 to 16 voxels'); a.add_argument('--offset', type=float, default=0., help='where a moved mesh lies: voxels outward from the middle of the predicted sheet'); a.add_argument('--mode', choices=('number', 'local'), default='number', help='number: sheets may change turn; local: never by more than one turn, and never where the fit already rides on a sheet')
a.add_argument('--work', help='folder for finished blocks and bands; the same command goes on from there after a stop'); a.add_argument('--threads', type=int, default=2)
if __name__ == '__main__':
    o = a.parse_args(); os.environ.setdefault('OMP_NUM_THREADS', str(o.threads)); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from restacklib import run
    run.main(o)
