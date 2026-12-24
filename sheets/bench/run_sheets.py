"""Run ../sheets.py with its defaults on the crop of each block, record what it cost, and score it. These are the `sheets` rows of the tables.

usage: run_sheets.py [BLOCK...] [--role measure|tune|atlas|extra] [--axis] [--threads 2] [--name sheets]      without BLOCK: all blocks of the role; finished blocks are skipped.
--axis gives sheets.py the published axis of the scroll (PHerc0139 and PHercParis4 only)

Writes WORK/out/BLOCK/NAME (patches in tifxyz/, coordinates in block voxels) and WORK/results/BLOCK/NAME.json.
"""
import argparse, shutil, subprocess, sys
from common import *
import cost
from crop import crop

if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('blocks', nargs='*'); a.add_argument('--role', default='measure'); a.add_argument('--threads', type=int, default=2); a.add_argument('--name', default='sheets'); a.add_argument('--axis', action='store_true'); a = a.parse_args()
    for b in a.blocks or [b['id'] for b in blocks(a.role)]:
        out = f'{WORK}/out/{b}/{a.name}'; R = f'{WORK}/results/{b}/{a.name}.json'
        if os.path.isfile(R): print(b, 'already there:', R); continue
        crop(block(b)); shutil.rmtree(out, ignore_errors=True); os.makedirs(out); log = open(out + '/run.log', 'w'); axis = []         # a run that was cut short starts again, so that the cost is the cost of one run
        if a.axis:
            from reference import umbilicus
            np.savetxt(out + '/axis.txt', umbilicus(block(b)['scroll']) - block(b)['o'], '%.2f'); axis = ['--umbilicus', out + '/axis.txt']
        rc = cost.run(out + '/used.json', 'sheets', [sys.executable, f'{HERE}/../sheets.py', f'{WORK}/input/{b}/pred.zarr', out, '--um', str(SCROLLS[block(b)['scroll']]['um']), '--threads', str(a.threads), '--clean', *axis], stdout=log, stderr=log)
        if rc: sys.exit(f'{b}: sheets.py stopped with {rc}, see {out}/run.log')
        os.symlink('sheets', out + '/tifxyz'); subprocess.run([sys.executable, f'{HERE}/score.py', b, a.name, out + '/tifxyz', '--local', '--cost', out + '/used.json'], check=True)
