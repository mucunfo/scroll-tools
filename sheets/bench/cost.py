"""Run a command and add what it used to a log: processor seconds (all children) and peak memory of the whole process tree.

usage: cost.py LOG.json STEP -- command...      LOG.json is a list of steps; total(LOG) sums it
"""
import json, os, resource, subprocess, sys, threading, time


def tree_rss(root):
    kids = {}; rss = {}; pg = os.sysconf('SC_PAGE_SIZE')
    for p in filter(str.isdigit, os.listdir('/proc')):
        try: s = open(f'/proc/{p}/stat').read().rsplit(')', 1)[1].split(); kids.setdefault(int(s[1]), []).append(int(p)); rss[int(p)] = int(s[21]) * pg
        except OSError: pass
    t = 0; q = [root]
    while q: k = q.pop(); t += rss.get(k, 0); q += kids.get(k, [])
    return t


def run(log, step, cmd, **kw):
    u0 = resource.getrusage(resource.RUSAGE_CHILDREN); t0 = time.time(); peak = [0]; p = subprocess.Popen(cmd, **kw); stop = threading.Event()

    def watch():
        while not stop.wait(.5): peak[0] = max(peak[0], tree_rss(p.pid))
    w = threading.Thread(target=watch, daemon=True); w.start(); rc = p.wait(); stop.set(); w.join(); u = resource.getrusage(resource.RUSAGE_CHILDREN)
    L = json.load(open(log)) if os.path.isfile(log) else []; L.append(dict(step=step, cpu_s=u.ru_utime + u.ru_stime - u0.ru_utime - u0.ru_stime, wall_s=time.time() - t0, rss_gb=max(peak[0] / 1e9, 0), rc=rc))
    json.dump(L, open(log + '.tmp', 'w'), indent=1); os.replace(log + '.tmp', log); return rc


def total(log, upto=None):
    L = json.load(open(log)); L = L if upto is None else L[:upto]; return dict(cpu_s=sum(s['cpu_s'] for s in L), wall_s=sum(s['wall_s'] for s in L), rss_gb=max([s['rss_gb'] for s in L], default=0))


if __name__ == '__main__': i = sys.argv.index('--'); sys.exit(run(sys.argv[1], sys.argv[2], sys.argv[i + 1:]))
