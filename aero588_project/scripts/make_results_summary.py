"""Write reports/results_summary_<date>.html: a run viewer (any two runs, final frame or animation, section
overlay, chain history on request) and the sweep plots of runs 016-039 with each run's final section and its
KKT state (PSQP exit 4: G <= TOLG and C <= TOLC).

Each run's final state is the last iterate of its chain summary (plot_run_chain.py; summary_20261130/ for run_024,
whose summary/chain_summary.json was torn by the crash of 11-29). A run is at KKT when the last round of its chain
ended with PSQP exit 4. Images are linked, not embedded (../optimizations/<run>/<summary>/plots/...), so the page
works from reports/ next to optimizations/.
Run with the MACH-Aero env (it reads flow files for the surface C_p min of runs without a C_p limit):
  python scripts/make_results_summary.py [--date 20261130]
"""
import argparse
import datetime
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

P = Path(__file__).resolve().parents[1]
O, R = P/'optimizations', P/'reports'
sys.path.insert(0, str(P/'scripts'))
from flow_fields import read_zones

p = argparse.ArgumentParser()
p.add_argument('--date', default=time.strftime('%Y%m%d'))
a = p.parse_args()

def present(f):
    try: return f.exists()
    except OSError: return False

QUEUE = re.findall(r"'(run_0\d\d_[^']+)'", (O/'comparisons/kkt_20261128/kkt_queue2.py').read_text().split('ORDER = ')[1].split(']')[0])
TAG = 'kkt_20261128/kkt_queue2.py'
CAPS = json.loads((O/'comparisons/kkt_20261128/cap_decision.json').read_text())['caps']  # the loss caps set on 11-28

def round_dir(link, r):
    """A summary round's folder: its 'dir', else the folder of that name (the run's own first, then a branch_*) whose
    history has the summary's evaluation count (an old summary of run_038 lists branch_xmax020/r10 as 'r10')."""
    if r.get('dir'): return Path(r['dir'])
    for d in [link/r['run']] + sorted(link.glob(f"branch_*/{r['run']}")):
        if present(d/'history.jsonl') and sum(1 for l in (d/'history.jsonl').read_text().splitlines() if l.strip()) == r['evaluations']: return d
    return link/r['run']

def summary_dir(run):
    """The run's newest readable summary: summary/, or a dated summary_YYYYMMDD/ drawn when summary/ was unusable
    (run_024's summary/chain_summary.json was torn by the crash of 11-29)."""
    ok = [d for d in [run/'summary', *sorted(run.glob('summary_2*'))]
          if present(d/'chain_summary.json') and present(d/'plots/chain_iterates_last.png')]
    return max(ok, key=lambda d: (d/'chain_summary.json').stat().st_mtime, default=None)

def settings_of(rdir):
    """The round's settings.json, else the nearest earlier round's (a same-grid round may not write one)."""
    for r in [rdir]+sorted((x for x in rdir.parent.glob('r[0-9]*') if x.name < rdir.name), reverse=True):
        if present(r/'settings.json'): return json.loads((r/'settings.json').read_text())
    raise FileNotFoundError(rdir)

def psqp_exit(rdir):
    """ITERM and the exit line's G, C of a round's PSQP.out, or None."""
    t = (rdir/'PSQP.out').read_text(errors='replace') if present(rdir/'PSQP.out') else ''
    m = re.search(r'EXIT FROM PSQP.*?C=\s*(\S+)\s+G=\s*(\S+)\s+ITERM=\s*(-?\d+)', t, re.S)
    return (int(m[3]), float(m[2]), float(m[1])) if m else None

def running(run):
    """The round of the run whose solver is running (it may have no iterate yet), or None."""
    out = subprocess.run(['pgrep', '-af', f'{run.name}/r[0-9][^/ ]*/source/run_slip_optimization.py'], capture_output=True, text=True).stdout
    m = re.findall(rf'{run.name}/(r[0-9][^/ ]*)/source/run_slip_optimization.py', out)
    return sorted(set(m))[-1] if m else None

def describe(s):
    """The run's problem in a few words, from its settings."""
    c0 = s['reference_chord_m']; parts = []
    if s.get('max_clc_m') is not None:
        parts.append(('min suction' if s.get('min_suction') else 'min loss') + f" at −C_Lc ≥ {-s['max_clc_m']:.1f}")
    if s.get('drag_cap', 10) < 5: parts.append(f"C_Dc ≤ {c0*s['drag_cap']:.2f}")
    if s.get('loss_cap') is not None: parts.append(f"C_pt loss ≤ {s['loss_cap']:.4f}")
    if s.get('cp_min') is not None: parts.append(f"C_p,min ≥ {s['cp_min']:g}".replace('-', '−'))
    if str(s.get('ground_boundary', '')).startswith('none'): parts.append('free air')
    elif abs(s['box_m']['ymin']-.05) > 1e-9: parts.append(f"floor {s['box_m']['ymin']*1e3:g} mm")
    return ', '.join(parts) or 'max downforce'

def record(run):
    sd = summary_dir(run)
    if sd is None: return None
    summ = json.loads((sd/'chain_summary.json').read_text())
    q = summ['iterates'][-1]; rr = summ['runs'][q['run']]; last = summ['runs'][-1]
    rdir = round_dir(run, rr)
    it = rdir/'iterates'/f"eval_{q['evaluation']:03d}"
    res = json.loads((it/'result.json').read_text())
    s = settings_of(rdir)
    xy = np.loadtxt(it/'surface_geometry.csv', delimiter=',', skiprows=1)[:, :2]
    ex = psqp_exit(round_dir(run, last))
    end = last.get('psqp_exit', ex[0] if ex else None)
    free_air = str(s.get('ground_boundary', '')).startswith('none')
    if s.get('cp_min') is not None and res.get('cp_min_ks') is not None: cp, cp_kind = res['cp_min_ks'], 'KS'
    elif present(it/'flow_000_vol.cgns'): cp, cp_kind = float(read_zones(it/'flow_000_vol.cgns')['near']['CoefPressure'][:, 0].min()), 'wall'
    else: cp, cp_kind = None, None
    loss_def = s.get('outlet_loss', {})
    corrected = loss_def.get('reference') == 'inlet' and loss_def.get('plane_points') == 'offset'
    ours = [r for r in run.glob('r[0-9]*') if present(r/'command.txt') and TAG in (r/'command.txt').read_text()]
    live = running(run)
    if end == 4: status = 'kkt'
    elif live: status = 'running'
    elif run.name in QUEUE and not ours: status = 'waiting'
    elif run.name in QUEUE: status = 'queued'   # between rounds, or stopped by hand
    else: status = 'stopped'
    plots = sd/'plots'
    label, note = describe(s), ''
    if status == 'waiting':
        note = 'state from the 11-22 chain' + ('' if corrected else ', legacy loss definition')
        if run.name in CAPS:
            label = f"C_pt loss ≤ {CAPS[run.name]:.4f}"
            note += f"; that chain ran under the old cap {s['loss_cap']:.4f}"
    rel = lambda f: '../'+str(f.relative_to(P)) if present(f) else None
    return dict(
        id=run.name, num=run.name[4:7], tail=run.name[8:], label=label, note=note, status=status, round=rdir.name,
        in_queue=run.name in QUEUE, live=live,
        exit=end, G=q.get('psqp_G'), C=q.get('psqp_C'), tolg=last.get('tolg') or 1e-4, tolc=last.get('tolc') or 1e-6,
        down=-q['cl_c'], cd=q['cd_c'], loss=q.get('cpt_loss_outlet'), loss_def='corrected' if corrected else 'legacy',
        cp=cp, cp_kind=cp_kind, clearance_mm=res.get('minimum_clearance_m', np.nan)*1e3, floor_mm=s['box_m']['ymin']*1e3,
        free_air=free_air, feasible=bool(res.get('feasible')), iterates=len(summ['iterates']),
        rounds=[r['run'] for r in summ['runs']],
        as_of=datetime.datetime.fromtimestamp((it/'result.json').stat().st_mtime).strftime('%m-%d %H:%M'),
        box=s['box_m'], section=np.round(xy, 5).tolist(),
        img=dict(last=rel(plots/'chain_iterates_last.png'), gif=rel(plots/'chain_iterates.gif'),
                 history=rel(plots/'chain_history.png')))

runs = []
for run in sorted(O.glob('run_0*')):
    try: r = record(run)
    except Exception as e: print(f'{run.name}: left out ({type(e).__name__}: {e})', file=sys.stderr); continue
    if r: runs.append(r); print(f"{r['num']} {r['status']:8s} {r['round']:5s} exit {r['exit']} G {r['G']} C {r['C']} "
                              f"down {r['down']:.4f} cd {r['cd']:.4f} loss {r['loss']} ({r['loss_def']}) cp {r['cp']} "
                              f"({r['cp_kind']}) {r['label']}")

CHARTS = [
    dict(id='drag', n=2, title='Drag sweep', runs=['016', '017', '018', '028', '029'], x='cd', y='down',
         xlabel='Drag C_Dc', ylabel='Downforce −C_Lc',
         lede='Maximum downforce under a cap on drag. Each run sits on its cap at KKT, so the points trace the downforce–drag front.'),
    dict(id='loss', n=3, title='Loss sweep', runs=['016', '019', '020', '021', '030'], x='loss', y='down',
         xlabel='Outlet C_pt loss', ylabel='Downforce −C_Lc',
         lede='Maximum downforce under a cap on the outlet total-pressure loss. The caps of 019, 020, 021 and 030 are 75, 50, 25 '
              'and 15 % of run_016\'s loss on the corrected definition (0.0340), set on 11-28; earlier numbers for these runs '
              'used other caps and are not comparable.'),
    dict(id='floor', n=4, title='Floor sweep', runs=['016', '022', '023', '024', '035'], x='floor', y='down',
         xlabel='Lowest allowed height of the section, box floor (mm)', ylabel='Downforce −C_Lc',
         lede='Maximum downforce with the regulation box\'s floor lowered from 50 mm (run_016) toward the ground, and in free air '
              '(run_035, no ground). Since 11-30, run_023 and run_024 have used light-smoothing grids (pyHyp volSmoothIter 5), '
              'because the trailing edge they turn up against the box\'s back face inverts the standard grid. For the same '
              'shape these read about 0.009 lower in C_Lc (0.4 %) than the standard grid.'),
    dict(id='cp', n=5, title='Minimum C_p sweep', runs=['016', '025', '026', '027'], x='cp', y='down',
         xlabel='Surface C_p,min of the final design', ylabel='Downforce −C_Lc',
         lede='Maximum downforce with a floor on the surface pressure coefficient (the suction peak). C_p,min is ADflow\'s KS '
              'aggregate for the runs that constrain it, and the lowest wall-cell C_p for run_016 (within about 0.02 of the KS value).'),
    dict(id='minloss', n=6, title='Minimum loss at a downforce floor, C_p,min ≥ −4', runs=['036', '037', '038', '039'], x='down', y='loss',
         trim=['min loss at ', ', C_p,min ≥ −4'],
         xlabel='Downforce −C_Lc', ylabel='Outlet C_pt loss (minimized)',
         lede='Minimum outlet loss for a required downforce, all with C_p,min ≥ −4. Each run\'s downforce sits on its floor at KKT.'),
]

data = json.dumps(dict(runs=runs, charts=CHARTS, generated=time.strftime('%Y-%m-%d %H:%M')), separators=(',', ':'))
html = (Path(__file__).parent/'results_summary_template.html').read_text().replace('/*DATA*/null', data)
out = R/f'results_summary_{a.date}.html'
out.write_text(html)
print(out, f'{out.stat().st_size/1e3:.0f} kB', len(runs), 'runs')
