"""Run the campaign runs 016-035 until PSQP's own KKT test is met (user, 2026-11-28: "anything from 16-35 that's not KKT,
please keep going until they are").

None of them is at a KKT point: every chain was ended by run_chain.py's stall rule, PSQP never exited by itself. Each run
continues as runs 036-039 did (comparisons/kkt_20261125/kkt_queue.py, whose round set-up this reuses): a round is a remesh
at the newest PSQP iterate of the run's last round, on the model those runs converged on (loss against an inlet plane,
plane points off the cell centres, solves to 1e-12, far field held in the warp with its top tilted 2e-3), PSQP from
shape variables +-1e-8 m, no stall rule. A round ends when PSQP exits: exit 4 (its KKT test, G <= 1e-4 and C <= 1e-6) ends
the run; any other exit, or a worn-out grid, starts the next round.
Endgame (run_038, 11-27): with solves to 1e-12 the loss reads to +-3e-7 of F, enough to stall PSQP at G 2-4e-4; a remesh
moves the KKT point (Cp_min ~0.006). So a round that ends near KKT (PSQP's last G <= NEAR_G, C <= NEAR_C) is followed by a
same-grid continuation (name +'t'): the newest iterate's design and flow as restart, --l2-convergence 1e-13, the
derivative checks reused; at most SAME_GRID of them in a row, then a remesh again.
Loss caps (019, 020, 021, 030): set on 11-20/21 as fractions of run_016's best loss (r02 eval 33, 0.020445), read on the
legacy planes against p0_inf. Re-read on that design's own grid and flow (cap_reference/): offset outlet points 4.8 Pa
lower (+12 %), and the inlet plane 20.9 Pa (0.011 q) above p0_inf, so the corrected loss is 0.0340, not ~0.023. Since the
cap's meaning depends on that, these runs wait (CAP_DECISION) until the cap is decided; the lanes take the others meanwhile.
Cp-limited runs (025-027) step at most 2 mm (--xmax 0.2): 038 cycled with 10 mm steps on the curved KS Cp_min (11-26).
Superseded runs left out: run_031_area050MinLossClc18 and run_032_area050MinLossClc16 (level starts, replaced by their
CapStart runs on 11-22, user's request).
Five lanes of 12 ranks (cores 4-15, 16-27, 28-39, 40-51, 52-63) take the runs in ORDER; helpers on cores 0-3.
Run with the MACH-Aero env, detached:
  setsid nohup taskset -c 0-3 python -u kkt_queue2.py > kkt2.log 2>&1 &
A restart follows the rounds already running (on their lane) and skips runs already at KKT.
"""
import json
import re
import shutil
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent/'kkt_20261125'))
import kkt_queue as KQ   # command(), new_round(), chain_rounds(), kkt_state(), last_record(); its EXTRA, FLAGS, START, WATCH

def present(p):
    """p.exists(), but False for an entry the file system cannot read (e.g. torn by the crash of 11-29 12:25)."""
    try: return p.exists()
    except OSError: return False
FQ, L, RC, O = KQ.FQ, KQ.L, KQ.RC, KQ.O

TAG = 'kkt_20261128/kkt_queue2.py'  # in each round's command.txt
ORDER = ['run_016_area050', 'run_027_area050CpMin4', 'run_029_area050DragCap002', 'run_024_area050Floor12p5mm',
         'run_021_area050CptLoss025', 'run_017_area050DragCap003', 'run_018_area050DragCap008', 'run_019_area050CptLoss075',
         'run_020_area050CptLoss050', 'run_022_area050Floor37p5mm', 'run_023_area050Floor25mm', 'run_025_area050CpMin8',
         'run_026_area050CpMin6', 'run_028_area050DragCap005', 'run_030_area050CptLoss015',
         'run_031_area050MinLossClc18CapStart', 'run_032_area050MinLossClc16CapStart', 'run_033_area050MinLossClc14CapStart',
         'run_034_area050MinLossClc12', 'run_035_area050FreeAir']
LANES = [list(range(c, c+12)) for c in (4, 16, 28, 40, 52)]
CAP_FRACTION = {'run_019_area050CptLoss075': .75, 'run_020_area050CptLoss050': .50, 'run_021_area050CptLoss025': .25,
                'run_030_area050CptLoss015': .15}
CAP_DECISION = HERE/'cap_decision.json'  # {"reference_loss": ..., "note": ...}: cap = fraction x reference_loss
SET = {r: ['--xmax', '0.2'] for r in ['run_025_area050CpMin8', 'run_026_area050CpMin6', 'run_027_area050CpMin4']}
# flags (with their value) a run's rounds go without: 031 r03's first solve (12-03) stalled in NK at 1.5e-7 of the residual
# for 2 h, as 036 r07 and 038 r03 did with --nk-switch-tol 1e-6 (kkt_20261125: their rounds without it solved)
# 035 r03, r03b, r03c (12-04) stalled the same way (1.1e-7, step 0.00), each for the 2 h of the hang rule
DROP = {'run_031_area050MinLossClc18CapStart': ['--nk-switch-tol'], 'run_035_area050FreeAir': ['--nk-switch-tol']}
NEAR_G, NEAR_C, SAME_GRID = 1e-3, 1e-5, 2
MAX_ROUNDS = 14
lock = threading.Lock()
def log(*w):
    with lock: L.log(*w)

def saved(rnd):
    return sorted(d for d in (rnd/'iterates').glob('eval_*') if present(d/'design.json'))

def ours(rnd):
    f = rnd/'command.txt'
    return f.exists() and TAG in f.read_text()

def last_round(link):
    """The chain's last round with a saved iterate (a round that saved none, e.g. one stopped at once, is passed over)."""
    rs = [r for r in KQ.chain_rounds(link) if saved(r)]
    return rs[-1] if rs else None

def psqp_end(rnd):
    """PSQP's last (G, C) of a round, or None."""
    f = rnd/'PSQP.out'
    if not f.exists(): return None
    t = f.read_text(errors='replace')
    g, c = re.findall(r'\sG=\s*(\S+)', t), re.findall(r'\sC=\s*(\S+)', t)
    try: return float(g[-1]), float(c[-1])
    except (IndexError, ValueError): return None

def ended_on_failures(rnd):
    """Whether the round's last evaluation failed (e.g. negative volumes: the grid can no longer follow the design)."""
    f = rnd/'history.jsonl'
    rows = [l for l in f.read_text().splitlines() if l.strip()] if f.exists() else []
    return bool(rows) and json.loads(rows[-1])['cfd_failed']

def cap_value(name):
    return CAP_FRACTION[name]*json.loads(CAP_DECISION.read_text())['reference_loss']

def template_of(name, rnd):
    w = (rnd/'command.txt').read_text().split('\n')[0].split()
    sets = list(SET.get(name, []))
    if name in CAP_FRACTION: sets += ['--loss-cap', f'{cap_value(name):.6f}']
    for k in range(0, len(sets), 2):
        flag, value = sets[k:k+2]
        if flag in w: w[w.index(flag)+1] = value
        else: w += [flag, value]
    for flag in DROP.get(name, []):
        if flag in w: del w[w.index(flag):w.index(flag)+2]
    return ' '.join(w)

def launch(root, cores, note):
    (root/'rankfile').write_text(''.join(f'rank {i}=localhost slot={c}\n' for i, c in enumerate(cores)))
    (root/'command.txt').write_text((root/'command.txt').read_text().rstrip('\n') + '\n' + note + '\n')
    FQ.subprocess.Popen((root/'command.txt').read_text().split('\n')[0], shell=True, cwd=root, stdout=(root/'run.log').open('w'),
                        stderr=FQ.subprocess.STDOUT, start_new_session=True)
    t = time.time()
    while not L.ranks(root) and time.time()-t < 600: time.sleep(10)
    return None if L.ranks(root) else 'the ranks never came up'

def same_grid_round(src, name, cores):
    """Continue `src` on its own grid from its newest iterate (design and flow), solves to 1e-13, checks reused."""
    root = src.parent/name
    root.mkdir()
    shutil.copytree(src/'source', root/'source', ignore=shutil.ignore_patterns('__pycache__', 'restart_vol.cgns'))
    newest = saved(src)[-1]
    w = (src/'command.txt').read_text().split('\n')[0].split()
    w[w.index('--root')+1] = str(root)
    w[[i for i, x in enumerate(w) if x.endswith('/source/run_slip_optimization.py')][0]] = str(root/'source/run_slip_optimization.py')
    w[w.index('-np')+1] = str(len(cores))
    for flag, value in [('--l2-convergence', '1e-13'), ('--restart-design', str(newest/'design.json')),
                        ('--restart-flow', str(newest/'flow_000_vol.cgns'))]:
        if flag in w: w[w.index(flag)+1] = value
        else: w += [flag, value]
    if '--reuse-checks' not in w: w.append('--reuse-checks')
    (root/'command.txt').write_text(' '.join(w) + '\n')
    return root, launch(root, cores, f"# same-grid continuation of {src.name} from {newest.name}, --l2-convergence 1e-13, checks reused; "
                                     f"KKT continuation, comparisons/{TAG}; {len(cores)} ranks on cores {cores[0]}-{cores[-1]}, {time.strftime('%c')}")

def remesh_round(link, src, name, template, cores):
    """KQ.new_round with this queue's note: remesh at src's newest iterate, PSQP from +-1e-8 m."""
    root, err = KQ.new_round(link, src, 0, name, template, cores)
    if root is not None and (root/'command.txt').exists():
        t = (root/'command.txt').read_text()
        (root/'command.txt').write_text(t.replace('comparisons/kkt_20261125/kkt_queue.py', f'comparisons/{TAG}'))
    return root, err

def at_kkt(link):
    return [r for r in link.glob('r[0-9]*') if ours(r) and (KQ.kkt_state(r) or (None,))[0] == 4]

def drive(name, cores):
    link = O/name
    done = at_kkt(link)
    if done: log(f'{name}: already at KKT ({done[0].name})'); return
    mine = sorted((r for r in link.glob('r[0-9]*') if ours(r)), key=lambda r: r.stat().st_mtime)
    running = [r for r in mine if L.ranks(r)]
    src = last_round(link)
    template = template_of(name, [r for r in KQ.chain_rounds(link) if not ours(r) and saved(r)][-1])  # the chain's own last command
    same_in_row = 0
    for k in range(MAX_ROUNDS):
        if k == 0 and running:
            root = running[-1]; log(f'{name}: following {root.name}, already running')
            same_in_row = 1 if root.name.endswith('t') else 0
        else:
            end = psqp_end(src) if ours(src) else None
            # a round that ended on failed evaluations needs a new grid, however small G is
            near = end is not None and end[0] <= NEAR_G and end[1] <= NEAR_C and same_in_row < SAME_GRID and not ended_on_failures(src)
            if near:
                rnd = src.name + 't'
                while (link/rnd).exists(): rnd = RC.retry_name(rnd)
                root, err = same_grid_round(src, rnd, cores); same_in_row += 1
                what = f'same-grid continuation of {src.name} (PSQP ended at G {end[0]:.0e}, C {end[1]:.0e})'
            else:
                rnd = RC.next_name(src.name)
                while (link/rnd).exists(): rnd = RC.retry_name(rnd)
                root, err = remesh_round(link, src, rnd, template, cores); same_in_row = 0
                what = f'remesh at {src.name} {saved(src)[-1].name}'
            if err:
                log(f'{name}: {rnd}: {err}' + (f'; see {root.name}/run.log' if root else '')); return
            log(f'{name}: started {root.name}: {what}, cores {cores[0]}-{cores[-1]}')
            # the new round last (it has no history yet); the GIF only when the round stops
            FQ.subprocess.Popen([FQ.PY, '-u', str(FQ.S/'live_plots.py'), '--out', str(link/'summary'), '--gif-every', '100000',
                                 *map(str, [r for r in KQ.chain_rounds(link) if r != root] + [root])],
                                stdout=(link/'summary/live_plots.log').open('a'), stderr=FQ.subprocess.STDOUT, start_new_session=True)
        why, go_on = RC.watch(root, KQ.WATCH)
        # a round stopped before its first evaluation (031 r03, 12-03: 2 h in a stalled first solve) has no history yet
        st, r, end = KQ.kkt_state(root), KQ.last_record(root) if (root/'history.jsonl').exists() else None, psqp_end(root)
        its = saved(root)
        summary = (f"{len(its)} iterates; last: C_L c {.5*r['cl']:.4f}, C_D c {.5*r['cd']:.4f}, loss {r['cpt_loss_outlet']:.6f}, "
                   f"Cp_min {r.get('cp_min_ks') or float('nan'):.3f}, feasible {r['feasible']}"
                   + (f"; PSQP G {end[0]:.1e} C {end[1]:.1e}" if end else '')) if r else 'no converged evaluation'
        if st and st[0] == 4:
            log(f'{name}: KKT MET in {root.name}: PSQP exit 4; {summary}'); break
        log(f'{name}: {root.name} ended: {why}' + (f' (PSQP exit {st[0]})' if st else '') + f'; {summary}')
        if not its:
            log(f'{name}: {root.name} saved no iterate; going on from {src.name}')
            if not go_on: log(f'{name}: stopping, needs a look'); return
            continue
        src = root
    else:
        log(f'{name}: {MAX_ROUNDS} rounds without KKT; stopping, needs a look')
    with (link/'summary/final_plots.log').open('w') as f:
        FQ.subprocess.run([FQ.PY, str(FQ.S/'plot_run_chain.py'), '--out', str(link/'summary'), *map(str, KQ.chain_rounds(link))],
                          stdout=f, stderr=FQ.subprocess.STDOUT)
        FQ.subprocess.run([FQ.PY, str(FQ.S/'plot_chain_gif.py'), '--out', str(link/'summary'), '--jobs', '4', '--max-frames', '300',
                           *map(str, KQ.chain_rounds(link))], stdout=f, stderr=FQ.subprocess.STDOUT)
    log(f'{name}: done')

def lane(cores, first):
    todo = first
    while True:
        with lock:
            ready = [n for n in QUEUE if n not in CAP_FRACTION or CAP_DECISION.exists()]
            name = todo.pop(0) if todo else (ready[0] if ready else None)
            if name in QUEUE: QUEUE.remove(name)
            waiting = bool(QUEUE)
        if name is None:
            if not waiting: return
            time.sleep(300); continue  # only loss-cap runs left, waiting for the cap decision
        try: drive(name, cores)
        except Exception as e:
            import traceback; log(f'{name}: driver error {type(e).__name__}: {e}\n{traceback.format_exc()}')

def lane_of_running(name):
    """The lane whose cores a running round of `name` uses, or None."""
    for r in (O/name).glob('r[0-9]*'):
        if ours(r) and L.ranks(r):
            first = int(re.search(r'slot=(\d+)', (r/'rankfile').read_text()).group(1))
            return next(i for i, c in enumerate(LANES) if c[0] == first)
    return None

if __name__ == '__main__':
    names = [n for n in ORDER if not sys.argv[1:] or any(a in n for a in sys.argv[1:])]
    firsts = [[] for _ in LANES]
    QUEUE = []
    for n in names:
        i = lane_of_running(n)
        (firsts[i] if i is not None else QUEUE).append(n)
    log('KKT queue 016-035:', ', '.join(names), '| following:', {i: f for i, f in enumerate(firsts) if f})
    threads = [threading.Thread(target=lane, args=(c, f)) for c, f in zip(LANES, firsts)]
    for t in threads: t.start(); time.sleep(30)  # stagger the remeshes
    for t in threads: t.join()
    log('KKT queue 016-035: all lanes done')
