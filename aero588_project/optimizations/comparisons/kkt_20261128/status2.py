"""One line per run of kkt_queue2.py: its newest round, where PSQP is, and whether it met KKT (python3 status2.py)."""
import json
import re
import time
from pathlib import Path

def present(p):
    """p.exists(), but False for an entry the file system cannot read (e.g. torn by the crash of 11-29 12:25)."""
    try: return p.exists()
    except OSError: return False

def exit_of(r):
    """PSQP's inform of a finished round (run_complete.json, else optimizer_exit.json), or None."""
    for f in (r/'run_complete.json', r/'optimizer_exit.json'):
        try: return json.loads(f.read_text()).get('inform')
        except (OSError, ValueError): pass
    return None

O = Path('/home/lingxiao77/AER588/aero588_project/optimizations')
TAG = 'kkt_20261128/kkt_queue2.py'
ORDER = re.findall(r"'(run_0\d\d_[^']+)'", (Path(__file__).parent/'kkt_queue2.py').read_text().split('ORDER = ')[1].split(']')[0])
for name in ORDER:
    rounds = sorted((r for r in (O/name).glob('r[0-9]*') if (r/'command.txt').exists() and TAG in (r/'command.txt').read_text()),
                    key=lambda r: r.stat().st_mtime)
    if not rounds: print(f'{name[:7]} waiting'); continue
    kkt = [r.name for r in rounds if (exit_of(r) or {}).get('value') == 4]
    r = rounds[-1]
    rows = [json.loads(l) for l in (r/'history.jsonl').read_text().splitlines() if l.strip()] if (r/'history.jsonl').exists() else []
    its = sorted(int(d.name[5:]) for d in (r/'iterates').glob('eval_*') if present(d/'design.json'))
    line = f"{name[:7]} {r.name} ({len(rounds)} rounds): {len(rows)} evals ({sum(x['cfd_failed'] for x in rows)} failed), {len(its)} iterates"
    if its:
        q = json.loads((r/'iterates'/f'eval_{its[-1]:03d}'/'result.json').read_text())
        line += (f"; newest C_L c {.5*q['cl']:.4f} C_D c {.5*q['cd']:.4f} loss {q['cpt_loss_outlet']:.5f}"
                 + (f" Cp_min {q['cp_min_ks']:.3f}" if q.get('cp_min_ks') is not None else '') + f" feasible {q['feasible']}")
    t = (r/'PSQP.out').read_text(errors='replace') if (r/'PSQP.out').exists() else ''
    g, c, nit = re.findall(r'\sG=\s*(\S+)', t), re.findall(r'\sC=\s*(\S+)', t), re.findall(r'NIT=\s*(\d+)', t)
    if nit: line += f"; PSQP NIT {nit[-1]} G {g[-1]} C {c[-1]}"
    if rows: line += f"; {(time.time()-(r/'history.jsonl').stat().st_mtime)/60:.0f} min since an evaluation"
    if kkt: line += f"  ** KKT in {', '.join(kkt)} **"
    elif exit_of(r): line += f"; ended, inform {exit_of(r)}"
    print(line)
