# Running run 016 from a new start shape

Run 016 (`run_016_area050`) maximizes downforce from a level NACA 0012. The section area must stay at 50 % or more of the start's, there is no drag cap, the 20 FFD pairs move only up and down, and the incidence is locked. Run 040 repeated it from a rotated start, launched by `rotstart_queue.py` in this folder.

To try another start shape, copy that script, change the shape and the run name, and launch it. One run takes about 3.5 hours on 24 cores and about 1.5 GB of disk.

Results to compare against, both with the stopping rule your run will use:

| Run | Start | Best C_L c | Grids | Time |
|---|---|---:|---:|---:|
| `run_016_area050` | level | −2.228 | 4 | 3.3 h |
| `run_040_area050RotStart` | trailing edge at 2/3 of the box height | −2.230 | 3 | 3.3 h |

A new grid alone moved C_L c by up to 1 % in these two runs, so a difference of 0.02 between starts is within the grid noise. Run 016 was later continued to PSQP's own convergence test and ended at −2.241; the reports quote that value, and those extra rounds are not part of this recipe.

## Before you start

- **Environment:** Linux with the MACH-Aero packages (ADflow, pyGeo, IDWarp, pyOptSparse with PSQP, pyHyp, cgnsutilities), plus SciPy for the start shape and Matplotlib and Pillow for the plots. On the workstation this is `conda activate mdolab`.
- **Code:** branch `opt1031` at commit `8dce2290` or later (`git checkout opt1031 && git pull`).
- **Cores:** 24 free cores per run. The script pins lane A to cores 12–35 and lane B to cores 36–59.
- **Another machine:** everything below has only been run on the workstation. Read [On another machine](#on-another-machine) first.

## Steps

### 1. Copy the launcher

```bash
cd aero588_project/optimizations/comparisons
mkdir startshape_20261205
cp rotstart_20261125/rotstart_queue.py startshape_20261205/start_queue.py
```

The folder name is yours to choose, but it must sit directly under `comparisons/`: the script imports `lanes.py` and `floor_queue.py` from its neighbour folders.

### 2. Set the shape, the run and the notes

All three edits are in your `start_queue.py`.

**Shape.** Find `TE_FRACTION = 2/3` and set your value. It is the height of the trailing edge as a fraction of the box height. The script rotates and scales the level start so that it spans the box from front to back, its lowest point sits on the 50 mm floor, and its trailing edge is at that height. Values from 0.1 to 0.9 work; 0.217 is the level start and 2/3 is run 040. For a shape that is not a rotation, see [A shape that is not a rotation](#a-shape-that-is-not-a-rotation).

**Run.** Replace the two-entry `JOBS = {...}` block by one entry:

```python
JOBS = {'A': ('run_043_area050TE33Start', '--drag-cap 10', 'run_016_area050', 'no drag or loss cap')}
```

- The key is the lane: `'A'` runs on cores 12–35, `'B'` on cores 36–59.
- The name is the run folder. Runs go up to 042; agree on the next numbers with whoever else is launching runs.
- `--drag-cap 10` is run 016's "no drag cap". Leave it and the last two fields as they are.

**Notes.** The script writes how the run was made into the run's `source.txt` and `command.txt`, and those two files are the only record. Make them describe your run:

| Find | Replace with |
|---|---|
| `(2/3 of the box height)` | `({record['te_fraction_of_box_height']:.3f} of the box height)` |
| `is at 2/3 of the box height` | `is at {TE_FRACTION:.3f} of the box height` |
| `rotstart_20261125/rotstart_queue.py` (two places) | `startshape_20261205/start_queue.py` |

### 3. Preview the start

This builds the start grid without starting the solver. It takes about 10 seconds on one core.

```bash
cd startshape_20261205
python -c "
import json, pathlib
import start_queue as Q
design, record = Q.rotated_design()
print('grid built:', Q.start_grid(pathlib.Path('preview_grid').resolve(), design, record, Q.RC.HYP[0]))
print(json.loads(pathlib.Path('preview_grid/baseline.json').read_text())['surface'])
"
```

Check three things:

- It prints `grid built: True`. If not, the reason is in `preview_grid/remesh.log`.
- The surface runs from x = −0.0123 to 0.512 m and stays between y = 0.05 and 0.1881 m (the box).
- The section looks as you intended: `preview_grid/airfoil_coordinates.csv` holds its 289 points, and `preview_grid/source.txt` the note from step 2.

Then delete `preview_grid`; the launch builds its own grid inside the run folder.

### 4. Launch

With the environment active, from your folder:

```bash
setsid nohup taskset -c 12-63 python -u start_queue.py A > queue.log 2>&1 &
```

Always give the lane letter you used as the key in `JOBS`. The script then does the rest:

1. It builds the start grid and the run folder `optimizations/<run name>/`.
2. It starts the solver on 24 cores and checks the overset grid for orphan cells. If there are any, it rebuilds the grid with the next pyHyp setting as `r00b`, `r00c`, and so on.
3. It hands over to `scripts/run_chain.py`, which replaces the grid when it wears out (`r01`, `r02`, …) and ends the chain when a fresh grid no longer helps.

To run two shapes at once, make a second copy of the script with its job under the key `'B'`, and launch that copy with `B` and its own log file.

### 5. Watch it

| File | What it shows |
|---|---|
| `queue.log` (your folder) | One line per event; the `best C_L c` line at the end gives the best design |
| `optimizations/<run>/summary/run_chain.log` | Why each round stopped and which grid came next |
| `optimizations/<run>/summary/plots/` | `chain_history.png`, `chain_sections.png` and `chain_iterates.gif`, redrawn while the run goes |
| `optimizations/<run>/r00/run.log` | Solver output of the round |
| `optimizations/<run>/r00/history.jsonl` | One line per evaluation |

The first optimizer step shows up after about 25 minutes. Before it, the first solve starts from freestream and the run does a derivative check.

To stop a run, kill every process that carries its name:

```bash
pkill -f run_043_area050TE33Start
```

That ends the solver, the chain driver and the live plots. The launcher then draws the final plots and exits by itself after about two minutes.

### 6. Collect the result

- The best design is in `optimizations/<run>/rNN/best_feasible/` (`design.json`, `result.json`, `surface_geometry.csv`). The `best C_L c` line of `queue.log` names the round and gives C_L c, C_D c, area and clearance.
- To put the run in git, first copy `optimizations/run_040_area050RotStart/.gitignore` into the run folder. It keeps the flow solutions out, which leaves about 25 MB of the 1.5 GB. Then `git add` the run folder and your launcher folder.

## What a start shape must satisfy

- **It is the level start with its FFD control points moved.** A fresh set of airfoil coordinates cannot be dropped in: the thickness and chord constraints rely on the 289 surface points keeping their order.
- **It spans the box from front to back,** x = −0.0123 to 0.512 m. The control points only move up and down during the run, so the x-extent never changes. A shorter start is a different problem from run 016.
- **It sits inside the box in y,** between 0.05 and 0.1881 m.
- **It meets the other limits with room to spare:** area above 0.010775 m² (the level start has 0.02155 m²), thickness at least 2 mm everywhere, trailing-edge base at least 1.2 mm, trailing-edge angle at least 8°. Rotations and smooth bends of the level start keep all of these.

The area floor stays at 0.010775 m² whatever your start's own area is. It is 50 % of the level start's area, as in run 016, and the script already passes it.

## A shape that is not a rotation

Any move of the level start's 40 control points (20 stations, lower and upper) gives a valid start. Replace the whole function `rotated_design()` in your copy by the one below and write your move between the dashed lines. The example bends the rear up so the trailing edge ends 60 mm higher.

```python
def rotated_design():
    """The level start with its FFD control points moved; returns (design, record)."""
    lines = (LEVEL/'ffd.xyz').read_text().split('\n'); dims = [int(t) for t in lines[1].split()]
    vals = np.array(' '.join(lines[2:]).split(), float).reshape(3, -1)
    lat = np.stack([a.reshape(dims, order='F') for a in vals], -1)[:, :, 0, :2]  # (20 stations, lower/upper, x y), m
    new = lat.copy()
    # ---- your shape: move the control points. Example: the rear curved up, trailing edge 60 mm higher ----
    s = (lat[..., 0]-lat[..., 0].min())/np.ptp(lat[..., 0])  # 0 at the first station, 1 at the last
    new[..., 1] += 0.060*s**2
    shape = 'with the rear curved up: every control point raised by 60 mm x s^2, s = 0 to 1 from the first station to the last'
    # -------------------------------------------------------------------------------------------------------
    d = json.loads((LEVEL/'source_design.json').read_text())
    assert d['incidence'] == [-3.0] and len(d['shape_x']) == lat.shape[0]*2
    d['shape_x'] = (np.array(d['shape_x'])+(new[..., 0]-lat[..., 0]).ravel()).tolist()
    d['shape_y'] = (np.array(d['shape_y'])+(new[..., 1]-lat[..., 1]).ravel()).tolist()
    return d, {'shape': shape}
```

The rest of the script still reads the rotation's numbers, so three more lines change. These replace the three "Notes" edits of step 2:

1. In `job()`, replace the line that starts with `log(f"{name}: rotated start` by:
   ```python
   log(f"{name}: start {record['shape']}")
   ```
2. In `start_grid()`, replace the five-line `(grid/'source.txt').write_text(...)` statement by:
   ```python
   (grid/'source.txt').write_text(f"run_006 level start (run_016_area050/grids/r00_level_start/source_design.json) {record['shape']} "
                                  f"(comparisons/startshape_20261205/start_queue.py)\n")
   ```
3. In `setup_round()`, reword the sentence `but from a rotated start: … its lowest point on the floor` so it describes your shape, and change `rotstart_20261125/rotstart_queue.py` to your file.

Then preview as in step 3. A rotation, stretch or shift moves the section exactly as it moves the control points. A bend does not, because the section follows the FFD's spline: the example above lifts the lowest point from 0.050 to 0.054 m. Read the real extents from the preview.

## On another machine

None of this has been tested away from the workstation. These are the places that are tied to it:

- **Paths.** Two lines hold the workstation's path `/home/lingxiao77/AER588/aero588_project`: line 32 of your `start_queue.py` (ending in `/scripts`) and line 25 of `comparisons/area050_20261120/lanes.py`. Change both to your clone. Do not commit the change to `lanes.py`; it would break the workstation.
- **No spaces in the clone's path.** The launch commands are split on spaces.
- **Fewer than 24 cores.** Change these, the first three in your `start_queue.py` (the chain copies the rank count and the rankfile to every later round):
  - `mpirun -np 24` in `setup_round()`, and the words `24 ranks on cores {cores}` in the note below it.
  - The rankfile. Write a file `rankfile` in your folder with one line per rank (`rank 0=localhost slot=0`, `rank 1=localhost slot=1`, …) and set `RANKFILE = {'A': HERE/'rankfile'}`.
  - The time limits in `chain_running()`. The chain calls a round stalled when C_L c gains under 0.005 in 15 minutes, and hung when no evaluation finishes in 60 minutes. Both suit 24 cores. With N cores, scale both by 24/N: change `'--stall-minutes', '15'` and add `'--hang-minutes', '<minutes>'` next to it.
  - `taskset -c 12-63` in the launch command: use your own cores, or drop it.
- **MPI.** The command passes `--mca btl self,sm`, which is Open MPI 5's name for shared memory. If `mpirun` rejects `sm`, use `self,vader` (the Open MPI 4 name) or remove the option.
