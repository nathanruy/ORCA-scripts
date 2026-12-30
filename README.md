# orca-tools

Command-line scripts for everyday work with [ORCA](https://www.faccts.de/orca/) quantum chemistry jobs: checking results, following relaxed scans, and keeping job folders tidy. I use them in computational chemistry research on reaction mechanisms.

| Script | What it does |
|---|---|
| `orca_summary.py` | Status, optimization and SCF cycles, energies, frequencies, spin populations and scan points from one or more `.out` files. `--table` gives one CSV row per file. |
| `scan_geoms.py` | Turns a relaxed scan into a multi-frame `.xyz` movie and an energy profile (`.svg`). |
| `scan_frags.py` | Adds up charge and spin per molecular fragment at each scan point, and says when an H moves or a bond forms or breaks. |
| `scan2d_map.py` | Heatmap, CSV and JSON for a scan over two bonds. Every energy is checked against ORCA's own summary table. |
| `orcalastxyz` | Prints the last geometry in an `.out` file as `.xyz`. |
| `aimnet2orca.py` | Converts AIMNet2 extended `.xyz` files to plain `.xyz` for ORCA. |
| `organize-jobdir` | Sorts inputs, `.gbw` and SLURM files into subfolders. Has a dry run and logs each move so it can be undone. |

The scan and summary scripts read only the `.out` file, so they still work when the scratch files are gone. Atom numbers are 0-based, as ORCA prints them.

## Requirements

- Python 3.9 or newer. Only `scan2d_map.py` needs a package: `pip install matplotlib`.
- `organize-jobdir` needs bash and GNU tools (Linux). `orcalastxyz` needs bash and awk.
- Written for ORCA 6 output.

## Try it

```bash
python3 scripts/orca_summary.py examples/water_optfreq.out
python3 scripts/scan_geoms.py -o results examples/h-transfer_scan.out
python3 scripts/scan_frags.py examples/h-transfer_scan.out
python3 scripts/scan2d_map.py examples/h-transfer_2d-scan.out -o results
scripts/organize-jobdir -n path/to/job      # -n = dry run, changes nothing
```

`scan_frags.py` on the example, where a hydrogen moves from carbon to oxygen and the unpaired electron ends up on carbon:

```text
== examples/h-transfer_scan.out
  fragments (tracked by heavy atoms; the H on them come along):
    A = CH4        C0
    B = HO         O5

  MULLIKEN   q = charge, s = spin  (summed over the fragment's atoms)
 step Bond(5,4) │      A: CH4       │       B: HO       │ what changed since the previous step
                │   q        s      │   q        s      │
──────────────────────────────────────────────────────────────────────────────────────────────
   1     1.6000 │ +0.000   +0.000   │ +0.000   +1.000   │
   2     1.4000 │ +0.030   +0.100   │ -0.030   +0.900   │
   3     1.2000 │ -0.090   +0.400*  │ +0.090   +0.600*  │ H4 moved  C0 → O5  (A → B)
   5     1.0000 │ -0.000   +1.000*  │ +0.000   +0.000*  │

  * = an H moved in or out, so the formula differs from the header
  2 H atom(s) sit within 1.40 A of two heavy atoms; --details lists them
```

**The files in `examples/` are synthetic.** They copy ORCA's layout, but the numbers are invented and no calculation was run. `examples/make_examples.py` writes them.

## Tests

```bash
pip install pytest matplotlib
python3 -m pytest
```

## Limits

- `orca_summary.py` lists only the first coordinate of a 2-D scan. Use `scan2d_map.py` for those.
- `scan_frags.py` decides what is bonded from distances alone (cutoffs are adjustable), and it needs spin populations, so closed-shell runs give no table.
- `organize-jobdir` can't see the job queue. Don't run it on a folder with pending jobs.

## How this was made

These scripts came out of problems in my own research. Much of the code was written with an AI assistant (Claude), under my direction. The tests check them against the synthetic examples.
