#!/usr/bin/env python3
"""2-D relaxed-scan map from an ORCA .out (two `Scan B ...` lines in %geom).

usage: scan2d_map.py SCAN.out [-o OUTDIR]      (needs matplotlib; both scan coordinates must be bonds)

Writes into OUTDIR (default cwd):
  <name>_2d.csv    one row per grid point: step, target + measured distances, E (Eh) with its .out line,
                   dE (kcal/mol vs the lowest grid point), <S**2>, opt cycles, converged flag
  <name>_2d.json   same data + the cross-check against ORCA's summary table (for web pages)
  <name>_2d.svg/.png  heatmap: one cell per grid point, dE printed in each cell. No interpolation/smoothing.

Energy per point = that step's last FINAL SINGLE POINT ENERGY (via scan_geoms.parse), which is ORCA's
'Actual Energy' (includes D3 and SMD terms). Every value is checked against the
"The Calculated Surface using the 'Actual Energy'" table at the end of the .out; a mismatch > 1e-7 Eh aborts.
Atom numbers are ORCA's 0-based numbers.
"""
import sys, os, re, json, math, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_geoms import parse, HARTREE_TO_KCAL


def dist(atoms, a, b):
    pa, pb = atoms[a], atoms[b]
    return math.sqrt(sum((float(pa[k]) - float(pb[k])) ** 2 for k in (1, 2, 3)))


def summary_table(path):
    lines = open(path, errors='replace', newline='').read().split('\n')
    hdr = [i for i, l in enumerate(lines) if "The Calculated Surface using the 'Actual Energy'" in l]
    if not hdr:
        return [], None
    rows = []
    for i in range(hdr[-1] + 1, len(lines)):
        p = lines[i].split()
        if len(p) != 3:
            break
        rows.append((float(p[0]), float(p[1]), float(p[2]), i + 1))
    return rows, hdr[-1] + 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('-o', '--outdir', default='.')
    a = ap.parse_args()
    name = os.path.splitext(os.path.basename(a.out))[0]
    pts = parse(a.out)
    # bond pairs from the step header, e.g. "Bond(19,1)" -> (19, 1)
    if not pts:
        sys.exit(f'{a.out}: no relaxed-scan points found')
    if len(pts[0]['coord']) != 2 or not all(c[0].startswith('Bond') for c in pts[0]['coord']):
        sys.exit(f'{a.out}: need a scan over exactly two bonds, found {[c[0] for c in pts[0]["coord"]]}')
    pairs = [tuple(int(x) for x in re.findall(r'\d+', c[0])) for c in pts[0]['coord']]
    labels = []
    for (i, j) in pairs:
        el = pts[0]['atoms']
        labels.append(f"{el[j][0]}{j}–{el[i][0]}{i}")  # ORCA prints (19, 1); show as C1–O19
    table, table_line = summary_table(a.out)
    if len(table) != len(pts):
        sys.exit(f'summary table has {len(table)} rows but {len(pts)} points were parsed (scan not finished?)')
    emin = min(p['E'] for p in pts)
    pmin = min(pts, key=lambda p: p['E'])
    rows = []
    for p, t in zip(pts, table):
        v1, v2 = p['coord'][0][1], p['coord'][1][1]
        if abs(v1 - t[0]) > 1e-6 or abs(v2 - t[1]) > 1e-6:
            sys.exit(f"step {p['step']}: coordinates {v1}, {v2} do not match the summary table {t[:2]}")
        if abs(p['E'] - t[2]) > 1e-7:
            sys.exit(f"step {p['step']}: energy {p['E']} does not match the summary table {t[2]}")
        de = (p['E'] - emin) * HARTREE_TO_KCAL
        rows.append(dict(step=p['step'], t1=v1, t2=v2,
                         r1=round(dist(p['atoms'], *pairs[0]), 4), r2=round(dist(p['atoms'], *pairs[1]), 4),
                         E=p['E'], Eline=p['Eline'], table_line=t[3], dE=round(de, 2),
                         s2=p['s2'], cycles=p['cycles'], conv=p['conv']))
    os.makedirs(a.outdir, exist_ok=True)
    base = os.path.join(a.outdir, name + '_2d')
    with open(base + '.csv', 'w') as f:
        f.write(f"step,{labels[0]}_target_A,{labels[1]}_target_A,{labels[0]}_measured_A,{labels[1]}_measured_A,"
                "E_Eh,E_out_line,dE_kcal_vs_min,S2,opt_cycles,converged\n")
        for r in rows:
            f.write(f"{r['step']},{r['t1']:.2f},{r['t2']:.2f},{r['r1']:.4f},{r['r2']:.4f},{r['E']:.9f},"
                    f"{r['Eline']},{r['dE']:.2f},{r['s2']},{r['cycles']},{r['conv']}\n")
    meta = dict(source=os.path.abspath(a.out), labels=labels, pairs=pairs, conversion=HARTREE_TO_KCAL,
                emin=emin, emin_step=pmin['step'], emin_line=pmin['Eline'], table_header_line=table_line,
                rows=rows)
    json.dump(meta, open(base + '.json', 'w'), indent=1)

    # ---- static figure ----
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    ramp = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']
    cmap = LinearSegmentedColormap.from_list('seqblue', ramp)
    xs = sorted({r['t2'] for r in rows}); ys = sorted({r['t1'] for r in rows})
    grid = [[None] * len(xs) for _ in ys]
    for r in rows:
        grid[ys.index(r['t1'])][xs.index(r['t2'])] = r
    vals = [[c['dE'] if c else float('nan') for c in row] for row in grid]
    vmax = max(r['dE'] for r in rows)
    fig, ax = plt.subplots(figsize=(6.4, 5.6), dpi=150)
    # cells are placed by grid index, so any scan spacing works
    im = ax.imshow(vals, origin='lower', cmap=cmap, vmin=0, vmax=vmax, aspect='equal')
    for iy, row in enumerate(grid):
        for ix, c in enumerate(row):
            if c is None:
                continue
            dark = c['dE'] > 0.55 * vmax
            ax.text(ix, iy + 0.12, f"{c['dE']:.1f}", ha='center', va='center', fontsize=10,
                    color='white' if dark else '#1a1a19')
            ax.text(ix, iy - 0.25, f"#{c['step']}", ha='center', va='center', fontsize=6.5,
                    color='#dfe9f7' if dark else '#555')
    ax.set_xticks(range(len(xs)), [f'{v:.2f}' for v in xs])
    ax.set_yticks(range(len(ys)), [f'{v:.2f}' for v in ys])
    ax.set_xlabel(f"{labels[1]} distance (Å)"); ax.set_ylabel(f"{labels[0]} distance (Å)")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label('ΔE (kcal/mol) vs lowest grid point'); cb.outline.set_visible(False)
    ax.set_title(f"{name}\nrelaxed 2-D scan, electronic E (ORCA 'Actual Energy'), 0 = step {pmin['step']}",
                 fontsize=8.5)
    fig.tight_layout()
    fig.savefig(base + '.svg'); fig.savefig(base + '.png')

    print(f"{'step':>4} {labels[0]+' tgt/meas':>18} {labels[1]+' tgt/meas':>19} {'E (Eh)':>15} {'line':>7} "
          f"{'dE':>6} {'<S2>':>9} cyc conv")
    for r in rows:
        print(f"{r['step']:>4} {r['t1']:>9.2f}/{r['r1']:.4f} {r['t2']:>10.2f}/{r['r2']:.4f} {r['E']:>15.8f} "
              f"{r['Eline']:>7} {r['dE']:>6.2f} {r['s2']:>9} {r['cycles']:>3} {r['conv']}")
    print(f"min E = {emin} (step {pmin['step']}, line {pmin['Eline']}); all {len(rows)} energies match ORCA summary table "
          f"(header line {table_line}); wrote {base}.{{csv,json,svg,png}}")


if __name__ == '__main__':
    main()
