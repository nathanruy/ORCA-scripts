#!/usr/bin/env python3
"""Pull the converged geometry of every relaxed-scan point out of an ORCA .out (ORCA 5 or 6).

usage: scan_geoms.py [-o OUTDIR] [--all] [--split] <scan.out> [more.out ...]

For each scan.out it writes, into OUTDIR (default: current directory):
  <name>_scan-converged.xyz   multi-frame xyz, one frame per converged scan point, in scan order.
                              Comment line = "<E in Eh>  step N  <coordinate>=<value>  dE=... kcal/mol  <S**2>=..."
                              (energy first, the way Molden/Chemcraft/Jmol expect it).
                              Open in Avogadro 2 and use the Animation tool to step through the points.
  <name>_scan-converged.svg   energy profile (dE vs scan coordinate, kcal/mol, relative to the first converged
                              point), each point labeled with its step number. Open in any browser.
  --split                     also write <name>_scan-step<NN>.xyz, one file per point.
  --all                       keep points whose optimization did NOT converge (marked UNCONVERGED, drawn hollow).

The geometry for a point is the one printed after "FINAL ENERGY EVALUATION AT THE STATIONARY POINT", and the
energy is that point's last FINAL SINGLE POINT ENERGY. Unconverged points fall back to their last geometry.
Reads only the .out, so it works even when the .xyz/.relaxscanact.dat side files were never copied back.
Prints one row per point; "local max" just marks a point higher in energy than both converged neighbours.
"""
import sys, os, re
from html import escape

HARTREE_TO_KCAL = 627.5095


def coords_after(lines, i):
    """Atoms of the 'CARTESIAN COORDINATES (ANGSTROEM)' block whose header is at line i."""
    atoms = []
    for l in lines[i + 2:]:
        p = l.split()
        if len(p) != 4:
            break
        atoms.append((p[0], p[1], p[2], p[3]))
    return atoms


def parse(path):
    # newline='' + split on '\n' only, so reported line numbers match grep -n / less. Default text mode turns
    # every stray '\r' into a line break (e.g. syslog broadcasts the node writes into the .out), shifting them.
    lines = open(path, errors='replace', newline='').read().split('\n')
    starts = [i for i, l in enumerate(lines) if 'RELAXED SURFACE SCAN STEP' in l]
    points = []
    for k, s in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(lines)
        # coordinate line(s) between the step header and the closing row of stars (several for 2D scans)
        coord = []
        for l in lines[s + 1:s + 10]:
            m = re.search(r'\*\s+(.+?)\s*:\s*(-?\d+\.\d+)\s*\*', l)
            if m:
                coord.append((re.sub(r'\s+', '', m.group(1)), float(m.group(2))))
            elif l.strip().startswith('****'):
                break
        chunk = range(s, end)
        conv = any('THE OPTIMIZATION HAS CONVERGED' in lines[i] for i in chunk)
        geo_hdr = [i for i in chunk if lines[i].startswith('CARTESIAN COORDINATES (ANGSTROEM)')]
        final = [i for i in chunk if 'FINAL ENERGY EVALUATION AT THE STATIONARY POINT' in lines[i]]
        if final:
            geo_hdr = [i for i in geo_hdr if i > final[-1]] or geo_hdr
        e = [(i, float(lines[i].split()[-1])) for i in chunk if lines[i].startswith('FINAL SINGLE POINT ENERGY')]
        s2 = [lines[i].split()[-1] for i in chunk if lines[i].startswith('Expectation value of <S**2>')]
        cycles = sum('GEOMETRY OPTIMIZATION CYCLE' in lines[i] for i in chunk)
        if not geo_hdr or not e:
            continue  # point still running, nothing usable yet
        points.append(dict(step=k + 1, coord=coord, conv=conv, cycles=cycles,
                           atoms=coords_after(lines, geo_hdr[-1]),
                           E=e[-1][1], Eline=e[-1][0] + 1, s2=s2[-1] if s2 else '-'))
    return points


def svg_profile(points, title):
    W, H, L, R, T, B = 760, 460, 70, 20, 40, 55
    x = [p['coord'][0][1] if p['coord'] else p['step'] for p in points]
    y = [p['dE'] for p in points]
    x0, x1 = min(x), max(x)
    y0, y1 = min(y), max(y)
    if x1 == x0: x1 = x0 + 1
    if y1 == y0: y1 = y0 + 1
    py = 0.08 * (y1 - y0); y0 -= py; y1 += py
    sx = lambda v: L + (v - x0) / (x1 - x0) * (W - L - R)
    sy = lambda v: T + (y1 - v) / (y1 - y0) * (H - T - B)
    xlab = points[0]['coord'][0][0] + ' (Å / °)' if points[0]['coord'] else 'scan step'
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="12">',
         f'<rect width="{W}" height="{H}" fill="white"/>',
         f'<text x="{W/2}" y="20" text-anchor="middle" font-size="13">{escape(title)}</text>',
         f'<line x1="{L}" y1="{H-B}" x2="{W-R}" y2="{H-B}" stroke="black"/>',
         f'<line x1="{L}" y1="{T}" x2="{L}" y2="{H-B}" stroke="black"/>',
         f'<text x="{(L+W-R)/2}" y="{H-12}" text-anchor="middle">{xlab}</text>',
         f'<text x="16" y="{(T+H-B)/2}" text-anchor="middle" transform="rotate(-90 16 {(T+H-B)/2})">'
         f'ΔE vs first converged point (kcal/mol)</text>']
    for t in range(6):
        xv, yv = x0 + t * (x1 - x0) / 5, y0 + t * (y1 - y0) / 5
        o.append(f'<text x="{sx(xv)}" y="{H-B+16}" text-anchor="middle">{xv:.3f}</text>')
        o.append(f'<text x="{L-6}" y="{sy(yv)+4}" text-anchor="end">{yv:.2f}</text>')
        o.append(f'<line x1="{L}" y1="{sy(yv)}" x2="{W-R}" y2="{sy(yv)}" stroke="#ddd"/>')
    o.append('<polyline fill="none" stroke="#4477aa" stroke-width="1.5" points="'
             + ' '.join(f'{sx(a):.1f},{sy(b):.1f}' for a, b in zip(x, y)) + '"/>')
    for p, a, b in zip(points, x, y):
        fill = '#4477aa' if p['conv'] else 'white'
        o.append(f'<circle cx="{sx(a):.1f}" cy="{sy(b):.1f}" r="4" fill="{fill}" stroke="#4477aa" stroke-width="1.5">'
                 f'<title>step {p["step"]}: {a:.4f}, {b:+.2f} kcal/mol, &lt;S²&gt; {p["s2"]}</title></circle>')
        o.append(f'<text x="{sx(a):.1f}" y="{sy(b)-8:.1f}" text-anchor="middle" font-size="10">{p["step"]}</text>')
    o.append('</svg>')
    return '\n'.join(o) + '\n'


def main(args):
    outdir, keep_all, split = '.', '--all' in args, '--split' in args
    if '-o' in args:
        i = args.index('-o')
        if i + 1 >= len(args):
            sys.exit(__doc__)
        outdir = args[i + 1]
        del args[i:i + 2]
    files = [a for a in args if a not in ('--all', '--split')]
    if not files:
        sys.exit(__doc__)
    os.makedirs(outdir, exist_ok=True)
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        pts = parse(f)
        print(f'== {f}')
        if not pts:
            print('  no relaxed-scan points found\n')
            continue
        n_conv = sum(p['conv'] for p in pts)
        use = pts if keep_all else [p for p in pts if p['conv']]
        if not use:
            print(f'  {len(pts)} points, none converged; nothing written (use --all to keep them)\n')
            continue
        E_ref = use[0]['E']
        for p in use:
            p['dE'] = (p['E'] - E_ref) * HARTREE_TO_KCAL
        print(f'  {len(pts)} points, {n_conv} converged, writing {len(use)}'
              f'  (dE = (E - {E_ref:.9f}) x {HARTREE_TO_KCAL}, step {use[0]["step"]} is the reference)')
        print('  step  coordinate              conv  cycles   E (Eh) [.out line]          dE (kcal/mol)  <S**2>')
        for j, p in enumerate(use):
            c = '  '.join(f'{n}={v:.4f}' for n, v in p['coord']) or '?'
            nb = [use[k]['E'] for k in (j - 1, j + 1) if 0 <= k < len(use) and use[k]['conv']]
            peak = '  local max' if p['conv'] and len(nb) == 2 and p['E'] > max(nb) else ''
            print(f'  {p["step"]:4d}  {c:<22s}  {"yes" if p["conv"] else "NO ":>4s}  {p["cycles"]:6d}   '
                  f'{p["E"]:.9f} [{p["Eline"]}]   {p["dE"]:+9.2f}     {p["s2"]}{peak}')
        frames = []
        for p in use:
            c = '  '.join(f'{n}={v:.4f}' for n, v in p['coord'])
            tag = '' if p['conv'] else '  UNCONVERGED'
            frame = [str(len(p['atoms'])),
                     f'{p["E"]:.9f}  step {p["step"]}  {c}  dE={p["dE"]:+.2f} kcal/mol  <S**2>={p["s2"]}{tag}']
            frame += [f'{a:<2s} {float(x):14.8f} {float(y):14.8f} {float(z):14.8f}' for a, x, y, z in p['atoms']]
            frames.append('\n'.join(frame) + '\n')
            if split:
                open(os.path.join(outdir, f'{name}_scan-step{p["step"]:02d}.xyz'), 'w').write(frames[-1])
        xyz = os.path.join(outdir, f'{name}_scan-converged.xyz')
        svg = os.path.join(outdir, f'{name}_scan-converged.svg')
        open(xyz, 'w').write(''.join(frames))
        open(svg, 'w').write(svg_profile(use, name))
        print(f'  wrote {xyz}\n  wrote {svg}' + (f'\n  wrote {len(use)} per-step .xyz files' if split else '') + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])
