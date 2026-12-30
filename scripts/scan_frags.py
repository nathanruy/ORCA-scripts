#!/usr/bin/env python3
"""Charge and spin per fragment at every point of an ORCA relaxed scan (or the end of a plain opt / SP).

usage: scan_frags.py [options] <job.out> [...]

Default output: ONE table, Mulliken charge (q) and spin (s) per fragment.
  One row per scan point, one q/s column pair per fragment, so you follow a fragment down its column.
  Fragments get letters (A, B, ...) and are tracked by their HEAVY atoms, so a column stays the same
  fragment when an H moves in or out (the cell is then marked *).
  The last column says what changed since the previous step, e.g.
      H24 moved  C7 → O34  (A → B)     H24 now sits on O34 instead of C7, so it went from fragment A to B
      A + B joined → D                 a heavy-atom bond formed between A and B; column D starts here
      A split → B + C                  a heavy-atom bond broke

options
  --loewdin          also print the Loewdin table
  --atoms [34,35]    also print per-atom Mulliken q/s; with no list: heavy atoms outside the largest fragment
  --details          also print fragment rules, total q/s, shared-H notes and the .out line numbers used
  --all              include scan points whose optimization did not converge (marked !)
  --blocks           old layout: one block per scan point with everything in it
  --csv FILE         write one row per (point, fragment) to FILE (Mulliken + Loewdin)
  --h-cutoff 1.40    H -> heavy atom assignment cutoff (A)
  --scale 1.20       heavy-heavy bond factor

Per point it uses the LAST "MULLIKEN/LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS" blocks of that scan step
(the ones after the converged geometry) and the last "CARTESIAN COORDINATES (ANGSTROEM)" block after
"FINAL ENERGY EVALUATION AT THE STATIONARY POINT". It reads only the .out file.

Fragments (atom numbers 0-based, as ORCA prints them):
  heavy-heavy   bonded if  d < scale x (r_cov,i + r_cov,j)      (default scale 1.20)
  H             goes to its NEAREST heavy atom if that distance is <= --h-cutoff (default 1.40 A);
                otherwise it is its own fragment. An H whose 2nd-nearest heavy atom is also within the cutoff
                is reported as "shared" (closest wins; distances printed so you can reassign by hand).
  H-H bonds (H2) are not detected; such an H shows up as its own fragment.
Fragment q / s = sum of the atomic Mulliken (and Loewdin) charges / spin populations of its atoms.

Line numbers printed are 1-based lines in the .out (they match grep -n / less).
"""
import sys, re, math, csv

R_COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'S': 1.05, 'Cl': 1.02, 'Br': 1.20,
         'Fe': 1.32, 'Cu': 1.32, 'P': 1.07, 'Si': 1.11, 'B': 0.84}


def pop_block(lines, i):
    q, s = [], []
    for l in lines[i + 2:]:
        m = re.match(r'\s*(\d+)\s+([A-Za-z]+)\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)', l)
        if not m:
            break
        q.append(float(m[3])); s.append(float(m[4]))
    return q, s


def coords(lines, i):
    el, X = [], []
    for l in lines[i + 2:]:
        p = l.split()
        if len(p) != 4:
            break
        el.append(p[0]); X.append(tuple(map(float, p[1:])))
    return el, X


def read_text(path):
    """Read in 1 MB chunks and show progress on stderr (terminal only): over a network mount a 20 MB .out
    takes ~30 s to arrive and the script would otherwise look hung. Decoding the bytes as UTF-8 without newline
    translation gives the same text as open(..., newline='')."""
    import os
    show = sys.stderr.isatty()
    try:
        total = os.path.getsize(path)
    except OSError:
        total = 0
    buf, got = [], 0
    with open(path, 'rb') as fh:
        while True:
            b = fh.read(1 << 20)
            if not b:
                break
            buf.append(b)
            got += len(b)
            if show:
                sys.stderr.write(f'\r  reading {os.path.basename(path)}  {got / 1e6:5.1f} / {total / 1e6:.1f} MB ')
                sys.stderr.flush()
    if show:
        sys.stderr.write('\r\033[K')
        sys.stderr.flush()
    return b''.join(buf).decode('utf-8', errors='replace')


def parse(path):
    # newline='' + split on '\n' only: stray \r in ORCA output otherwise count as line breaks and shift line numbers vs grep
    lines = read_text(path).split('\n')
    starts = [i for i, l in enumerate(lines) if 'RELAXED SURFACE SCAN STEP' in l] or [0]
    pts = []
    for k, s in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(lines)
        chunk = range(s, end)
        coord = ''
        for l in lines[s + 1:s + 10]:
            m = re.search(r'\*\s+(.+?)\s*:\s*(-?\d+\.\d+)\s*\*', l)
            if m:
                name = re.sub(r'\s+', '', m[1])
                coord += f'{name}={float(m[2]):.4f} '
        conv = any('THE OPTIMIZATION HAS CONVERGED' in lines[i] for i in chunk)
        is_opt = any('GEOMETRY OPTIMIZATION CYCLE' in lines[i] for i in chunk)
        mul = [i for i in chunk if lines[i].startswith('MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS')]
        loe = [i for i in chunk if lines[i].startswith('LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS')]
        geo = [i for i in chunk if lines[i].startswith('CARTESIAN COORDINATES (ANGSTROEM)')]
        fin = [i for i in chunk if 'FINAL ENERGY EVALUATION AT THE STATIONARY POINT' in lines[i]]
        if fin:
            geo = [i for i in geo if i > fin[-1]] or geo
        if not (mul and geo):
            continue
        # geometry that belongs to the last population block = last coordinate block before it
        g = [i for i in geo if i < mul[-1]] or geo
        el, X = coords(lines, g[-1])
        mq, ms = pop_block(lines, mul[-1])
        lq, ls = pop_block(lines, loe[-1]) if loe else (None, None)
        pts.append(dict(step=k + 1, coord=coord.strip(), conv=conv or not is_opt, el=el, X=X,
                        mq=mq, ms=ms, lq=lq, ls=ls, mline=mul[-1] + 1, lline=(loe[-1] + 1) if loe else None))
    return pts


def fragments(el, X, h_cut, scale):
    n = len(el)
    d = lambda i, j: math.dist(X[i], X[j])
    par = list(range(n))

    def root(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    heavy = [i for i in range(n) if el[i] != 'H']
    for a, i in enumerate(heavy):
        for j in heavy[a + 1:]:
            if d(i, j) < scale * (R_COV.get(el[i], 0.8) + R_COV.get(el[j], 0.8)):
                par[root(i)] = root(j)
    notes = []
    for h in (i for i in range(n) if el[i] == 'H'):
        nb = sorted((d(h, j), j) for j in heavy)
        if nb and nb[0][0] <= h_cut:
            par[root(h)] = root(nb[0][1])
            if len(nb) > 1 and nb[1][0] <= h_cut:
                notes.append(f'H{h} shared: {el[nb[0][1]]}{nb[0][1]} {nb[0][0]:.3f} (assigned), '
                             f'{el[nb[1][1]]}{nb[1][1]} {nb[1][0]:.3f}')
        elif nb:
            notes.append(f'H{h} unassigned: nearest {el[nb[0][1]]}{nb[0][1]} {nb[0][0]:.3f} > {h_cut}')
    fr = {}
    for i in range(n):
        fr.setdefault(root(i), []).append(i)
    return sorted(fr.values(), key=lambda a: (-len(a), a[0])), notes


def formula(el, atoms):
    c = {}
    for a in atoms:
        c[el[a]] = c.get(el[a], 0) + 1
    order = (['C', 'H'] if 'C' in c else []) + sorted(e for e in c if e not in ('C', 'H') or 'C' not in c)
    return ''.join(f'{e}{c[e] if c[e] > 1 else ""}' for e in order)


def label(el, atoms):
    f = formula(el, atoms)
    return f'{f} [{" ".join(f"{el[a]}{a}" for a in atoms)}]' if len(atoms) <= 6 else f'{f} ({len(atoms)} atoms)'


def print_blocks(pts, want):
    for p in pts:
        frs, notes, hasL = p['frs'], p['notes'], p['hasL']
        tag = '' if p['conv'] else '   NOT CONVERGED'
        print(f'\n-- step {p["step"]}  {p["coord"]}   (Mulliken line {p["mline"]}'
              + (f', Loewdin line {p["lline"]}' if hasL else '') + f'){tag}')
        print(f'   {"fragment":<44s} {"Mul q":>7s} {"Mul s":>7s}' + (f' {"Loew q":>7s} {"Loew s":>7s}' if hasL else ''))
        for atoms in frs:
            S = lambda v: sum(v[a] for a in atoms)
            vals = [S(p['mq']), S(p['ms'])] + ([S(p['lq']), S(p['ls'])] if hasL else [])
            print(f'   {label(p["el"], atoms):<44s} ' + ' '.join(f'{v:+7.3f}' for v in vals))
        tot = [sum(p['mq']), sum(p['ms'])] + ([sum(p['lq']), sum(p['ls'])] if hasL else [])
        print(f'   {"total":<44s} ' + ' '.join(f'{v:+7.3f}' for v in tot))
        show = want if want is not None else [a for atoms in frs[1:] for a in atoms if p['el'][a] != 'H']
        if show:
            print('   atoms (Mul q/s): ' + ' | '.join(
                f'{p["el"][a]}{a} {p["mq"][a]:+.3f}/{p["ms"][a]:+.3f}' for a in show))
        for n in notes:
            print('   note: ' + n)


def heavy_key(el, atoms):
    hv = tuple(a for a in atoms if el[a] != 'H')
    return hv or tuple(atoms)          # a lone H is keyed by itself


def atom_list(el, key, maxn=6):
    """'O34' / 'C0 O1 C2' for short lists, 'atoms 0-17, 34 (C15 O4)' for long ones."""
    if len(key) <= maxn:
        return ' '.join(f'{el[a]}{a}' for a in key)
    runs, st = [], key[0]
    for x, y in zip(key, key[1:] + (None,)):
        if y != x + 1:
            runs.append(f'{st}-{x}' if x != st else f'{x}')
            st = y
    c = {}
    for a in key:
        c[el[a]] = c.get(el[a], 0) + 1
    return f'atoms {", ".join(runs)} ({" ".join(f"{e}{n}" for e, n in c.items())})'


def print_tables(pts, want, h_cut, loewdin, details, scale):
    if not pts:
        print('  no converged points (use --all to include unconverged ones)')
        return
    el = pts[0]['el']
    cols, first = [], {}
    for p in pts:
        p['bykey'] = {heavy_key(p['el'], a): a for a in p['frs']}
        for k, a in p['bykey'].items():
            if k not in first:
                first[k] = (p['step'], formula(p['el'], a))
                cols.append(k)
    L = dict(zip(cols, [chr(65 + i) if i < 26 else f'F{i}' for i in range(len(cols))]))
    hasL = all(p['hasL'] for p in pts)
    cname = pts[0]['coord'].split('=')[0] if pts[0]['coord'] else ''

    # ---- what changed since the previous step, in words
    def h_where(p):
        hv = [i for i in range(len(p['el'])) if p['el'][i] != 'H']
        frag = {a: L[k] for k, atoms in p['bykey'].items() for a in atoms}
        out = {}
        for h in (i for i in range(len(p['el'])) if p['el'][i] == 'H'):
            dd, j = min((math.dist(p['X'][h], p['X'][j]), j) for j in hv)
            out[h] = (f'{p["el"][j]}{j}' if dd <= h_cut else 'nothing', frag[h])
        return out

    changes, prev, pkeys = [], None, None
    for p in pts:
        cur, keys = h_where(p), set(p['bykey'])
        txt = []
        if prev:
            gone = [k for k in cols if k in pkeys - keys]
            new = [k for k in cols if k in keys - pkeys]
            for n in new:
                src = [g for g in gone if set(g) & set(n)]
                if len(src) > 1:
                    txt.append(f'{" + ".join(L[g] for g in src)} joined → {L[n]}')
                elif not src:
                    txt.append(f'{L[n]} appears')
            for g in gone:
                dst = [n for n in new if set(g) & set(n)]
                if len(dst) > 1:
                    txt.append(f'{L[g]} split → {" + ".join(L[n] for n in dst)}')
                elif len(dst) == 1 and sum(1 for g2 in gone if set(g2) & set(dst[0])) == 1:
                    txt.append(f'{L[g]} became {L[dst[0]]}')
                elif not dst:
                    txt.append(f'{L[g]} gone')
            for h in sorted(cur):
                (h0, f0), (h1, f1) = prev[h], cur[h]
                if h0 != h1:
                    txt.append(f'H{h} moved  {h0} → {h1}' + (f'  ({f0} → {f1})' if f0 != f1 else ''))
        changes.append(';   '.join(txt))
        prev, pkeys = cur, keys

    # ---- key
    print('  fragments (tracked by heavy atoms; the H on them come along):')
    for k in cols:
        st, fm = first[k]
        print(f'    {L[k]} = {fm:<10s} {atom_list(el, k)}'
              + (f'    from step {st}' if st != pts[0]['step'] else ''))

    lead_w = max(len(cname), 9)
    left0 = f'{"step":>5s} {cname:>{lead_w}s}'
    sep = ' │ '
    qs_head = f'{"q":^6s}   {"s":^6s} '

    def lead(p):
        v = p['coord'].split('=')[-1] if p['coord'] else ''
        return f'{p["step"]:>4d}{" " if p["conv"] else "!"} {v:>{lead_w}s}'

    def qs(q, s, mark=' '):
        return f'{q:+6.3f}   {s:+6.3f}{mark}'

    used = {'star': False, 'dot': False}

    def frag_table(title, qk, sk):
        heads = [f'{L[k]}: {first[k][1]}' for k in cols]
        W = max([17] + [len(h) for h in heads])

        def row(left, cells, right):
            return left + sep + sep.join(f'{c:^{W}s}' for c in cells) + sep + right
        print(f'\n  {title}')
        r1 = row(left0, heads, 'what changed since the previous step')
        print(r1)
        print(row(' ' * len(left0), [qs_head] * len(cols), ''))
        print('─' * len(r1))
        for p, ch in zip(pts, changes):
            cells = []
            for k in cols:
                a = p['bykey'].get(k)
                if a is None:
                    cells.append(f'{".":>6s}   {".":>6s} ')
                    used['dot'] = True
                    continue
                star = '*' if formula(p['el'], a) != first[k][1] else ' '
                used['star'] |= star == '*'
                cells.append(qs(sum(p[qk][i] for i in a), sum(p[sk][i] for i in a), star))
            print(row(lead(p), cells, ch))

    frag_table("MULLIKEN   q = charge, s = spin  (summed over the fragment's atoms)", 'mq', 'ms')
    if loewdin:
        if hasL:
            frag_table("LOEWDIN   q = charge, s = spin  (summed over the fragment's atoms)", 'lq', 'ls')
        else:
            print('\n  (no Loewdin populations in this file)')

    if want is not None:
        show = want or sorted({a for p in pts for k, atoms in p['bykey'].items() if k != cols[0]
                               for a in atoms if p['el'][a] != 'H'} - set(cols[0]))
        if show:
            def homes(a):
                out = []
                for p in pts:
                    for k, atoms in p['bykey'].items():
                        if a in atoms and L[k] not in out:
                            out.append(L[k])
                return ', '.join(out) or '-'
            heads = [f'{el[a]}{a} (in {homes(a)})' for a in show]
            W = max([17] + [len(h) for h in heads])
            print('\n  MULLIKEN per atom   q = charge, s = spin')
            r1 = left0 + sep + sep.join(f'{h:^{W}s}' for h in heads)
            print(r1)
            print(' ' * len(left0) + sep + sep.join(f'{qs_head:^{W}s}' for _ in show))
            print('─' * len(r1))
            for p in pts:
                print(lead(p) + sep + sep.join(f'{qs(p["mq"][a], p["ms"][a]):^{W}s}' for a in show))

    # ---- footnotes, only the ones that apply
    foot = []
    if used['star']:
        foot.append('* = an H moved in or out, so the formula differs from the header')
    if used['dot']:
        foot.append('. = that fragment does not exist at this step')
    nc = [p['step'] for p in pts if not p['conv']]
    if nc:
        foot.append(f'! = optimization did NOT converge (steps {", ".join(map(str, nc))})')
    notes = [(p['step'], n) for p in pts for n in p['notes']]
    if notes and not details:
        foot.append(f'{len(notes)} H atom(s) sit within {h_cut:.2f} A of two heavy atoms; --details lists them')
    if foot:
        print()
        for x in foot:
            print('  ' + x)

    if details:
        print('\n  details')
        print(f'    fragments: heavy-heavy bonded if d < {scale:.2f} x (r_i + r_j); each H goes to its nearest heavy'
              f' atom if <= {h_cut:.2f} A.  Atom numbers 0-based.')
        tots = sorted({(round(sum(p['mq']), 3), round(sum(p['ms']), 3)) for p in pts})
        print('    Mulliken total q / s: ' + ', '.join(f'{q:+.3f} / {s:+.3f}' for q, s in tots)
              + (' at every step' if len(tots) == 1 else ''))
        for st, n in notes:
            print(f'    step {st}: {n}')
        print('    population blocks used (1-based .out lines): '
              + ', '.join(f'{p["step"]}: M{p["mline"]}' + (f'/L{p["lline"]}' if p['lline'] else '') for p in pts))


def main(args):
    opt = {'--h-cutoff': 1.40, '--scale': 1.20, '--atoms': None, '--csv': None}
    files, keep_all, blocks, loew, details, atoms_flag = [], False, False, False, False, False
    args = list(args)
    i = 0
    while i < len(args):
        a = args[i]
        i += 1
        if a == '--atoms':
            atoms_flag = True
            if i < len(args) and re.fullmatch(r'[\d,]+', args[i]):
                opt['--atoms'] = args[i]
                i += 1
        elif a == '--loewdin':
            loew = True
        elif a == '--details':
            details = True
        elif a in opt:
            v = args[i] if i < len(args) else None
            i += 1
            if v is None:
                sys.exit(__doc__)
            opt[a] = v if a in ('--atoms', '--csv') else float(v)
        elif a == '--all':
            keep_all = True
        elif a == '--blocks':
            blocks = True
        elif a in ('-h', '--help'):
            sys.exit(__doc__)
        else:
            files.append(a)
    if not files:
        sys.exit(__doc__)
    want = [int(x) for x in opt['--atoms'].split(',')] if opt['--atoms'] else None
    tbl_want = want if want is not None else ([] if atoms_flag else None)
    rows = []
    for f in files:
        pts = parse(f)
        print(f'== {f}')
        if blocks:
            print(f'   fragments: heavy-heavy d < {opt["--scale"]:.2f} x (r_i + r_j); H -> nearest heavy atom '
                  f'if <= {opt["--h-cutoff"]:.2f} A.  Atom numbers 0-based.  q/s = sum of atomic values.')
        if not pts:
            print('   no population blocks found\n')
            continue
        pts = [p for p in pts if p['conv'] or keep_all]
        for p in pts:
            p['frs'], p['notes'] = fragments(p['el'], p['X'], opt['--h-cutoff'], opt['--scale'])
            p['hasL'] = p['lq'] is not None
            for atoms in p['frs']:
                S = lambda v: sum(v[a] for a in atoms)
                vals = [S(p['mq']), S(p['ms'])] + ([S(p['lq']), S(p['ls'])] if p['hasL'] else [])
                rows.append([f, p['step'], p['coord'], p['conv'], formula(p['el'], atoms),
                             ' '.join(map(str, atoms))] + [f'{v:.6f}' for v in vals])
        if blocks:
            print_blocks(pts, want)
        else:
            print_tables(pts, tbl_want, opt['--h-cutoff'], loew, details, opt['--scale'])
        print()
    if opt['--csv']:
        with open(opt['--csv'], 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['file', 'step', 'coord', 'converged', 'formula', 'atoms_0based',
                        'mul_q', 'mul_s', 'loew_q', 'loew_s'])
            w.writerows(rows)
        print(f'wrote {opt["--csv"]}')


if __name__ == '__main__':
    main(sys.argv[1:])
