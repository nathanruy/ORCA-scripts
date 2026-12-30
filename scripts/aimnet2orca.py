#!/usr/bin/env python3
"""Convert AIMNet2 extended-XYZ files to plain XYZ for ORCA (element x y z only).

usage: aimnet2orca.py <in.xyz> [more.xyz ...] -o <output-dir>   # writes <output-dir>/<same name>.xyz
       aimnet2orca.py <in.xyz>                                  # one file: prints to stdout

The columns to keep are read from the Properties= field on line 2 (species + pos), so extra
columns (charge, forces, ...) are dropped wherever they sit. A file with no Properties= field is
taken to be plain XYZ already (first 4 columns). Only the first frame of a multi-frame file is
written, with a warning. The energy and other comment-line fields are not kept; the new comment
line says which file the geometry came from.
"""
import sys, os, re


def columns(comment):
    """(element column, first x/y/z column) from an extxyz Properties= field; plain XYZ -> (0, 1)."""
    m = re.search(r'Properties=(\S+)', comment)
    if not m:
        return 0, 1
    f = m.group(1).split(':')
    col, el, pos = 0, None, None
    for name, _type, n in zip(f[0::3], f[1::3], f[2::3]):
        if name == 'species':
            el = col
        elif name == 'pos':
            pos = col
        col += int(n)
    if el is None or pos is None:
        raise ValueError(f'Properties= has no species/pos columns: {m.group(1)}')
    return el, pos


def convert(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    el, pos = columns(lines[1])
    out = [str(n), f'{os.path.basename(path)[:-4]} from {path} (element x y z only)']
    for i, l in enumerate(lines[2:2 + n], 3):
        w = l.split()
        if len(w) < pos + 3:
            raise ValueError(f'line {i} has too few columns: {l!r}')
        x, y, z = (float(v) for v in w[pos:pos + 3])
        out.append(f'{w[el]:<4s} {x:16.8f} {y:16.8f} {z:16.8f}')
    if len(out) - 2 != n:
        raise ValueError(f'expected {n} atoms, found {len(out) - 2}')
    rest = [l for l in lines[2 + n:] if l.strip()]
    if rest:
        print(f'warning: {path} has more than one frame; only the first was written', file=sys.stderr)
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    args = sys.argv[1:]
    outdir = None
    if '-o' in args:
        i = args.index('-o')
        if i + 1 >= len(args):
            sys.exit(__doc__)
        outdir = args[i + 1]
        del args[i:i + 2]
    if not args or (outdir is None and len(args) > 1):
        sys.exit(__doc__)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    bad = 0
    for f in args:
        try:
            text = convert(f)
        except (OSError, ValueError) as e:
            print(f'{f}: {e}', file=sys.stderr)
            bad += 1
            continue
        if outdir is None:
            sys.stdout.write(text)
            continue
        dest = os.path.join(outdir, os.path.basename(f))
        if os.path.abspath(dest) == os.path.abspath(f):
            print(f'{f}: output would overwrite the input; pick another -o directory', file=sys.stderr)
            bad += 1
            continue
        open(dest, 'w').write(text)
        print(f'{f} -> {dest}')
    sys.exit(1 if bad else 0)
