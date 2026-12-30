#!/usr/bin/env python3
"""Summarize ORCA .out files: status, opt cycles, SCF iterations, energies, <S**2>, frequencies, run time.

usage: orca_summary.py <job.out> [more.out ...]
       orca_summary.py --scf <job.out>      # also list every SCF's cycle count
       orca_summary.py --table <job.out ...> # one CSV row per file: E(el), G, G-E(el), imaginary freqs
       orca_summary.py --spin [--group 31,34,35 ...] <job.out ...>
                                            # also print atomic spin populations (Mulliken and Loewdin,
                                            # last block = final geometry): largest atoms + group sums

Energies: "E(el)" is the electronic energy (FINAL SINGLE POINT ENERGY, includes dispersion);
"G" is ORCA's Final Gibbs free energy (298.15 K, 1 atm, Grimme quasi-RRHO entropy by default).

For relaxed scans, also prints one row per scan point (coordinate, opt steps, energy).
Works on finished, failed and still-running outputs (it reports what is there so far).
"""
import sys, re

HARTREE_TO_KCAL = 627.5095


def spin_blocks(lines, kind):
    """All '<kind> ATOMIC CHARGES AND SPIN POPULATIONS' blocks as lists of (index, element, charge, spin)."""
    blocks = []
    for i, l in enumerate(lines):
        if l.strip() == f'{kind} ATOMIC CHARGES AND SPIN POPULATIONS':
            b = []
            for m in lines[i + 2:]:
                mm = re.match(r'\s*(\d+)\s+([A-Za-z]+)\s*:\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)', m)
                if not mm:
                    break
                b.append((int(mm.group(1)), mm.group(2), float(mm.group(3)), float(mm.group(4))))
            if b:
                blocks.append(b)
    return blocks


def print_spin(lines, groups, top=8):
    for kind in ('MULLIKEN', 'LOEWDIN'):
        blocks = spin_blocks(lines, kind)
        if not blocks:
            continue
        b = blocks[-1]
        big = sorted(b, key=lambda a: -abs(a[3]))[:top]
        print(f'  spin {kind.lower():<11s}: last of {len(blocks)} blocks, sum {sum(a[3] for a in b):+.4f}; largest |spin|:')
        print('                    ' + '  '.join(f'{e}{i} {sp:+.3f}' for i, e, _, sp in big))
        for g in groups:
            sel = [a for a in b if a[0] in g]
            missing = sorted(set(g) - {a[0] for a in sel})
            print(f'                    group {",".join(map(str, g))}: spin {sum(a[3] for a in sel):+.3f}  '
                  f'charge {sum(a[2] for a in sel):+.3f}' + (f'  (no atom {missing})' if missing else ''))
    if not any(spin_blocks(lines, k) for k in ('MULLIKEN', 'LOEWDIN')):
        print('  spin            : no spin populations printed (closed-shell / restricted run?)')


def summarize(path, show_scf=False, table=False, spin=False, groups=()):
    lines = open(path, errors='replace').read().split('\n')

    def grab(pattern, cast=float):
        """All values of the first number group of `pattern`, in file order."""
        rx = re.compile(pattern)
        return [cast(m.group(1)) for l in lines if (m := rx.search(l))]

    # --- status -----------------------------------------------------------
    normal = any('****ORCA TERMINATED NORMALLY****' in l for l in lines)
    errored = any('ORCA finished by error' in l or 'aborting the run' in l for l in lines)
    hurray = sum('THE OPTIMIZATION HAS CONVERGED' in l for l in lines)
    maxiter = any('did not converge but reached the maximum' in l for l in lines)
    runtime = next((l.split(':', 1)[1].strip() for l in lines if l.startswith('TOTAL RUN TIME')), None)

    # --- iterations -------------------------------------------------------
    opt_steps = sum('ORCA GEOMETRY RELAXATION STEP' in l for l in lines)
    scf_cycles = grab(r'SCF CONVERGED AFTER\s+(\d+) CYCLES', int)
    scf_failed = sum('SCF NOT CONVERGED' in l for l in lines)

    # --- energies and spin ------------------------------------------------
    E = grab(r'^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)')
    S2 = grab(r'Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)')
    G = grab(r'^Final Gibbs free energy\s+\.\.\.\s+(-?\d+\.\d+)')
    H = grab(r'^Total Enthalpy\s+\.\.\.\s+(-?\d+\.\d+)')
    ZPE = grab(r'^Zero point energy\s+\.\.\.\s+(-?\d+\.\d+)')
    E_thermo = grab(r'^Electronic energy\s+\.\.\.\s+(-?\d+\.\d+)')   # E(el) the thermo block used
    G_minus_E = grab(r'^G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+)')

    # --- frequencies: one block per Hessian; the last one is the final structure's
    freq_blocks, freq_lines = [], []
    for i, l in enumerate(lines):
        if l.strip() == 'VIBRATIONAL FREQUENCIES':
            freq_lines.append(i)
            fr = []
            for m in lines[i + 1:i + 1000]:
                mm = re.match(r'\s*\d+:\s+(-?\d+\.\d+) cm\*\*-1', m)
                if mm:
                    fr.append(float(mm.group(1)))
                elif fr and not m.strip():
                    break
            freq_blocks.append(fr)

    if table:
        imag = [f for f in freq_blocks[-1] if f < 0] if freq_blocks else []
        last_hurray = max((i for i, l in enumerate(lines) if 'THE OPTIMIZATION HAS CONVERGED' in l), default=None)
        stale = bool(G and freq_lines and opt_steps and (last_hurray is None or freq_lines[-1] < last_hurray))
        fmt = lambda v: f'{v[-1]:.8f}' if v else ''
        print(','.join([path, 'yes' if normal else 'no', fmt(E), fmt(G), fmt(G_minus_E),
                        f'{G_minus_E[-1] * HARTREE_TO_KCAL:.2f}' if G_minus_E else '',
                        str(len(imag)) if freq_blocks else '',
                        ' '.join(f'{f:.2f}' for f in imag), 'yes' if stale else '']))
        return

    # --- print ------------------------------------------------------------
    if normal:
        status = 'terminated normally'
    elif errored:
        status = 'ERROR (see end of file)'
    elif runtime is None:
        status = 'still running or killed (no normal termination yet)'
    else:
        status = 'ended without normal termination'
    print(f'== {path}')
    print(f'  status          : {status}' + (f', run time {runtime}' if runtime else ''))
    scan_points = sum('RELAXED SURFACE SCAN STEP' in l for l in lines)
    if opt_steps or hurray:
        if scan_points:
            conv = f'{hurray} of {scan_points} scan points converged'
        elif hurray:
            conv = 'CONVERGED'
        elif maxiter:
            conv = 'hit MaxIter, NOT converged'
        else:
            conv = 'NOT converged' + ('' if (normal or errored) else ' (yet)')
        print(f'  optimization    : {opt_steps} opt steps, {conv}')
    if scf_cycles:
        print(f'  SCF             : {len(scf_cycles)} SCFs, {sum(scf_cycles)} iterations total '
              f'(first {scf_cycles[0]}, min {min(scf_cycles)}, max {max(scf_cycles)})'
              + (f', {scf_failed} NOT CONVERGED' if scf_failed else ''))
        if show_scf:
            print(f'  SCF cycles      : {" ".join(map(str, scf_cycles))}')
    elif scf_failed:
        print(f'  SCF             : {scf_failed} NOT CONVERGED')
    if E:
        print(f'  E(el) (Eh)      : first {E[0]:.6f}  final {E[-1]:.6f}  '
              f'change {(E[-1] - E[0]) * HARTREE_TO_KCAL:+.2f} kcal/mol  ({len(E)} energies)')
    if S2:
        print(f'  <S**2>          : first {S2[0]:.4f}  final {S2[-1]:.4f}')
    if G or H or ZPE:
        parts = []
        if ZPE: parts.append(f'ZPE {ZPE[-1]:.6f}')
        if H: parts.append(f'H {H[-1]:.6f}')
        if G: parts.append(f'G {G[-1]:.6f}')
        print(f'  thermo (Eh)     : {"  ".join(parts)}   (from the last frequency block)')
        if E_thermo and G_minus_E:
            print(f'  E(el) / G (Eh)  : E(el) {E_thermo[-1]:.8f}  G {G[-1]:.8f}  '
                  f'G-E(el) {G_minus_E[-1]:+.8f} ({G_minus_E[-1] * HARTREE_TO_KCAL:+.2f} kcal/mol)')
        last_hurray = max((i for i, l in enumerate(lines) if 'THE OPTIMIZATION HAS CONVERGED' in l), default=None)
        if freq_lines and (opt_steps and (last_hurray is None or freq_lines[-1] < last_hurray)):
            print('                    WARNING: that block is NOT at a converged structure (initial/intermediate Hessian)')
    if freq_blocks:
        last = freq_blocks[-1]
        imag = [f for f in last if f < 0]
        real = [f for f in last if f > 0.01]
        print(f'  frequencies     : {len(freq_blocks)} Hessian(s); last block has {len(imag)} imaginary'
              + (f' ({", ".join(f"{f:.2f}" for f in imag)} cm-1)' if imag else '')
              + (f', lowest real {min(real):.2f} cm-1' if real else ''))
        if len(freq_blocks) > 1:
            earlier = [', '.join(f'{f:.1f}' for f in b if f < 0) or 'none' for b in freq_blocks[:-1]]
            if len(earlier) > 6:
                earlier = earlier[:3] + [f'... {len(earlier) - 5} more ...'] + earlier[-2:]
            print('                    earlier blocks (imaginary): ' + ' | '.join(earlier))

    # --- relaxed surface scan: one row per scan point --------------------------
    scan_starts = [i for i, l in enumerate(lines) if 'RELAXED SURFACE SCAN STEP' in l]
    if scan_starts:
        print(f'  relaxed scan    : {len(scan_starts)} points so far')
        print('     step  coordinate          value   opt steps  converged   E (Eh)            dE (kcal/mol)   <S**2>')
        bounds = scan_starts + [len(lines)]
        E_ref = None
        for k, s in enumerate(scan_starts):
            chunk = lines[s:bounds[k + 1]]
            m = re.search(r'\*\s+(.+?)\s*:\s*(-?\d+\.\d+)\s*\*', lines[s + 2])
            coord, val = (m.group(1), float(m.group(2))) if m else ('?', float('nan'))
            steps = sum('ORCA GEOMETRY RELAXATION STEP' in l for l in chunk)
            conv = any('THE OPTIMIZATION HAS CONVERGED' in l for l in chunk)
            e = [float(l.split()[-1]) for l in chunk if l.startswith('FINAL SINGLE POINT ENERGY')]
            s2 = [l.split()[-1] for l in chunk if 'Expectation value of <S**2>' in l]
            if e and E_ref is None:
                E_ref = e[-1]
            e_txt = f'{e[-1]:.8f}   {(e[-1] - E_ref) * HARTREE_TO_KCAL:+8.2f}' if e else '-'
            print(f'     {k + 1:4d}  {coord:<16s} {val:8.4f}   {steps:6d}     {"yes" if conv else "NO ":>6s}     '
                  f'{e_txt:<30s}  {s2[-1] if s2 else "-"}')
        print('     (dE is relative to the first scan point; energy and <S**2> are the last ones in each point)')
    if spin:
        print_spin(lines, groups)
    print()


if __name__ == '__main__':
    args = sys.argv[1:]
    groups = []
    while '--group' in args:
        i = args.index('--group')
        if i + 1 >= len(args):
            sys.exit(__doc__)
        try:
            groups.append([int(x) for x in args[i + 1].split(',')])
        except ValueError:
            sys.exit(f'--group takes comma-separated 0-based atom numbers, got {args[i + 1]!r}')
        del args[i:i + 2]
    show_scf = '--scf' in args
    table = '--table' in args
    spin = '--spin' in args or bool(groups)
    files = [a for a in args if a not in ('--scf', '--table', '--spin')]
    if not files:
        sys.exit(__doc__)
    if table:
        print('file,terminated_normally,E_el_Eh,G_Eh,G_minus_Eel_Eh,G_minus_Eel_kcal,n_imag,imag_freqs_cm-1,G_not_at_converged_geom')
    for f in files:
        try:
            summarize(f, show_scf, table, spin, groups)
        except OSError as e:
            print(f'{f},could not read: {e}' if table else f'== {f}\n  could not read: {e}\n')
