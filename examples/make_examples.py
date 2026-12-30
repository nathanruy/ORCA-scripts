#!/usr/bin/env python3
"""Write the example files in this folder.

The files are SYNTHETIC. They copy the parts of ORCA's output layout that the scripts read, but the
geometries are rough sketches and every energy, charge and frequency is invented. No calculation was
run, so don't read any chemistry into them.

usage: python3 examples/make_examples.py
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = 'SYNTHETIC EXAMPLE: numbers are invented, no calculation was run\n\n'
STARS = ' ' * 9 + '*' * 61


def geometry(atoms):
    out = '-' * 33 + '\nCARTESIAN COORDINATES (ANGSTROEM)\n' + '-' * 33 + '\n'
    return out + ''.join(f'  {e:<2s} {x:12.6f} {y:12.6f} {z:12.6f}\n' for e, x, y, z in atoms) + '\n'


def populations(atoms, charge, spin, shift):
    out = ''
    for kind, d in (('MULLIKEN', 0.0), ('LOEWDIN', shift)):
        title = f'{kind} ATOMIC CHARGES AND SPIN POPULATIONS'
        out += '-' * len(title) + f'\n{title}\n' + '-' * len(title) + '\n'
        for i, (a, q, s) in enumerate(zip(atoms, charge, spin)):
            sign = 1 if i == 0 else -1 if i == 1 else 0   # keeps the totals unchanged
            out += f'{i:4d} {a[0]:<2s}:  {q + sign * d:10.6f}  {s:10.6f}\n'
        out += '\n'
    return out


def scan_point(step, coords, atoms, energy, s2, charge, spin, converged=True):
    out = f'{STARS}\n         *               RELAXED SURFACE SCAN STEP {step:3d}               *\n'
    out += '         *' + ' ' * 59 + '*\n'
    for (i, j), v in coords:
        out += f'         *                 Bond ({i:3d}, {j:3d})  : {v:12.8f}           *\n'
    out += STARS + '\n\n'
    out += '         *                GEOMETRY OPTIMIZATION CYCLE   1            *\n'
    out += geometry(atoms)
    out += '               *           SCF CONVERGED AFTER  11 CYCLES          *\n'
    out += f'Expectation value of <S**2>     :     {s2:.6f}\n'
    out += populations(atoms, charge, spin, 0.05)
    out += f'FINAL SINGLE POINT ENERGY     {energy:.12f}\n'
    out += '                    ORCA GEOMETRY RELAXATION STEP\n'
    if converged:
        out += '                    ***        THE OPTIMIZATION HAS CONVERGED     ***\n'
        out += '              *** FINAL ENERGY EVALUATION AT THE STATIONARY POINT ***\n'
        out += geometry(atoms)
        out += populations(atoms, charge, spin, 0.05)
        out += f'FINAL SINGLE POINT ENERGY     {energy:.12f}\n'
    return out + '\n'


def surface_table(rows):
    out = "The Calculated Surface using the 'Actual Energy'\n"
    return out + ''.join('  ' + ' '.join(f'{v:.8f}' for v in r) + '\n' for r in rows) + '\n'


END = '                             ****ORCA TERMINATED NORMALLY****\nTOTAL RUN TIME: 0 days 0 hours 1 minutes 2 seconds 0 msec\n'


def h_transfer(r_oh, r_ch):
    """CH3-H4...O5-H6 on a line: C0, H1-H3 on carbon, H4 moving, O5, H6."""
    o = r_ch + r_oh
    return [('C', 0, 0, 0), ('H', -0.36, 1.03, 0), ('H', -0.36, -0.51, 0.89), ('H', -0.36, -0.51, -0.89),
            ('H', r_ch, 0, 0), ('O', o, 0, 0), ('H', o + 0.24, 0.93, 0)]


def scan_1d():
    """H4 moves from carbon to oxygen; step 4 is left unconverged on purpose."""
    # r(O-H), r(C-H), energy, progress of the transfer (0 = on C, 1 = on O)
    pts = [(1.60, 1.10, -116.1000, 0.0), (1.40, 1.15, -116.0950, 0.1), (1.20, 1.28, -116.0880, 0.4),
           (1.10, 1.45, -116.0930, 0.7), (1.00, 1.75, -116.1150, 1.0)]
    out, rows = BANNER, []
    for k, (r_oh, r_ch, e, t) in enumerate(pts, 1):
        charge = [-0.60 + 0.15 * t, 0.15, 0.15, 0.15, 0.15 + 0.15 * t, -0.30 - 0.30 * t, 0.30]
        spin = [t, 0, 0, 0, 0, 1 - t, 0]
        out += scan_point(k, [((5, 4), r_oh)], h_transfer(r_oh, r_ch), e, 0.7540, charge, spin, converged=k != 4)
        rows.append((r_oh, e))
    return out + surface_table(rows) + END


def scan_2d():
    """3 x 4 grid over O5-H4 and C0-H4 with unequal spacing on the two axes."""
    out, rows, k = BANNER, [], 0
    for r_oh in (1.0, 1.2, 1.4):
        for r_ch in (1.1, 1.4, 1.7, 2.0):
            k += 1
            e = -116.10 + 0.05 * (r_oh - 1.0) ** 2 + 0.03 * (r_ch - 1.7) ** 2
            out += scan_point(k, [((5, 4), r_oh), ((4, 0), r_ch)], h_transfer(r_oh, r_ch), e, 0.7540,
                              [0] * 7, [1] + [0] * 6)
            rows.append((r_oh, r_ch, e))
    return out + surface_table(rows) + END


def opt_freq():
    """A water-like optimization in two steps, then frequencies and thermochemistry."""
    start = [('O', 0, 0, 0.12), ('H', 0, 0.80, -0.47), ('H', 0, -0.80, -0.47)]
    final = [('O', 0, 0, 0.117), ('H', 0, 0.757, -0.471), ('H', 0, -0.757, -0.471)]
    scf = '               *           SCF CONVERGED AFTER {:3d} CYCLES          *\n'
    out = BANNER
    for atoms, cycles, e in ((start, 9, -76.400), (final, 7, -76.410)):
        out += geometry(atoms) + scf.format(cycles) + f'FINAL SINGLE POINT ENERGY     {e:.12f}\n'
        out += '                    ORCA GEOMETRY RELAXATION STEP\n'
    out += '                    ***        THE OPTIMIZATION HAS CONVERGED     ***\n'
    out += geometry(final) + scf.format(6) + f'FINAL SINGLE POINT ENERGY     {-76.410:.12f}\n'
    out += '-----------------------\nVIBRATIONAL FREQUENCIES\n-----------------------\n\n'
    for i, f in enumerate([0.0] * 6 + [1600.0, 3700.0, 3800.0]):
        out += f'{i:4d}: {f:10.2f} cm**-1\n'
    out += '\nZero point energy                ...      0.02073500 Eh      13.01 kcal/mol\n'
    out += 'Electronic energy                ...    -76.41000000 Eh\n'
    out += 'Total Enthalpy                   ...    -76.38500000 Eh\n'
    out += 'Final Gibbs free energy         ...    -76.40600000 Eh\n'
    out += 'G-E(el)                           ...      0.00400000 Eh      2.51 kcal/mol\n\n'
    return out + END


AIMNET = '''3
Properties=species:S:1:charge:R:1:pos:R:3:forces:R:3 energy=-1.0 note="SYNTHETIC EXAMPLE"
O -0.60 0.000  0.000  0.117 0.0 0.0 0.0
H  0.30 0.000  0.757 -0.471 0.0 0.0 0.0
H  0.30 0.000 -0.757 -0.471 0.0 0.0 0.0
'''


def main(outdir=HERE):
    files = {'h-transfer_scan.out': scan_1d(), 'h-transfer_2d-scan.out': scan_2d(),
             'water_optfreq.out': opt_freq(), 'water_aimnet2.xyz': AIMNET}
    for name, text in files.items():
        with open(os.path.join(outdir, name), 'w') as fh:
            fh.write(text)


if __name__ == '__main__':
    main()
