"""Run each script on the synthetic examples and check the numbers it prints or writes.

    python3 -m pytest
"""
import csv
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS, EXAMPLES = ROOT / 'scripts', ROOT / 'examples'


def run(script, *args, ok=True, **kw):
    cmd = [str(SCRIPTS / script), *map(str, args)]
    if script.endswith('.py'):
        cmd.insert(0, sys.executable)
    r = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', **kw)
    if ok:
        assert r.returncode == 0, r.stderr
    return r


# ---- orca_summary.py

def test_summary_opt_freq():
    out = run('orca_summary.py', EXAMPLES / 'water_optfreq.out').stdout
    assert 'terminated normally' in out
    assert '2 opt steps, CONVERGED' in out
    assert '3 SCFs, 22 iterations total' in out
    assert 'change -6.28 kcal/mol' in out          # -0.010 Eh x 627.5095
    assert '0 imaginary, lowest real 1600.00' in out


def test_summary_table_is_csv():
    out = run('orca_summary.py', '--table', EXAMPLES / 'water_optfreq.out').stdout
    row = next(csv.DictReader(out.splitlines()))
    assert float(row['E_el_Eh']) == -76.41
    assert float(row['G_Eh']) == -76.406
    assert row['n_imag'] == '0'


def test_summary_counts_unconverged_scan_points():
    out = run('orca_summary.py', EXAMPLES / 'h-transfer_scan.out').stdout
    assert '4 of 5 scan points converged' in out


# ---- scan_geoms.py

def test_geoms_drops_unconverged_point(tmp_path):
    out = run('scan_geoms.py', '-o', tmp_path, EXAMPLES / 'h-transfer_scan.out').stdout
    lines = (tmp_path / 'h-transfer_scan_scan-converged.xyz').read_text().splitlines()
    assert len(lines) == 4 * (7 + 2)               # 4 converged points, 7 atoms each
    assert [l.split()[2] for l in lines[1::9]] == ['1', '2', '3', '5']
    assert [l for l in out.splitlines() if 'local max' in l][0].split()[0] == '3'
    assert '+7.53' in out                          # step 3: 0.012 Eh x 627.5095
    assert (tmp_path / 'h-transfer_scan_scan-converged.svg').read_text().startswith('<svg')


def test_geoms_all_and_split(tmp_path):
    run('scan_geoms.py', '--all', '--split', '-o', tmp_path, EXAMPLES / 'h-transfer_scan.out')
    assert len(list(tmp_path.glob('*_scan-step*.xyz'))) == 5
    assert 'UNCONVERGED' in (tmp_path / 'h-transfer_scan_scan-step04.xyz').read_text()


def test_line_numbers_match_grep_despite_stray_carriage_return(tmp_path):
    f = tmp_path / 'cr.out'
    f.write_bytes(b'system message\rmore of it\n' + (EXAMPLES / 'h-transfer_scan.out').read_bytes())
    spec = importlib.util.spec_from_file_location('scan_geoms', SCRIPTS / 'scan_geoms.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    real = f.read_bytes().split(b'\n')
    for p in mod.parse(str(f)):
        assert real[p['Eline'] - 1].startswith(b'FINAL SINGLE POINT ENERGY')


# ---- scan_frags.py

def test_frags_follow_the_hydrogen(tmp_path):
    table = tmp_path / 'frags.csv'
    out = run('scan_frags.py', '--csv', table, EXAMPLES / 'h-transfer_scan.out').stdout
    assert 'H4 moved  C0 → O5' in out
    rows = list(csv.DictReader(table.open()))
    spin = {(r['step'], r['formula']): float(r['mul_s']) for r in rows}
    assert spin['1', 'HO'] == pytest.approx(1.0)   # radical starts on oxygen
    assert spin['5', 'CH3'] == pytest.approx(1.0)  # and ends on carbon
    assert {r['step'] for r in rows} == {'1', '2', '3', '5'}
    for step in ('1', '2', '3', '5'):              # fragments must add up to the whole system
        mine = [r for r in rows if r['step'] == step]
        assert sum(float(r['mul_q']) for r in mine) == pytest.approx(0, abs=1e-6)
        assert sum(float(r['mul_s']) for r in mine) == pytest.approx(1, abs=1e-6)


# ---- scan2d_map.py

def test_2d_map(tmp_path):
    pytest.importorskip('matplotlib')
    out = run('scan2d_map.py', EXAMPLES / 'h-transfer_2d-scan.out', '-o', tmp_path).stdout
    assert 'all 12 energies match' in out
    d = json.loads((tmp_path / 'h-transfer_2d-scan_2d.json').read_text())
    assert len(d['rows']) == 12 and d['emin_step'] == 3
    for r in d['rows']:                            # measured distances agree with the scan targets
        assert r['r1'] == pytest.approx(r['t1'], abs=1e-3)
        assert r['r2'] == pytest.approx(r['t2'], abs=1e-3)
    assert (tmp_path / 'h-transfer_2d-scan_2d.png').stat().st_size > 0


def test_2d_map_rejects_energy_mismatch(tmp_path):
    text = (EXAMPLES / 'h-transfer_2d-scan.out').read_text()
    head, table = text.split("The Calculated Surface using the 'Actual Energy'")
    f = tmp_path / 'bad.out'
    f.write_text(head + "The Calculated Surface using the 'Actual Energy'" + table.replace('-116.', '-117.', 1))
    r = run('scan2d_map.py', f, '-o', tmp_path, ok=False)
    assert r.returncode != 0 and 'does not match the summary table' in r.stderr


def test_2d_map_rejects_1d_scan(tmp_path):
    r = run('scan2d_map.py', EXAMPLES / 'h-transfer_scan.out', '-o', tmp_path, ok=False)
    assert r.returncode != 0 and 'exactly two bonds' in r.stderr


# ---- aimnet2orca.py and orcalastxyz

def test_aimnet2orca_picks_position_columns():
    lines = run('aimnet2orca.py', EXAMPLES / 'water_aimnet2.xyz').stdout.splitlines()
    assert lines[0] == '3'
    assert lines[3].split() == ['H', '0.00000000', '0.75700000', '-0.47100000']


def test_aimnet2orca_will_not_overwrite_input(tmp_path):
    f = tmp_path / 'a.xyz'
    f.write_text((EXAMPLES / 'water_aimnet2.xyz').read_text())
    before = f.read_text()
    assert run('aimnet2orca.py', f, '-o', tmp_path, ok=False).returncode == 1
    assert f.read_text() == before


def test_last_geometry():
    lines = run('orcalastxyz', EXAMPLES / 'water_optfreq.out').stdout.splitlines()
    assert lines[0] == '3' and len(lines) == 5
    assert float(lines[3].split()[2]) == 0.757     # optimized value; the start was 0.80


# ---- organize-jobdir

@pytest.fixture
def jobdir(tmp_path):
    d = tmp_path / 'jobs' / 'job'
    d.mkdir(parents=True)
    for n in ('a.out', 'a.inp', 'a.xyz', 'a.gbw', 'a.slurm.out', 'notes.md'):
        (d / n).write_text(n)
    return d


def organize(d, *flags):
    return run('organize-jobdir', *flags, d, env={**os.environ, 'HPC_MOUNT': str(d.parent.parent)}).stdout


def tree(d):
    return {str(p.relative_to(d)) for p in d.rglob('*') if p.is_file() and not p.name.startswith('.')}


def test_organize_dry_run_changes_nothing(jobdir):
    before = tree(jobdir)
    assert 'dry run' in organize(jobdir, '-n')
    assert tree(jobdir) == before


def test_organize_sorts_and_undo_restores(jobdir):
    before = tree(jobdir)
    organize(jobdir)
    assert tree(jobdir) == {'a.out', 'inp/a.inp', 'inp/a.xyz', 'gbw/a.gbw', 'slurm/a.slurm.out', 'notes.md'}
    undo = 'tac .organize-moves.tsv | while IFS=$\'\\t\' read -r t from to; do mv -n "$to" "$from"; done'
    subprocess.run(['bash', '-c', undo], cwd=jobdir, check=True)
    assert tree(jobdir) == before


@pytest.mark.parametrize('ref', ['a.gbw', './a.gbw', '/home/someone/jobs/job/a.gbw'])
def test_organize_keeps_gbw_that_an_input_needs(jobdir, ref):
    (jobdir / 'b.inp').write_text(f'%moinp "{ref}"\n')
    assert '%moinp in' in organize(jobdir)
    assert (jobdir / 'a.gbw').exists()


def test_organize_ignores_same_gbw_name_in_another_job(jobdir):
    other = jobdir.parent / 'other'
    other.mkdir()
    (other / 'b.inp').write_text('%moinp "a.gbw"\n')
    organize(jobdir)
    assert (jobdir / 'gbw' / 'a.gbw').exists()


def test_organize_leaves_running_job_alone(jobdir):
    (jobdir / 'a.slurm.running.out').write_text('')
    organize(jobdir)
    assert (jobdir / 'a.inp').exists() and (jobdir / 'a.gbw').exists()


def test_organize_never_overwrites(jobdir):
    (jobdir / 'inp').mkdir()
    (jobdir / 'inp' / 'a.inp').write_text('different')
    organize(jobdir)
    assert (jobdir / 'a.inp').read_text() == 'a.inp'
    assert (jobdir / 'inp' / 'a.inp').read_text() == 'different'


# ---- examples

def test_committed_examples_are_up_to_date(tmp_path):
    spec = importlib.util.spec_from_file_location('make_examples', EXAMPLES / 'make_examples.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.main(tmp_path)
    for f in tmp_path.iterdir():
        assert f.read_text() == (EXAMPLES / f.name).read_text()
