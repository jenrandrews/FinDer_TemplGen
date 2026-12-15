from helpers import (prepare_workdir, run_script, snapshot, new_outputs,
                     fingerprint_outputs, check_against_baseline, gm_type)

SCRIPT = 'makeEventData.py'
EX = 'makeEventData_EXAMPLE'
GMPE = f'{EX}/gmpe_EXAMPLE.conf'
EVENT = f'{EX}/event_EXAMPLE.conf'
RUPDIR = 'alpine_fault_rupture_json'


def test_example_grid(tmp_path, update_baselines):
    '''Templates for each rupture_*.json in the example rupture directory.'''
    wd = prepare_workdir(tmp_path, EX)
    before = snapshot(wd)
    calc = f'{EX}/calc_grid_EXAMPLE.conf'
    run_script(SCRIPT, wd, GMPE, EVENT, calc)
    out = new_outputs(wd, before)
    names = {p.name for p in out}
    assert {'rupinfo.tbl', 'template_info.txt'} <= names
    imt = gm_type(wd, calc)
    templates = [p for p in out if p.name.startswith(f'template_{imt}_L')]
    assert len(templates) == 3
    assert all(p.parent.name == RUPDIR for p in templates)
    check_against_baseline('makeEventData_grid',
                           fingerprint_outputs(wd, out), update_baselines)


def test_example_points(tmp_path, update_baselines):
    '''FinDer data_ files at the example station points for each rupture.'''
    wd = prepare_workdir(tmp_path, EX)
    before = snapshot(wd)
    run_script(SCRIPT, wd, GMPE, EVENT, f'{EX}/calc_pts_EXAMPLE.conf')
    out = new_outputs(wd, before)
    data = [p for p in out if p.name.startswith('data_0_')]
    assert len(data) == 3
    nstn = sum(1 for _ in open(wd / EX / 'stn_points.dat'))
    for p in data:
        assert sum(1 for _ in open(p)) == nstn + 1  # header + one line per station
    check_against_baseline('makeEventData_points',
                           fingerprint_outputs(wd, out), update_baselines)
