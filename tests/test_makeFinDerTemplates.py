from helpers import (prepare_workdir, override_conf, run_script, snapshot, new_outputs,
                     fingerprint_outputs, check_against_baseline, gm_type)

SCRIPT = 'makeFinDerTemplates.py'
EX = 'makeFinDerTemplates_EXAMPLE'
GMPE = f'{EX}/gmpe_EXAMPLE.conf'
EVENT = f'{EX}/event_EXAMPLE.conf'
CALC = f'{EX}/calc_EXAMPLE.conf'


def test_example(tmp_path, update_baselines):
    '''The unmodified example: symmetric templates plus rupinfo files.'''
    wd = prepare_workdir(tmp_path, EX)
    before = snapshot(wd)
    run_script(SCRIPT, wd, GMPE, EVENT, CALC)
    out = new_outputs(wd, before)
    names = {p.name for p in out}
    assert {'rupinfo.tbl', 'template_info.txt'} <= names
    imt = gm_type(wd, CALC)
    assert sum(n.startswith(f'template_{imt}_L') for n in names) == 10
    check_against_baseline('makeFinDerTemplates_example',
                           fingerprint_outputs(wd, out), update_baselines)


def test_example_asym_dipping(tmp_path, update_baselines):
    '''
    Example with asymmetric templates for a 45 degree dip, so the asym
    masking code (xcorr / masklonind) is exercised.
    '''
    wd = prepare_workdir(tmp_path, EX)
    calc = override_conf(wd, CALC, {'grid': {'asym': True}, 'rupinfo': False}, 'calc_asym.conf')
    event = override_conf(wd, EVENT, {'evmech': {'dip': 45., 'rake': 90.}}, 'event_dip45.conf')
    before = snapshot(wd)
    run_script(SCRIPT, wd, GMPE, event, calc)
    out = new_outputs(wd, before)
    sym = [p for p in out if p.name.endswith('_Azi0.txt')]
    asym = [p for p in out if p.name.endswith('_Azi0_asym.txt')]
    assert len(sym) == len(asym) == 10
    check_against_baseline('makeFinDerTemplates_asym_dip45',
                           fingerprint_outputs(wd, out), update_baselines)
