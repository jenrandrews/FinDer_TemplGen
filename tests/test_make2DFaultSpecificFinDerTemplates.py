import pytest

from helpers import (prepare_workdir, override_conf, run_script, snapshot, new_outputs,
                     fingerprint_outputs, check_against_baseline, read_conf, gm_type)

SCRIPT = 'make2DFaultSpecificFinDerTemplates.py'
EX = 'make2DFaultSpecificFinDerTemplates_EXAMPLE'
GMPE = f'{EX}/gmpe_EXAMPLE.conf'
EVENT = f'{EX}/event_EXAMPLE.conf'
CALC = f'{EX}/calc_EXAMPLE.conf'

# The full example takes ~5 minutes. This reduced version (coarser grid,
# narrower magnitude range, smaller sets) takes ~40 s yet still produces
# several template sets, so set splitting and all output types are exercised.
FAST_OVERRIDES = {
    'magrange': {'magmin': 7.0, 'magmax': 7.5},
    'grid': {'griddkm': 10.},
    'fault-specific': {'maxperset': 20, 'minperset': 5},
}


def _check_structure(wd, calc):
    name = read_conf(wd / calc)['fault-specific']['name']
    imt = gm_type(wd, calc)
    dprefix = f'Templates_{imt}_'
    sets = sorted(p for p in wd.iterdir() if p.is_dir() and p.name.startswith(f'{dprefix}{name}_'))
    assert sets, f'no {dprefix}{name}_* template set directories written'
    for d in sets:
        files = {p.name for p in d.iterdir()}
        assert {'rupinfo.tbl', 'template_info.txt', 'latitude.dat', 'longitude.dat'} <= files, d
        ntempl = sum(f.startswith(f'template_{imt}_L') for f in files)
        nrup = sum(f.startswith('rupture_L') for f in files)
        assert ntempl > 0 and ntempl == nrup, d
        setname = d.name[len(dprefix):]
        setfile = wd / f'{setname}.txt'
        assert setfile.is_file(), setfile
        settext = setfile.read_text()
        assert 'CENTROID_POLYGON' in settext
        assert f'conf/{d.name}\n' in settext, f'{setfile.name}: TEMPLATE_DIRECTORY does not match {d.name}'
    return sets


def test_example_fast(tmp_path, update_baselines):
    wd = prepare_workdir(tmp_path, EX)
    calc = override_conf(wd, CALC, FAST_OVERRIDES, 'calc_fast.conf')
    before = snapshot(wd)
    run_script(SCRIPT, wd, GMPE, EVENT, calc)
    out = new_outputs(wd, before)
    sets = _check_structure(wd, calc)
    assert len(sets) > 1
    check_against_baseline('make2DFaultSpecificFinDerTemplates_fast',
                           fingerprint_outputs(wd, out), update_baselines)


@pytest.mark.slow
def test_example_full(tmp_path, update_baselines):
    '''The unmodified example (~5 minutes). Run with --runslow.'''
    wd = prepare_workdir(tmp_path, EX)
    before = snapshot(wd)
    run_script(SCRIPT, wd, GMPE, EVENT, CALC)
    out = new_outputs(wd, before)
    _check_structure(wd, CALC)
    check_against_baseline('make2DFaultSpecificFinDerTemplates_full',
                           fingerprint_outputs(wd, out), update_baselines)
