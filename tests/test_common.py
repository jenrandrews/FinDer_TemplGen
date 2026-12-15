'''
Fast checks that apply to every script: configs load, the config reader
cannot execute code, each script starts, and no script uses undefined names.
'''

import subprocess
import sys
from pathlib import Path

import pytest

from helpers import REPO_ROOT

SCRIPTS = ['makeFinDerTemplates.py', 'makeEventData.py',
           'make2DFaultSpecificFinDerTemplates.py', 'makeScenarioStnData.py']
EXAMPLE_CONFS = sorted(REPO_ROOT.glob('*_EXAMPLE/*.conf'))


@pytest.mark.parametrize('conf', EXAMPLE_CONFS, ids=lambda p: f'{p.parent.name}/{p.name}')
def test_example_conf_loads(conf):
    import wrapOQ
    d = wrapOQ.rdConfig(conf)
    assert isinstance(d, dict) and d


def test_rdConfig_ignores_comment_lines(tmp_path):
    import wrapOQ
    f = tmp_path / 'c.conf'
    f.write_text('{\n  # a comment\n  "a": 1.,\n#  "b": 2,\n  "c": True\n}\n')
    assert wrapOQ.rdConfig(f) == {'a': 1.0, 'c': True}


def test_rdConfig_does_not_execute_code(tmp_path):
    import wrapOQ
    marker = tmp_path / 'pwned'
    f = tmp_path / 'evil.conf'
    f.write_text(f"{{'x': __import__('pathlib').Path({str(marker)!r}).touch()}}\n")
    with pytest.raises((ValueError, SyntaxError)):
        wrapOQ.rdConfig(f)
    assert not marker.exists()


@pytest.mark.parametrize('script', SCRIPTS)
def test_script_starts(script, tmp_path):
    '''Imports resolve and argument parsing works (catches import-time errors).'''
    proc = subprocess.run([sys.executable, str(REPO_ROOT / script), '--help'],
                          cwd=tmp_path, capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-4000:]
    assert '--gmpe' in proc.stdout


@pytest.mark.parametrize('script', SCRIPTS + ['wrapOQ.py'])
def test_no_undefined_names(script):
    '''Static check with pyflakes for names that would raise NameError at run time.'''
    pytest.importorskip('pyflakes')
    proc = subprocess.run([sys.executable, '-m', 'pyflakes', str(REPO_ROOT / script)],
                          capture_output=True, text=True)
    undefined = [l for l in proc.stdout.splitlines() if 'undefined name' in l]
    assert not undefined, '\n'.join(undefined)
