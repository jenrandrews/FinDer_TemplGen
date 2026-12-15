'''
Shared helpers for the make*.py regression tests.

Each test copies a *_EXAMPLE directory into a temporary working directory,
runs a script there exactly as a user would (so relative paths in the example
configs resolve), then fingerprints every file the run produced and compares
the fingerprints with a committed baseline in tests/baselines/.

Fingerprints:
  - small text files (<= SMALL_FILE_LINES lines) are stored token by token;
  - larger files (templates, data_ files) store their first HEADER_LINES lines
    token by token plus summary statistics of all remaining numeric values.
Numeric tokens are compared with a tolerance, other tokens exactly.
'''

import ast
import json
import math
import os
import pprint
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
BASELINE_DIR = Path(__file__).resolve().parent / 'baselines'

SMALL_FILE_LINES = 60
HEADER_LINES = 2
RTOL = float(os.environ.get('FDT_TEST_RTOL', '1e-4'))
ATOL = float(os.environ.get('FDT_TEST_ATOL', '1e-5'))
SCRIPT_TIMEOUT = int(os.environ.get('FDT_TEST_TIMEOUT', '1800'))

# Generated files that may be lying around in a developer's *_EXAMPLE
# directory and must not be copied into the test run.
GENERATED_PATTERNS = ('template_*', 'data_*', 'rupture_L*', 'rupinfo.tbl',
                      'template_info.txt', 'latitude.dat', 'longitude.dat',
                      '*.png', '*.log', 'Templates_PGA_*')

_TOKEN_SPLIT = re.compile(r'[\s,]+')


# --------------------------------------------------------------------------
# Running scripts
# --------------------------------------------------------------------------

def read_conf(path):
    '''Read a config file the same way wrapOQ.rdConfig does.'''
    with open(path) as fin:
        lines = [l.strip() for l in fin if not l.lstrip().startswith('#')]
    return ast.literal_eval(''.join(lines))


def gm_type(workdir, calc_relpath):
    '''Ground-motion type the scripts put in output names (they default to PGA).'''
    return str(read_conf(Path(workdir) / calc_relpath).get('gmtype', 'PGA')).upper()


def write_conf(path, conf):
    '''Write a config dict in the Python-literal format rdConfig reads.'''
    with open(path, 'w') as fout:
        fout.write(pprint.pformat(conf, sort_dicts=False) + '\n')


def deep_update(base, overrides):
    for key, val in overrides.items():
        if isinstance(val, dict) and isinstance(base.get(key), dict):
            deep_update(base[key], val)
        else:
            base[key] = val
    return base


def prepare_workdir(tmp_path, example_dir):
    '''Copy an example directory (inputs only) into tmp_path.'''
    shutil.copytree(REPO_ROOT / example_dir, tmp_path / example_dir,
                    ignore=shutil.ignore_patterns(*GENERATED_PATTERNS))
    return tmp_path


def override_conf(workdir, conf_relpath, overrides, new_name):
    '''Write a modified copy of a config next to the original; return its relative path.'''
    conf = deep_update(read_conf(workdir / conf_relpath), overrides)
    new_rel = str(Path(conf_relpath).with_name(new_name))
    write_conf(workdir / new_rel, conf)
    return new_rel


def run_script(script, workdir, gmpe, event, calc, extra_args=()):
    '''
    Run a make*.py script in workdir and fail loudly if it did not succeed.
    The scripts sometimes exit with status 0 after logging an error, so the
    log is checked as well as the return code.
    '''
    cmd = [sys.executable, str(REPO_ROOT / script), '-g', gmpe, '-e', event, '-c', calc, *extra_args]
    proc = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True,
                          timeout=SCRIPT_TIMEOUT)
    logs = sorted(Path(workdir).glob(f'{Path(script).stem}_*.log'))
    logtext = logs[-1].read_text() if logs else ''
    msg = (f'{script} failed (rc={proc.returncode})\n--- stderr ---\n{proc.stderr[-4000:]}'
           f'\n--- log ---\n{logtext[-4000:]}')
    assert proc.returncode == 0, msg
    assert 'Traceback' not in proc.stderr, msg
    assert ' - CRITICAL - ' not in logtext and ' - ERROR - ' not in logtext, msg
    return proc


def snapshot(workdir):
    return {p for p in Path(workdir).rglob('*') if p.is_file()}


def new_outputs(workdir, before):
    '''Files created by the run, excluding logs.'''
    return sorted(p for p in snapshot(workdir) - before if p.suffix != '.log')


# --------------------------------------------------------------------------
# Fingerprinting and comparison
# --------------------------------------------------------------------------

def _tok(t):
    try:
        v = float(t)
    except ValueError:
        return t
    return v if math.isfinite(v) else t


def _tokens(line):
    return [_tok(t) for t in _TOKEN_SPLIT.split(line.strip()) if t]


def fingerprint_file(path):
    lines = Path(path).read_text().splitlines()
    if len(lines) <= SMALL_FILE_LINES:
        return {'kind': 'full', 'lines': [_tokens(l) for l in lines]}
    header = [_tokens(l) for l in lines[:HEADER_LINES]]
    vals, nonnum = [], 0
    for l in lines[HEADER_LINES:]:
        for t in _tokens(l):
            if isinstance(t, float):
                vals.append(t)
            else:
                nonnum += 1
    arr = np.asarray(vals, dtype=float)
    stats = {'n_lines': len(lines), 'n_values': int(arr.size), 'n_nonnumeric': nonnum}
    if arr.size:
        stats.update({'min': float(arr.min()), 'max': float(arr.max()),
                      'mean': float(arr.mean()), 'std': float(arr.std()),
                      'abs_sum': float(np.abs(arr).sum())})
    return {'kind': 'summary', 'header': header, 'stats': stats}


def fingerprint_outputs(workdir, files):
    return {str(Path(f).relative_to(workdir)).replace(os.sep, '/'): fingerprint_file(f)
            for f in files}


def _compare(exp, act, where, errors):
    if isinstance(exp, float) and isinstance(act, float):
        if not math.isclose(exp, act, rel_tol=RTOL, abs_tol=ATOL):
            errors.append(f'{where}: expected {exp!r}, got {act!r}')
    elif isinstance(exp, dict) and isinstance(act, dict):
        for k in sorted(set(exp) | set(act)):
            if k not in act:
                errors.append(f'{where}.{k}: missing')
            elif k not in exp:
                errors.append(f'{where}.{k}: unexpected')
            else:
                _compare(exp[k], act[k], f'{where}.{k}', errors)
    elif isinstance(exp, list) and isinstance(act, list):
        if len(exp) != len(act):
            errors.append(f'{where}: length {len(act)} != expected {len(exp)}')
        for i, (e, a) in enumerate(zip(exp, act)):
            _compare(e, a, f'{where}[{i}]', errors)
    elif isinstance(exp, (int, float)) and isinstance(act, (int, float)) and not isinstance(exp, bool):
        _compare(float(exp), float(act), where, errors)
    elif exp != act:
        errors.append(f'{where}: expected {exp!r}, got {act!r}')


def check_against_baseline(name, fingerprints, update):
    '''
    Compare fingerprints with tests/baselines/<name>.json.
    With update=True (pytest --update-baselines) the baseline is rewritten instead.
    '''
    path = BASELINE_DIR / f'{name}.json'
    if update or not path.exists():
        BASELINE_DIR.mkdir(exist_ok=True)
        path.write_text(json.dumps(fingerprints, indent=1, sort_keys=True) + '\n')
        if not update:
            raise AssertionError(f'No baseline existed; wrote {path}. Review and commit it, then re-run.')
        return
    expected = json.loads(path.read_text())
    missing = sorted(set(expected) - set(fingerprints))
    extra = sorted(set(fingerprints) - set(expected))
    errors = []
    if missing:
        errors.append(f'{len(missing)} expected output file(s) not produced, e.g. {missing[:5]}')
    if extra:
        errors.append(f'{len(extra)} unexpected output file(s), e.g. {extra[:5]}')
    for f in sorted(set(expected) & set(fingerprints)):
        _compare(expected[f], fingerprints[f], f, errors)
    assert not errors, (f'Outputs differ from baseline {path.name} '
                        f'({len(errors)} difference(s)):\n  ' + '\n  '.join(errors[:40]) +
                        '\nIf the change is intended, run: pytest --update-baselines')
