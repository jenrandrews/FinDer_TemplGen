import sys
from pathlib import Path

import pytest

TESTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS_DIR))
sys.path.insert(0, str(TESTS_DIR.parent))


def pytest_addoption(parser):
    parser.addoption('--update-baselines', action='store_true', default=False,
                     help='Rewrite tests/baselines/*.json from the current outputs instead of comparing.')
    parser.addoption('--runslow', action='store_true', default=False,
                     help='Also run slow tests (full, unmodified example runs).')


def pytest_configure(config):
    config.addinivalue_line('markers', 'slow: long-running test, only run with --runslow')


def pytest_collection_modifyitems(config, items):
    if config.getoption('--runslow'):
        return
    skip_slow = pytest.mark.skip(reason='slow test: use --runslow to run')
    for item in items:
        if 'slow' in item.keywords:
            item.add_marker(skip_slow)


@pytest.fixture
def update_baselines(request):
    return request.config.getoption('--update-baselines')
