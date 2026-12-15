import pytest

SCRIPT = 'makeScenarioStnData.py'
EX = 'makeScenarioStnData_EXAMPLE'


@pytest.mark.skip(reason=(
    'makeScenarioStnData.py cannot currently run its example: '
    "(1) calc_EXAMPLE.conf has an empty points_file, which the script requires; "
    '(2) the epicentre grid and strikes are hard-coded (hundreds of locations x up to 12 strikes '
    'x 66 magnitudes), far too slow for a check; '
    '(3) cartopy downloads Natural Earth 10m land data at run time. '
    'Once the script reads its scenario grid from config, replace this with a run + baseline test '
    'like the other test_make*.py files.'))
def test_example():
    pass
