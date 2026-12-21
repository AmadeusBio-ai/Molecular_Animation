"""miRFP670nano3 (7LSC chain B): the facts the film depends on (projects/mirfp670nano3/pocket.py)."""
import sys

import numpy as np
import pytest

from conftest import ROOT

HERE = ROOT / 'projects' / 'mirfp670nano3'
CIF = ROOT / 'assets' / 'pdb' / '7LSC.cif'
pytestmark = pytest.mark.skipif(not (HERE / 'pocket.py').exists() or not CIF.exists(), reason='project or structure absent')


@pytest.fixture(scope='module')
def chain():
    sys.path.insert(0, str(HERE))
    from molanim import structure as St
    import pocket
    t, _ = St.read_mmcif(CIF)
    t = St.first_conformer(t)
    return pocket, St.select(t, t['chain'] == 'B')


def test_chain_b_is_complete_with_its_biliverdin(chain):
    pocket, t = chain
    f = pocket.facts(t)
    assert (f['first'], f['last'], f['residues'], f['gaps']) == (1, 147, 147, [])
    assert f['bv_atoms'] == 43 and f['bv_resi'] == [900]
    assert f['cys_sg_bv_cac_A'] == pytest.approx(1.70, abs=0.01)       # thioether bond to Cys86


def test_open_direction_sees_the_chromophore(chain):
    pocket, t = chain
    bv = t['resn'] == pocket.BV
    d, occ, median = pocket.open_direction(t['xyz'][~bv], t['xyz'][bv].mean(0))
    assert np.linalg.norm(d) == pytest.approx(1.0)
    assert occ <= 5 and median > 20


def test_occlusion_counts_atoms_on_the_ray():
    import importlib.util
    spec = importlib.util.spec_from_file_location('pocket', HERE / 'pocket.py')
    pocket = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pocket)
    X = np.array([[0, 0, 10.0], [0, 0, -10.0], [10, 0, 0]])
    dirs = np.array([[0, 0, 1.0], [1, 0, 0], [0, 1, 0]])
    assert pocket.occlusion(X, np.zeros(3), dirs).tolist() == [1, 1, 0]
