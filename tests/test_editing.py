import psico.editing
import psico.querying
import os
import pytest
from pymol import cmd, CmdException
from pytest import approx

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
FILENAME_MULTISTATE = os.path.join(DATA_DIR, '1nmr-frag-nohydro.pdb')
FILENAME_WITH_MSE = os.path.join(DATA_DIR, '2x19-frag-mse.pdb')


def _fab_capped_peptide(name='m1'):
    # tripeptide ALA-CYS-GLY with capped C-terminus, no hydrogens, no formal charges
    cmd.fab('ACG', name)
    cmd.remove(name + ' and hydro')
    cmd.edit(name + ' and resi 3 and name C')
    cmd.attach('O', 4, 2, 'OXT')
    cmd.unpick()
    cmd.alter(name, 'formal_charge=0')


def test_split_chains():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1', chain='A')
    cmd.fab('EFG', 'm2', chain='B')
    cmd.create('m3', 'm1 m2')
    psico.editing.split_chains('m3')
    assert cmd.get_chains('m3_A') == ['A']
    assert cmd.get_chains('m3_B') == ['B']
    psico.editing.split_chains('m3', 'foo_')
    assert cmd.get_chains('foo_0001') == ['A']


def test_split_segis():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1', segi='A')
    cmd.fab('EFG', 'm2', segi='B')
    cmd.create('m3', 'm1 m2')
    assert psico.querying.get_segis('m3') == {'A', 'B'}
    psico.editing.split_segis('m3')
    assert psico.querying.get_segis('m3_A') == {'A'}
    assert psico.querying.get_segis('m3_B') == {'B'}
    psico.editing.split_segis('m3', 'foo_')
    assert cmd.count_atoms('foo_0001 & guide') == 3


def test_split_chains__pymol2():
    from pymol2 import PyMOL
    with PyMOL() as p1, PyMOL() as p2:
        p1.cmd.fab("A/1/ AA B/1/ GG", "m1")
        p2.cmd.fab("C/1/ CC D/1/ DD", "m1")
        psico.editing.split_chains("m1", _self=p1.cmd)
        psico.editing.split_chains("m1", _self=p2.cmd)
        assert p1.cmd.get_names() == ["m1", "m1_A", "m1_B"]
        assert p2.cmd.get_names() == ["m1", "m1_C", "m1_D"]


def test_split_molecules():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1')
    cmd.fab('EFG', 'm2')
    cmd.create('m3', 'm1 m2')
    psico.editing.split_molecules('m3')
    assert cmd.count_atoms('mol_01') == cmd.count_atoms('m1')
    assert cmd.count_atoms('mol_02') == cmd.count_atoms('m2')
    psico.editing.split_molecules('m3', 'foo_')
    assert cmd.count_atoms('foo_01') == cmd.count_atoms('m1')


def test_split():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1')
    psico.editing.split('byres', 'm1')
    assert cmd.count_atoms('entity01') == cmd.count_atoms('m1 & resn ALA')
    assert cmd.count_atoms('entity02') == cmd.count_atoms('m1 & resn CYS')
    assert cmd.count_atoms('entity03') == cmd.count_atoms('m1 & resn ASP')
    psico.editing.split('byres', 'm1', 'foo_')
    assert cmd.count_atoms('foo_01') == cmd.count_atoms('m1 & resn ALA')


def test_rmsf2b():
    cmd.reinitialize()
    cmd.load(FILENAME_MULTISTATE)
    psico.editing.rmsf2b()
    my_values = []
    cmd.iterate('resi 80 & guide', 'my_values.append(b)', space=locals())
    assert my_values == approx([3.266], rel=1e-2)
    psico.editing.rmsf2b(linearscale=-1, var='q')
    my_values = []
    cmd.iterate('resi 80 & guide', 'my_values.append(q)', space=locals())
    assert my_values == approx([842.231], rel=1e-2)


def test_set_sequence():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1')
    psico.editing.set_sequence('EFG')
    myseq = []
    cmd.iterate('guide', 'myseq.append(resn)', space=locals())
    assert myseq == ['GLU', 'PHE', 'GLY']
    psico.editing.set_sequence('HI', start=2)
    myseq = []
    cmd.iterate('guide', 'myseq.append(resn)', space=locals())
    assert myseq == ['GLU', 'HIS', 'ILE']


def test_alphatoall():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1')
    cmd.alter('guide', 'color = resv')
    psico.editing.alphatoall('all', 'color')
    my_values = []
    cmd.iterate('all', 'my_values.append(color)', space=locals())
    assert set(my_values) == set([1, 2, 3])
    cmd.alter('name N', 'color = resv + 3')
    psico.editing.alphatoall('all', 'color', operator='(name N) and')
    my_values = []
    cmd.iterate('all', 'my_values.append(color)', space=locals())
    assert set(my_values) == set([4, 5, 6])


def test_mse2met():
    cmd.reinitialize()
    cmd.load(FILENAME_WITH_MSE)
    assert cmd.count_atoms('resn MSE') == 16
    assert cmd.count_atoms('name SE') == 2
    psico.editing.mse2met()
    assert cmd.count_atoms('resn MSE') == 0
    assert cmd.count_atoms('name SE') == 0
    assert cmd.count_atoms('resn MET') == 16
    assert cmd.count_atoms('name SD') == 2


def test_polyala():
    cmd.reinitialize()
    cmd.fab('EFG', 'm1')
    psico.editing.polyala()
    assert cmd.count_atoms('name CA') == 3
    assert cmd.count_atoms('name CB') == 2
    assert cmd.count_atoms('name CG+CD+CD1+CD2+2HG+3HG+1HD+2HD') == 0


def test_stub2ala():
    cmd.reinitialize()
    cmd.fab('EFG', 'm1')
    cmd.remove('not (backbone or name CB)')
    psico.editing.stub2ala()
    my_values = []
    cmd.iterate('guide', 'my_values.append(resn)', space=locals())
    assert my_values == ['ALA', 'ALA', 'GLY']


def test_remove_alt():
    cmd.reinitialize()
    cmd.fab('AC', 'm1')
    cmd.alter('resn ALA', 'alt="A"')
    cmd.alter('resn CYS', 'alt="B"')
    cmd.create('m2', 'm1')
    cmd.create('m3', 'm1')
    cmd.alter('m3', 'alt = {"A": "X", "B": "Y"}[alt]')
    cmd.create('m4', 'm1 m3')
    assert cmd.count_atoms('m4') == 42
    psico.editing.remove_alt('m1', keep='A')
    psico.editing.remove_alt('m2', keep='B')
    assert cmd.count_atoms('m1') == 10
    assert cmd.count_atoms('m2') == 11
    psico.editing.remove_alt('m3', keep='first')
    assert cmd.count_atoms('m3') == 21
    psico.editing.remove_alt('m4', keep='first')
    assert cmd.count_atoms('m4') == 21
    with pytest.raises(CmdException, match="single letter"):
        psico.editing.remove_alt('m1', keep='last')


@pytest.mark.exe
def test_dssp():
    cmd.reinitialize()
    cmd.load(FILENAME_MULTISTATE)
    cmd.set_symmetry("*", 1, 1, 1, 90, 90, 90, "P 1")
    psico.editing.dssp(raw='resn')
    my_values = []
    cmd.iterate('guide', 'my_values.append((ss, resn))', space=locals())
    assert my_values == [
        ('L', ' '), ('L', 'T'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('L', 'T'), ('L', 'T'),
        ('L', ' '), ('L', ' '), ('L', 'T'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('L', 'T'), ('L', 'T'), ('L', ' '),
        ('L', ' ')]


@pytest.mark.exe
def test_stride():
    cmd.reinitialize()
    cmd.load(FILENAME_MULTISTATE)
    psico.editing.stride(raw='resn')
    my_values = []
    cmd.iterate('guide', 'my_values.append((ss, resn))', space=locals())
    assert my_values == [
        ('L', 'C'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('L', 'C'),
        ('L', 'C'), ('L', 'C'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('L', 'T'), ('L', 'T'), ('L', 'T'),
        ('L', 'C')]


@pytest.mark.web
def test_sst():
    cmd.reinitialize()
    cmd.load(FILENAME_MULTISTATE)
    psico.editing.sst(raw='resn')
    my_values = []
    cmd.iterate('guide', 'my_values.append((ss, resn))', space=locals())
    assert my_values == [
        ('L', 'C'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('L', 'C'),
        ('L', 'C'), ('H', 'I'), ('H', 'I'), ('H', 'I'), ('H', 'I'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'), ('H', 'H'),
        ('H', 'H'), ('H', 'H'), ('L', 'C'), ('L', 'C'), ('L', 'C'),
        ('L', 'C')]


def test_set_phipsi():
    cmd.reinitialize()
    cmd.fab('ACDEF', 'm1')
    psico.editing.set_phipsi('all', 160, 160)
    psico.editing.set_phipsi('resi 2+4', 120)
    psico.editing.set_phipsi('resi 3+4', psi=-140)
    assert cmd.get_phipsi('resi 2')['m1', 12] == approx((120., 160.))
    assert cmd.get_phipsi('resi 3')['m1', 23] == approx((160., -140.))
    assert cmd.get_phipsi('resi 4')['m1', 35] == approx((120., -140.))


def test_update_identifiers():
    cmd.reinitialize()
    cmd.fab('ACD', 'm1')
    cmd.fab('ACD', 'm2')
    cmd.remove('m1 and not backbone')
    cmd.alter('m1', '(segi, chain) = ("Segi", "Chain")')
    psico.editing.update_identifiers('m2', 'm1', identifiers='segi chain')
    assert cmd.get_chains('m2') == ['Chain']
    my_values = []
    cmd.iterate('m2', 'my_values.append(segi)', space=locals())
    assert set(my_values) == set(["Segi"])


def test_rename_hydrogens():
    pytest.importorskip("biotite")
    cmd.reinitialize()
    cmd.fab("A", "m1")  # single ALA residue with hydrogens
    assert cmd.count_atoms("m1 and hydro") == 5
    cmd.alter("m1 and hydro", 'name = "HX"')
    psico.editing.rename_hydrogens("m1")
    names = []
    cmd.iterate("m1 and hydro", "names.append(name)", space=locals())
    assert "HX" not in names
    assert set(names) == {"H", "HA", "HB1", "HB2", "HB3"}


def test_protonate_fc():
    cmd.reinitialize()
    cmd.fab("EHK", "m1")
    cmd.edit("3/C")
    cmd.attach("O", 4, 2, "OXT")
    cmd.unpick()
    psico.editing.protonate_fc("m1", pH=1.0)
    assert cmd.count_atoms("hydro") == 31  # protonated OXT
    psico.editing.protonate_fc("m1", pH=3.5)
    assert cmd.count_atoms("hydro") == 30
    psico.editing.protonate_fc("m1", pH=5.9)
    assert cmd.count_atoms("hydro") == 29
    psico.editing.protonate_fc("m1", pH=6.1)
    assert cmd.count_atoms("hydro") == 28
    psico.editing.protonate_fc("m1", pH=13.0)
    assert cmd.count_atoms("hydro") == 26  # deprotonated N-term


@pytest.mark.openmm
def test_h_add_openmm():
    pytest.importorskip("openmm")
    cmd.reinitialize()
    _fab_capped_peptide()
    n_heavy = cmd.count_atoms("m1")

    # in place: hydrogens are added to the object, with bonds
    psico.editing.h_add_openmm("m1")
    n_h = cmd.count_atoms("m1 and hydro")
    assert n_h > 0
    assert cmd.count_atoms("m1") == n_heavy + n_h
    assert cmd.count_atoms(
        "m1 and hydro and not bound_to (m1 and not hydro)") == 0

    # name= creates a new object with hydrogens, source object untouched
    cmd.reinitialize()
    _fab_capped_peptide()
    psico.editing.h_add_openmm("m1", name="m2")
    assert "m2" in cmd.get_names()
    assert cmd.count_atoms("m1 and hydro") == 0
    assert cmd.count_atoms("m2 and hydro") == n_h
    assert cmd.count_atoms(
        "m2 and hydro and not bound_to (m2 and not hydro)") == 0

    # empty selection raises
    with pytest.raises(CmdException):
        psico.editing.h_add_openmm("m1 and name ZZZ")

    # formal charges raise
    cmd.alter("m1 and name CA and resi 1", "formal_charge=1")
    with pytest.raises(UserWarning):
        psico.editing.h_add_openmm("m1")
