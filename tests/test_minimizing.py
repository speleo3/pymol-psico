import psico.minimizing
from pymol import cmd, CmdException
import re
import pytest
from pytest import approx


def _fab_capped_peptide(name='m1'):
    # tripeptide ALA-CYS-GLY with capped C-terminus, no hydrogens, no formal charges
    cmd.fab('ACG', name)
    cmd.remove(name + ' and hydro')
    cmd.edit(name + ' and resi 3 and name C')
    cmd.attach('O', 4, 2, 'OXT')
    cmd.unpick()
    cmd.alter(name, 'formal_charge=0')


def test_get_fixed_indices():
    cmd.reinitialize()
    cmd.fragment("gly", "m1")
    cmd.flag("fix", "elem N+O")
    r = psico.minimizing.get_fixed_indices("m1", 1, _self=cmd)
    assert r == [0, 3]
    r = psico.minimizing.get_fixed_indices("m1 & elem C+O", 1, _self=cmd)
    assert r == [2]


def test_load_or_update():
    cmd.reinitialize()
    cmd.fragment("gly", "m1")
    molstr = cmd.get_str("mol", "m1")
    psico.minimizing.load_or_update(molstr, "m2", "m1", 1, _self=cmd)
    assert cmd.rms_cur("m2", "m1", matchmaker=-1) == approx(0.0)
    cmd.alter_state(1, "m1", "(x,y,z) = (x*2, y*2, z*2)")
    assert cmd.rms("m2", "m1", matchmaker=-1) > 1
    psico.minimizing.load_or_update(molstr, "", "m1", 1, _self=cmd)
    assert cmd.get_names() == ["m1", "m2"]
    assert cmd.rms("m2", "m1", matchmaker=-1) == approx(0.0)


@pytest.mark.openbabel
def test_minimize_ob():
    cmd.reinitialize()
    cmd.fab("ACD", "m1")
    cmd.copy("m2", "m1")
    psico.minimizing.minimize_ob("m2", nsteps=100, ff="UFF")
    r = cmd.rms("m2", "m1")
    assert r == approx(0.1739, abs=1e-2)
    psico.minimizing.minimize_ob("m2", nsteps=100, ff="MMFF94s")
    r = cmd.rms("m2", "m1")
    assert r == approx(0.2198, abs=1e-2)


@pytest.mark.rdkit
def test_minimize_rdkit():
    cmd.reinitialize()
    cmd.fab("ACD", "m1")
    cmd.copy("m2", "m1")
    psico.minimizing.minimize_rdkit("m2", nsteps=100, ff="MMFF94")
    r = cmd.rms("m2", "m1")
    assert r == approx(0.7118, abs=1e-2)
    psico.minimizing.minimize_rdkit("m2", nsteps=100, ff="UFF")
    r = cmd.rms("m2", "m1")
    abs_UFF = 0.03
    assert r == approx(0.9508, abs=abs_UFF)


@pytest.mark.openbabel
def test_clean_ob():
    cmd.reinitialize()
    cmd.fab("ACD", "m1")
    cmd.copy("m2", "m1")
    psico.minimizing.clean_ob("m2 & resn CYS+ASP", "m2")
    r = cmd.rms("m2 & resn ALA & not hydro", "m1 & resn ALA")
    assert r == approx(0.0)
    r = cmd.rms("m2", "m1")
    assert r == approx(0.1108, abs=1e-2)


def _printed_energy(capsys):
    out = capsys.readouterr().out
    return float(re.search(r"Energy:\s*(-?[\d.]+)", out).group(1))


@pytest.mark.openmm
def test_minimize_openmm(capsys):
    pytest.importorskip("openmm")

    # minimization lowers the potential energy, atom count unchanged
    cmd.reinitialize()
    _fab_capped_peptide()
    n = cmd.count_atoms("m1")
    psico.minimizing.minimize_openmm("m1", nsteps=100, quiet=0)
    e1 = _printed_energy(capsys)
    psico.minimizing.minimize_openmm("m1", nsteps=100, quiet=0)
    e2 = _printed_energy(capsys)
    assert e2 <= e1
    assert cmd.count_atoms("m1") == n

    # fixed atoms (flag fix) keep their positions
    cmd.reinitialize()
    _fab_capped_peptide()
    ca0 = list(cmd.get_model("m1 and name CA and resi 2").atom[0].coord)
    cmd.flag("fix", "m1 and name CA and resi 2")
    cmd.alter_state(1, "m1", "(x,y,z) = (x+1.0, y+1.0, z+1.0)")
    psico.minimizing.minimize_openmm("m1", nsteps=100)
    ca1 = list(cmd.get_model("m1 and name CA and resi 2").atom[0].coord)
    assert ca1 == approx([c + 1.0 for c in ca0], abs=0.05)

    # name= creates a new object, source object unchanged
    cmd.reinitialize()
    _fab_capped_peptide()
    cmd.copy("m2", "m1")
    psico.minimizing.minimize_openmm("m1", nsteps=20, name="m3")
    assert "m3" in cmd.get_names()
    assert cmd.count_atoms("m3") == cmd.count_atoms("m1")
    assert cmd.rms_cur("m1", "m2") == approx(0.0)

    # empty selection raises
    with pytest.raises(CmdException):
        psico.minimizing.minimize_openmm("m1 and name ZZZ")
