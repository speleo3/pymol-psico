'''
(c) 2011 Thomas Holder, MPI for Developmental Biology

License: BSD-2-Clause
'''

import functools
import sys

from pymol import cmd, CmdException
from typing import Tuple

_auto_arg0_zoom = cmd.auto_arg[0]['zoom']


def _assert_package_import():
    if not __name__.endswith('.editing'):
        raise CmdException("Must do 'import psico.editing' instead of 'run ...'")


def split(operator, selection, prefix='entity', *, _self=cmd):
    '''
DESCRIPTION

    Create a single object for each entity in selection, defined by operator
    (e.g. bymolecule, bysegment, ...). Returns the number of created objects.
    '''
    _self.disable(' '.join(_self.get_object_list(selection)))
    tmp = _self.get_unused_name('_')
    _self.create(tmp, selection)

    r = 0
    while _self.count_atoms(tmp) > 0:
        name = _self.get_unused_name(prefix)
        _self.extract(name, operator + ' first model ' + tmp)
        r += 1

    _self.delete(tmp)
    return r


def split_molecules(selection='(all)', prefix='mol_', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Create a single object for each molecule (covalently connected entity) in
    selection (ignores solvent).

SEE ALSO

    split_chains, split_states
    '''
    quiet = int(quiet)
    r = split('bm.', '(%s) and not solvent' % selection, prefix, _self=_self)
    if not quiet:
        print(' Found %d non-solvent molecules' % r)


def split_chains(selection='(all)', prefix=None, *, _self=cmd):
    '''
DESCRIPTION

    Create a single object for each chain in selection

SEE ALSO

    split_states
    '''
    count = 0
    models = _self.get_object_list(selection)
    for model in models:
        for chain in _self.get_chains('(%s) and model %s' % (selection, model)):
            count += 1
            if not prefix:
                name = '%s_%s' % (model, chain)
            else:
                name = '%s%04d' % (prefix, count)
            _self.create(name, '(%s) and model %s and chain %s' % (selection, model, chain))
        _self.disable(model)


@cmd.extend
def split_segis(selection='all', prefix=None, *, _self=cmd):
    '''
DESCRIPTION

    Create a single object for each segi in selection

SEE ALSO

    split_chains
    '''
    from . import querying
    count = 0
    for model in _self.get_object_list(selection):
        sele = f"({selection}) & model {model}"
        for segi in set(querying.iterate_to_list(sele, "segi", _self=_self)):
            count += 1
            name = f'{prefix}{count:04d}' if prefix else f'{model}_{segi}'
            _self.create(name, f'({sele}) & segi "{segi}"')
        _self.disable(model)


def rmsf2b(selection='all', linearscale=1.0, var='b', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Determine the root mean square fluctuation (RMSF) per atom for a
    multi-state object and assign b-factor

ARGUMENTS

    selection = string: atom selection {default: name CA}

    linearscale = float: if linearscale <= 0, then use real b-factor equation,
    else use b=(rmsf*linearscale) {default: 1.0}

SEE ALSO

    spheroid, rmsf_states.py from Robert Campbell
    '''
    _assert_package_import()
    from . import querying
    from numpy import sqrt, pi
    linearscale = float(linearscale)
    coords = querying.get_ensemble_coords(selection, _self=_self)
    n_states, n_atoms, _ = coords.shape
    if n_atoms == 0 or n_states < 2:
        raise CmdException('not enough atoms or states')
    u_sq = coords.var(0).sum(1)  # var over states, sum over x,y,z
    b_array = sqrt(u_sq) * linearscale if linearscale > 0.0 \
            else 8 * pi**2 * u_sq
    _self.alter(selection, var + ' = next(b_iter)', space={'b_iter': iter(b_array), 'next': next})
    if not int(quiet):
        print(' Average RMSF: %.2f' % (sqrt(u_sq).mean()))
    return b_array


def set_sequence(sequence, selection='all', start=1, *, _self=cmd):
    '''
DESCRIPTION

    Alters the residue names according to given sequence

ARGUMENTS

    sequence = string: amino acid sequence in one-letter code

    selection = string: atom selection {default: all}

    start = int: residue number to start from {default: 1}
    '''
    import re
    _assert_package_import()
    from . import three_letter
    sequence = re.sub(r'\s+', '', sequence)
    start = int(start)
    for i, aa in enumerate(sequence):
        _self.alter('(%s) and resi %d' % (selection, i + start),
                'resn=' + repr(three_letter.get(aa.upper(), 'UNK')))


def alphatoall(selection='polymer', properties='b', operator='byca', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Expand any given property of the CA atoms to all atoms in the residue

    Enhanced version of http://pymolwiki.org/index.php/AlphaToAll

ARGUMENTS

    selection = string: atom selection {default: polymer}

    properties = string: space separated list of atom properties {default: b}
    '''
    properties = '(' + ','.join(properties.split()) + ')'
    space = {'props': dict()}
    _self.iterate('%s (%s)' % (operator, selection), 'props[model,segi,chain,resi] = ' + properties,
            space=space)
    _self.alter(selection,
            properties + ' = props.get((model,segi,chain,resi), ' + properties + ')',
            space=space)
    if not int(quiet):
        print(' Modified %d residues' % (len(space['props'])))


def mse2met(selection='all', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Mutate selenomethionine to methionine
    '''
    quiet = int(quiet)
    x = _self.alter('(%s) and MSE/SE' % selection, 'name="SD";elem="S"')
    _self.flag('ignore', '(%s) and MSE/' % (selection), 'clear')
    _self.alter('(%s) and MSE/' % selection, 'resn="MET";type="ATOM"')
    if not quiet:
        print('Altered %d MSE residues to MET' % (x))
    _self.sort()


def polyala(selection='all', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Mutate any residue to Alanine (except Glycines)

SEE ALSO

    stub2ala
    '''
    quiet = int(quiet)
    _self.remove('polymer and (%s) and not name C+N+O+CA+CB+OXT' % (selection))
    _self.alter('polymer and (%s) and not resn GLY' % (selection), 'resn = "ALA"')
    _self.sort()


def stub2ala(selection='all', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Mutate stub residues to ALA

SEE ALSO

    polyala
    '''
    quiet = int(quiet)
    namesets = dict()
    lookslike = {
        # keys are sorted tuples of backbone atoms
        ('CA',): 'GLY',
        ('CA', 'CB'): 'ALA',
        ('CA', 'CB', 'CG1', 'CG2'): 'VAL',
        ('CA', 'CB', 'CD1', 'CD2', 'CE1', 'CE2', 'CG', 'CZ'): 'PHE',
    }
    _self.iterate('(%s) and polymer and (not hydro) and (not name C+N+O+OXT)' % (selection),
            'namesets.setdefault((model,segi,chain,resv,resn,resi), set()).add(name)',
            space={'namesets': namesets, 'set': set})
    for key in sorted(namesets):
        resn = key[-2]
        name_tuple = tuple(sorted(namesets[key]))
        key_str = '/%s/%s/%s/%s`%s' % (key[:3] + key[4:])
        if name_tuple == ('CA', 'CB', 'CG'):
            key_str_cg = key_str + '/CG'
            if not quiet:
                print('Removing ' + str(key_str_cg))
            _self.remove(key_str_cg)
            name_tuple = ('CA', 'CB')
        lookslike_resn = lookslike.get(name_tuple, resn)
        if lookslike_resn != resn:
            if not quiet:
                print('Altering %s to %s' % (key_str, lookslike_resn))
            _self.alter(key_str, 'resn = %s' % (repr(lookslike_resn)))
    _self.sort()


def remove_alt(selection='all', keep='first', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Remove alternative location atoms.

USAGE

    remove_alt [selection [, keep]]

ARGUMENTS

    selection = string: atom selection

    keep = string: AltLoc to keep, or 'first' to keep the first observed AltLoc {default: first}
    '''
    if keep == "first":
        return remove_alt_keep_first(selection, quiet=quiet, _self=_self)

    if len(keep) != 1:
        raise CmdException(
            f"keep must be 'first' or a single letter, got {keep!r}")

    _self.remove('(%s) and not alt +%s' % (selection, keep), quiet=int(quiet))
    _self.alter(selection, '(alt,q)=("",1.0)')
    _self.sort()


def remove_alt_keep_first(selection='*', *, quiet=1, _self=cmd):
    '''
    Remove alternative location atoms, keep the first observed.
    '''
    alts = {}
    expr = "(alt, q) = callback((model, segi, chain, resi, resn, name), alt)"

    def callback(namekey, alt):
        return ("#", 0.) if alts.setdefault(namekey, alt) != alt else ("", 1.)

    tmpsele = _self.get_unused_name("_sele")
    _self.select(tmpsele, selection)
    try:
        _self.alter(tmpsele, expr, space={"callback": callback})
        _self.remove(f"{tmpsele} & not alt ''", quiet=quiet)
    finally:
        _self.delete(tmpsele)


def _common_ss_alter(selection, ss_dict, ss_map, raw='', *, _self=cmd):
    '''
DESCRIPTION

    Shared code of 'dssp' and 'stride' functions.
    '''
    if raw != 'ss':
        _self.alter(selection, 'ss = ss_map.get(ss_dict.get((model,chain,resi)), "")',
                space={'ss_dict': ss_dict, 'ss_map': ss_map})
    if raw != '':
        _self.alter(selection, raw + ' = ss_dict.get((model,chain,resi), "")',
                space={'ss_dict': ss_dict})
    _self.cartoon('auto', selection)
    _self.rebuild(selection, 'cartoon')


def dssp(selection='(all)', exe='', raw='', state=-1, quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Secondary structure assignment with DSSP.
    http://swift.cmbi.ru.nl/gv/dssp/

ARGUMENTS

    selection = string: atom selection {default: all}

    exe = string: name of dssp executable {default: dsspcmbi}

    raw = string: atom property to load raw dssp class into {default: ''}

EXAMPLE

    dssp all, /sw/bin/dsspcmbi, raw=text_type
    color gray
    color red, text_type H
    color orange, text_type G
    color yellow, text_type E
    color wheat, text_type B
    color forest, text_type T
    color green, text_type S
    set cartoon_discrete_colors, 1

SEE ALSO

    dss, stride
    '''
    import subprocess, re
    import tempfile, os

    state, quiet = int(state), int(quiet)

    if exe == '':
        _assert_package_import()
        from . import which
        exe = which('dsspcmbi', 'dssp', 'dssp-2', 'mkdssp')

    args = [exe]

    try:
        version_stdout = subprocess.check_output([exe, "--version"])
        version = int(re.findall(br"version (\d+)", version_stdout)[0])
    except Exception as ex:
        print(f" dssp-Warning: {ex}")
        version = 0

    if version >= 4:
        args += ["--output-format", "dssp"]

    ss_map = {
        'B': 'S',  # residue in isolated beta-bridge
        'E': 'S',  # extended strand, participates in beta ladder
        'T': 'L',  # hydrogen bonded turn
        'G': 'H',  # 3-helix (3/10 helix)
        'H': 'H',  # alpha helix
        'I': 'H',  # 5 helix (pi helix)
        'S': 'L',  # bend
        ' ': 'L',  # loop or irregular
    }
    tmpfilepdb = tempfile.mktemp('.pdb')
    ss_dict = dict()
    for model in _self.get_object_list(selection):
        cmd.multisave(tmpfilepdb,
                '%s and (%s)' % (model, selection), state, _self=_self)
        try:
            process = subprocess.run(args + [tmpfilepdb],
                    capture_output=True,
                    universal_newlines=True)
        except OSError as ex:
            raise CmdException('Cannot execute exe=' + exe) from ex
        if process.returncode != 0:
            raise CmdException('dssp failed: ' + process.stderr.strip())
        line_it = iter(process.stdout.splitlines())
        for line in line_it:
            if line.startswith('  #  RESIDUE'):
                break
        for line in line_it:
            resi = line[5:11].strip()
            chain = line[11].strip()
            ss = line[16]
            ss_dict[model, chain, resi] = ss
    os.remove(tmpfilepdb)
    _common_ss_alter(selection, ss_dict, ss_map, raw, _self=_self)


def stride(selection='(all)', exe='stride', raw='', state=-1, quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Secondary structure assignment with STRIDE.
    http://webclu.bio.wzw.tum.de/stride/

SEE ALSO

    dss, dssp
    '''
    from subprocess import Popen, PIPE
    import tempfile, os

    state, quiet = int(state), int(quiet)

    ss_map = {
        'C': 'L',
        'B': 'S',
        'b': 'S',
        'E': 'S',
        'T': 'L',
        'G': 'H',
        'H': 'H',
    }
    tmpfilepdb = tempfile.mktemp('.pdb')
    ss_dict = dict()
    for model in _self.get_object_list(selection):
        _self.save(tmpfilepdb, '%s and (%s)' % (model, selection), state)
        try:
            process = Popen([exe, tmpfilepdb], stdout=PIPE,
                    universal_newlines=True)
        except OSError as ex:
            raise CmdException('Cannot execute exe=' + exe) from ex
        for line in process.stdout:
            if not line.startswith('ASG'):
                continue
            chain = line[9].strip('-')
            resi = line[11:16].strip()
            ss = line[24]
            ss_dict[model, chain, resi] = ss
    os.remove(tmpfilepdb)
    _common_ss_alter(selection, ss_dict, ss_map, raw, _self=_self)


def dss_promotif(selection='all', exe='', raw='', state=-1, quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Secondary structure assignment with PROMOTIF.
    http://www.rubic.rdg.ac.uk/~gail/#Software

SEE ALSO

    dss, dssp, stride
    '''
    from subprocess import Popen, PIPE
    import tempfile, os, shutil

    state, quiet = int(state), int(quiet)

    ss_map = {
        'B': 'S',
        'E': 'S',
        'H': 'H',
        'G': 'H',
    }

    exe = cmd.exp_path(exe)
    if not exe:
        _assert_package_import()
        from . import which
        motifdir = os.environ.get('motifdir')
        exe = which('p_sstruc3', 'p_sstruc2', 'promotif.scr',
                path=[motifdir] if motifdir else None)

    tmpdir = tempfile.mkdtemp()
    tmpfilepdb = os.path.join(tmpdir, 'xxxx.pdb')
    tmpfilesst = os.path.join(tmpdir, 'xxxx.sst')
    ss_dict = dict()

    try:
        for model in _self.get_object_list(selection):
            _self.save(tmpfilepdb, 'model %s and (%s)' % (model, selection), state)

            process = Popen([exe, tmpfilepdb], cwd=tmpdir, stdin=PIPE)
            process.communicate(tmpfilepdb + os.linesep)

            with open(tmpfilesst) as handle:
                for line in handle:
                    if line.startswith(' num  seq.no'):
                        break
                for line in handle:
                    if not line.strip():
                        break
                    chain = line[6].strip('-')
                    resi = line[7:12].strip()
                    ss = line[23]
                    ss_dict[model, chain, resi] = ss

            os.remove(tmpfilesst)
    except OSError as ex:
        raise CmdException('Cannot execute exe=' + exe) from ex
    finally:
        shutil.rmtree(tmpdir)
    _common_ss_alter(selection, ss_dict, ss_map, raw, _self=_self)


def sst(selection='(all)', raw='', state=-1, quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Secondary structure assignment with SST.
    https://lcb.infotech.monash.edu/sst/sst_submission_form.html

SEE ALSO

    dss, dssp, stride
    '''
    import ssl
    import urllib.request as urllib2

    state, quiet = int(state), int(quiet)

    ss_map = {
        'C': 'L',
        'E': 'S',
        'G': 'H',
        'H': 'H',
        'I': 'H',
        'g': 'H',
        'h': 'H',
        'i': 'H',
        '3': 'L',
        '4': 'L',
        '5': 'L',
        'T': 'L',
        '-': 'L',
        '|': 'L',
        ':': 'H',
    }
    ss_dict = {}
    boundary = '192.168.1.80.500.9981.1375391031.267.10'

    for model in _self.get_object_list(selection):
        pdbstr = _self.get_pdbstr('%s & guide & (%s)' % (model, selection), state)

        body = '\r\n'.join([
            '--' + boundary,
            'Content-Disposition: form-data; name="sstverstr"',
            'Content-Type: text/plain',
            '',
            'v1.6',
            '--' + boundary,
            'Content-Disposition: file; name="pdb_file"; filename="abc.pdb"',
            'Content-Type: text/plain',
            '',
            pdbstr,
            '--' + boundary + '--',
            '',
        ])

        body = body.encode('ascii', 'ignore')

        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE

        try:
            request = urllib2.Request(
                data=body,
                url='https://lcb.infotech.monash.edu/sst/sst_formaction.php')
            request.add_header('User-agent', 'PyMOL ' + cmd.get_version()[0] + ' ' +
                    sys.platform)
            request.add_header('Content-type', 'multipart/form-data; boundary=%s' % boundary)
            request.add_header('Content-length', len(body))
            lines = urllib2.urlopen(request, context=ctx).readlines()
        except urllib2.URLError as ex:
            raise CmdException('URL request failed') from ex

        # Example output
        """
....................RESIDUE-LEVEL ASSIGNMENT DETAILS......................
.
! Chain Residue     SSType
- A     M (MET1)    C
- A     G (GLY76)   C
.
..........................................................................
...................................LEGEND.................................
        """

        lines = (line.decode('ascii', 'ignore') for line in lines)
        lines = iter(lines)

        for line in lines:
            if line.startswith('....................RESIDUE-LEVEL'):
                break
        else:
            if not quiet:
                print(' Warning: SST assignment failed')
            return

        next(lines)

        for line in lines:
            if 'LEGEND........' in line:
                break
            if not line.startswith("- "):
                continue
            chain = line[2:6].rstrip()
            # resn = line[11:14].strip()
            resi = line[14:19].rstrip(") ")
            ss = line[20]
            ss_dict[model, chain, resi] = ss

    _common_ss_alter(selection, ss_dict, ss_map, raw, _self=_self)


def set_phipsi(selection, phi=None, psi=None, state=1, quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Set phi/psi angles for all residues in selection.

SEE ALSO

    phi_psi, cmd.get_phipsi, set_dihedral, DynoPlot
    '''
    for idx in _self.index('byca (' + selection + ')'):
        x = _self.index('((%s`%d) extend 2 and name C+N+CA)' % idx)
        if len(x) != 5 or x[2] != idx:
            print(' Warning: set_phipsi: missing atoms (%s`%d)' % idx)
            continue
        if phi is not None:
            _self.set_dihedral(x[0], x[1], x[2], x[3], phi, state, quiet)
        if psi is not None:
            _self.set_dihedral(x[1], x[2], x[3], x[4], psi, state, quiet)


def _get_chem_comp_bonds():
    import os
    import pandas as pd
    from biotite.structure.io.pdbx import CIFFile

    file = CIFFile.read(os.path.expandvars("$PYMOL_PATH/data/chem_comp_bond-top100.cif"))
    table = file["chem_comp_bond_top100"]["chem_comp_bond"]
    df = pd.DataFrame({k: v.as_array() for (k, v) in table.items()})
    return df


@functools.cache
def _get_chem_comp_bonds_to_hydro():
    df = _get_chem_comp_bonds()
    m = df["atom_id_2"].str.startswith("H")
    return df[m]


@functools.cache
def _get_hydrogen_neighbors(resn: str, name: str) -> list[str]:
    df = _get_chem_comp_bonds_to_hydro()
    m = (df["comp_id"] == resn) & (df["atom_id_1"] == name)
    return df[m]["atom_id_2"].tolist()


@cmd.extend
def rename_hydrogens(selection: str = "polymer", *, _self=cmd):
    '''
DESCRIPTION

    Rename hydrogens to dictionary names from the chemical components dictionary
    '''
    from . import querying

    sele_h = _self.get_unused_name("_tmp_h")
    sele_p = _self.get_unused_name("_tmp_p")
    sele_p_next = _self.get_unused_name("_tmp_p_next")
    _self.select(sele_h, f"({selection}) & hydro")
    _self.select(sele_p, f"bound_to {sele_h}")
    try:
        while _self.pop(sele_p_next, sele_p):
            resn, name = querying.iterate_to_list(sele_p_next, "resn, name", _self=_self)[0]
            names_h = _get_hydrogen_neighbors(resn, name)
            _self.alter(
                f"{sele_h} & bound_to {sele_p_next}",
                "name = next(names_h_iter, name)",
                space={"next": next, "names_h_iter": iter(names_h)},
                _self=_self,
            )
    finally:
        _self.delete(sele_h)
        _self.delete(sele_p)
        _self.delete(sele_p_next)


def update_identifiers(target, source, identifiers='segi chain resi',
        match='align', quiet=1, *, _self=cmd):
    '''
DESCRIPTION

    Transfers segi, chain, and resi identifiers from one selection to another.
    This works by mapping old to new identifiers and alters also not aligned
    atoms (works if any other atom from the same residue got aligned).
    '''
    from .fitting import MatchMaker

    with MatchMaker(target, source, match, _self=_self) as mm:
        key = '(' + ','.join(identifiers.split()) + ',)'
        tkeys, skeys = [], []
        _self.iterate(mm.mobile, 'tkeys.append(%s)' % (key), space=locals())
        _self.iterate(mm.target, 'skeys.append(%s)' % (key), space=locals())
        t2s = dict(zip(tkeys, skeys))
        _self.alter(target, '%s = t2s.get(%s, %s)' % (key, key, key), space=locals())


cAtomInfoTetrahedral = 4

_TITRATABLE_PKA_FORMAL_CHARGE = {
    # (resn, name[, geom]): (pKa, charge below, charge above)

    ('ARG', 'NE'):  (12.48, 0, 0),
    ('ARG', 'NH1'): (12.48, 1, 0),
    ('ARG', 'NH2'): (12.48, 0, 0),

    ('LYS', 'NZ'):  (10.53, 1, 0),

    ('TYR', 'OH'):  (10.07, 0, -1),
    ('CYS', 'SG'):   (8.18, 0, -1),

    ('HIE', 'ND1'):  (6.00, 1, 0),
    ('HIP', 'ND1'):  (6.00, 1, 0),
    ('HIS', 'ND1'):  (6.00, 1, 0),

    ('HIE', 'NE2'):  (6.00, 0, 0),
    ('HIP', 'NE2'):  (6.00, 0, 0),
    ('HIS', 'NE2'):  (6.00, 0, 0),

    ('GLU', 'OE1'):  (4.25, 0, 0),
    ('GLU', 'OE2'):  (4.25, 0, -1),

    ('ASP', 'OD1'):  (3.65, 0, 0),
    ('ASP', 'OD2'):  (3.65, 0, -1),

    (None,  'OXT'):  (2.00, 0, -1),
    (None,  'N', cAtomInfoTetrahedral): (10.00, 1, 0),
}


def _get_formal_charge(resn: str, name: str, pH: float, geom,
                       fc_fallback: float) -> Tuple[float, float]:
    for key in [
        (resn, name),
        (None, name),
        (None, name, geom),
    ]:
        value = _TITRATABLE_PKA_FORMAL_CHARGE.get(key)
        if value is not None:
            break
    else:
        return fc_fallback, 0.0

    pka, fc_below, fc_above = value
    formal_charge = fc_below if pH < pka else fc_above
    sign = fc_below + fc_above
    partial_charge = sign / (10**((pH - pka) * sign) + 1.0)
    return formal_charge, partial_charge


@cmd.extendaa(cmd.auto_arg[0]["h_add"])
def protonate_fc(
    selection: str = "all",
    pH: float = 7.4,
    *,
    partial: bool = True,
    state=-1,
    quiet=1,
    _self=cmd,
):
    """
DESCRIPTION

    pH dependent protonation of proteins, based on pKa table.

    Assign formal_charge atom property.

ARGUMENTS

    selection = str: atom selection

    pH = float: pH {default: 7.4}

    partial = 0/1: Whether to also assign partial charge (basically the
                   signed probability of protonation) {default: 1}

    state = int: object state {default: current}
    """
    pc_var = "partial_charge" if int(partial) else "_"

    _self.remove(f"hydro & bound_to ({selection})")

    _self.alter(
        selection,
        f"(formal_charge, {pc_var}) = _get_formal_charge(resn, name, {float(pH)}, geom, formal_charge)",
        space={"_get_formal_charge": _get_formal_charge},
        quiet=quiet,
    )

    _self.h_add(selection, state=state, quiet=quiet)


@cmd.extend
def h_add_openmm(selection='enabled', state=-1, ff='amber14-all.xml',
        quiet=1, name='', _self=cmd):
    '''
DESCRIPTION

    Add hydrogens with OpenMM

ARGUMENTS

    selection = str: atom selection {default: enabled}

    state = int: object state {default: -1}

    ff = str: space-separated force field XML file(s) {default: amber14-all.xml}

    quiet = 0/1: print energy {default: 1}

    name = str: create new object with this name, or empty to add hydrogens
        to the object of the selection {default: }

SEE ALSO

    h_add
    '''
    import openmm as mm
    from openmm import app, unit
    import io
    import numpy

    def make_pos_key(pos: unit.quantity.Quantity) -> tuple[float, ...]:
        return tuple(round(float(x), 4) for x in pos.value_in_unit(unit.nanometer))

    state = int(state)
    quiet = int(quiet)

    sele = _self.get_unused_name('_sele')
    natoms = _self.select(sele, selection, 0)

    try:
        if natoms == 0:
            raise CmdException('empty selection')

        # Get structure as PDB
        pdbstr = _self.get_str('pdb', sele, state)
        pdb = app.PDBFile(io.StringIO(pdbstr))

        for atom in pdb.topology.atoms():
            if atom.formalCharge:
                raise UserWarning(atom)

        # Force field
        forcefield = app.ForceField(*ff.split())

        # Build modeller
        modeller = app.Modeller(pdb.topology, pdb.positions)

        # Add missing hydrogens, remember which atoms are new
        coords_hash = set(map(make_pos_key, modeller.positions))
        modeller.addHydrogens(forcefield)
        all_atoms = list(modeller.topology.atoms())
        h_atoms = []
        h_coords = []
        for i, pos in enumerate(modeller.positions):
            if make_pos_key(pos) not in coords_hash:
                h_atoms.append(all_atoms[i])
                h_coords.append(pos.value_in_unit(unit.angstrom))
        h_coords = numpy.array(h_coords)

        # Build system and get state (for potential energy)
        system = forcefield.createSystem(modeller.topology)
        context = mm.Context(system, mm.VerletIntegrator(1.0 * unit.femtoseconds))
        context.setPositions(modeller.positions)
        openmm_state = context.getState(getPositions=True, getEnergy=not quiet)

        if not quiet:
            e = openmm_state.getPotentialEnergy().value_in_unit(
                unit.kilojoules_per_mole)
            print(' Energy: %8.2f kJ/mol' % e)

        # Add hydrogen atoms to PyMOL
        def atom_sele(obj, atom):
            res = atom.residue
            sele_str = "%s and name '%s' and resi %s" % (obj, atom.name, res.id)
            chain = res.chain.id.strip()
            if chain:
                sele_str += " and chain '%s'" % chain
            return sele_str

        if name:
            _self.create(name, sele, state, 1)
            chain2obj = {atom.residue.chain.id: name for atom in h_atoms}
        else:
            chain2obj = {}
            for atom in h_atoms:
                cid = atom.residue.chain.id
                if cid not in chain2obj:
                    sele_str = '(%s)' % selection
                    if cid.strip():
                        sele_str += " and chain '%s'" % cid.strip()
                    objs = _self.get_object_list(sele_str)
                    if not objs:
                        raise CmdException('no object found for chain ' + repr(cid))
                    chain2obj[cid] = objs[0]

        # Bonds from new hydrogens to their bonded (existing) atoms
        h_atom_set = set(h_atoms)
        h_bonds = {atom: [] for atom in h_atoms}
        for bond in modeller.topology.bonds():
            if bond.atom1 in h_atom_set:
                h_bonds[bond.atom1].append(bond.atom2)
            if bond.atom2 in h_atom_set:
                h_bonds[bond.atom2].append(bond.atom1)

        segi = _self.get_model(sele).atom[0].segi
        for atom, pos in zip(h_atoms, h_coords):
            res = atom.residue
            obj = chain2obj[res.chain.id]
            _self.pseudoatom(
                obj,
                pos=[float(x) for x in pos],
                name=atom.name,
                resn=res.name,
                resi=str(res.id),
                chain=res.chain.id,
                segi=segi,
                elem=atom.element.symbol if atom.element else 'H',
                hetatm=0,
                q=1.0,
                quiet=1,
            )
            hsele = atom_sele(obj, atom)
            for partner in h_bonds[atom]:
                _self.bond(hsele, atom_sele(obj, partner))

    finally:
        _self.delete(sele)


if 'split_chains' not in cmd.keyword:
    cmd.extend('split_chains', split_chains)
cmd.extend('split_molecules', split_molecules)
cmd.extend('rmsf2b', rmsf2b)
cmd.extend('set_sequence', set_sequence)
if 'alphatoall' not in cmd.keyword:
    cmd.extend('alphatoall', alphatoall)
if 'mse2met' not in cmd.keyword:
    cmd.extend('mse2met', mse2met)
cmd.extend('polyala', polyala)
cmd.extend('stub2ala', stub2ala)
cmd.extend('remove_alt', remove_alt)
cmd.extend('dssp', dssp)
cmd.extend('stride', stride)
cmd.extend('dss_promotif', dss_promotif)
cmd.extend('sst', sst)
cmd.extend('set_phipsi', set_phipsi)
cmd.extend('update_identifiers', update_identifiers)

# tab-completion of arguments
cmd.auto_arg[0].update({
    'split_chains': _auto_arg0_zoom,
    'split_molecules': _auto_arg0_zoom,
    'split_segis': _auto_arg0_zoom,
    'rmsf2b': _auto_arg0_zoom,
    'mse2met': _auto_arg0_zoom,
    'polyala': _auto_arg0_zoom,
    'stub2ala': _auto_arg0_zoom,
    'remove_alt': _auto_arg0_zoom,
    'dssp': _auto_arg0_zoom,
    'stride': _auto_arg0_zoom,
    'dss_promotif': _auto_arg0_zoom,
    'sst': _auto_arg0_zoom,
    'set_phipsi': _auto_arg0_zoom,
})
cmd.auto_arg[1].update({
    'set_sequence': _auto_arg0_zoom,
})

# vi: expandtab:smarttab
