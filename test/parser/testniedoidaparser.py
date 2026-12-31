# Copyright (c) 2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Tests specific to the niedoida parser."""

import io
from pathlib import Path

from cclib.io import ccopen, ccread
from cclib.parser.niedoidaparser import Niedoida
from cclib.parser.utils import convertor

import numpy
import pytest


DATADIR = Path(__file__).resolve().parents[2] / "data" / "Niedoida" / "basicNiedoida18.10"
DATADIR_26_12 = DATADIR.with_name("basicNiedoida26.12")


def _parser():
    return Niedoida(io.StringIO("dummyfile"))


def _lines(text):
    return iter(io.StringIO(text))


def test_normalisesym() -> None:
    sym = _parser().normalisesym
    assert [sym(x) for x in ["ag", "b1u", "a'", "e''", "?"]] == ["Ag", "B1u", "A'", "E''", "?"]


def test_read_vector_labels_with_spaces() -> None:
    """Labels are cut out by column, so '1 - ag' stays one label."""
    text = (
        "        1 - bu        2 - ag        3 - ag\n"
        "  -10.01621720  -10.01616926  -10.00402229\n"
        "        4 - bu\n"
        "  -10.00402141\n"
    )
    labels, values = _parser()._read_vector(_lines(text), "4, 3")
    assert labels == ["1 - bu", "2 - ag", "3 - ag", "4 - bu"]
    assert values == pytest.approx([-10.01621720, -10.01616926, -10.00402229, -10.00402141])


def test_read_matrix_blocks() -> None:
    """A matrix printed in two blocks of columns, with text row labels."""
    text = (
        "                       x             y\n"
        "         C   -2.67027931    0.45951139\n"
        "         H    2.67027931   -0.45951139\n"
        "\n"
        "                       z\n"
        "         C    0.00000000\n"
        "         H    0.10000000\n"
        "\n"
    )
    rows, cols, values = _parser()._read_matrix(_lines(text), "2x3, 2")
    assert rows == ["C", "H"]
    assert cols == ["x", "y", "z"]
    assert values == [[-2.67027931, 0.45951139, 0.0], [2.67027931, -0.45951139, 0.1]]


def test_read_empty_matrix() -> None:
    """An empty matrix has no body (e.g. external charges when there are none)."""
    assert _parser()._read_matrix(_lines("next: 1\n"), "0x4, 1") == ([], [], [])


def test_ccopen_detects_niedoida() -> None:
    assert isinstance(ccopen(str(DATADIR / "dvb_sp.log")), Niedoida)


def test_geometry_optimization() -> None:
    data = ccread(str(DATADIR / "water_hf_gopt.log"))
    nsteps = 6
    assert data.atomcoords.shape == (nsteps, 3, 3)
    assert data.grads.shape == (nsteps, 3, 3)
    assert data.geovalues.shape == (nsteps, 1)
    assert len(data.scfenergies) == nsteps
    assert data.optstatus[0] == data.OPT_NEW
    assert data.optstatus[-1] == data.OPT_DONE
    assert data.optdone
    # HF/STO-3G water
    assert convertor(data.scfenergies[-1], "eV", "hartree") == pytest.approx(-74.9659, abs=1e-4)
    o, h1, _ = data.atomcoords[-1]
    assert numpy.linalg.norm(h1 - o) == pytest.approx(0.989, abs=1e-3)
    # the final single point at the optimised geometry is not counted again,
    # but its orbitals are parsed
    assert data.homos.tolist() == [4]
    assert len(data.moenergies[0]) == 7


def test_geometry_optimization_convergence() -> None:
    """One SCF per step (not per line-search trial point) and the target of geovalues."""
    data = ccread(str(DATADIR / "water_hf_gopt.log"))
    nsteps = 6
    # 11 energy and gradient evaluations, of which 6 are steps
    assert len(data.scfvalues) == nsteps
    assert [len(values) for values in data.scfvalues] == [8, 6, 7, 6, 6, 6]
    assert data.scftargets.shape == (nsteps, 3)
    assert numpy.all(data.scfvalues[-1][-1] <= data.scftargets[-1])
    assert data.geotargets.tolist() == [1e-3]
    assert data.geovalues[-1][0] <= data.geotargets[0]


def test_geometry_optimization_default_target(tmp_path) -> None:
    """Logs that do not print the target get the threshold niedoida always used."""
    text = (DATADIR / "water_hf_gopt.log").read_text()
    assert "target_gradient_norm:" in text
    log = tmp_path / "old.log"
    log.write_text(
        "".join(line for line in text.splitlines(True) if not line.startswith("target_gradient_norm:"))
    )
    assert ccread(str(log)).geotargets.tolist() == [1e-3]


@pytest.mark.parametrize(
    "status, converged",
    [
        # TAO, before niedoida commit d1c4986
        ("absolute tolerance criterium satisfied", True),
        # DL-FIND
        ("converged", True),
        ("not converged: maximum number of steps reached", False),
    ],
)
def test_geometry_optimization_status(tmp_path, status, converged) -> None:
    """optdone follows the status printed by the optimiser."""
    text = (DATADIR / "water_hf_gopt.log").read_text()
    old = "status: absolute tolerance criterium satisfied\n"
    assert text.count(old) == 1
    log = tmp_path / "status.log"
    log.write_text(text.replace(old, f"status: {status}\n"))
    data = ccread(str(log), optdone_as_list=True)
    nsteps = 6
    assert len(data.optstatus) == nsteps
    if converged:
        assert data.optstatus[-1] == data.OPT_DONE
        assert data.optdone == [nsteps - 1]
    else:
        assert data.optstatus[-1] == data.OPT_UNCONVERGED
        assert data.optdone == []
    assert ccread(str(log)).optdone is converged


def test_energy_unit_ev() -> None:
    """total_energy is printed in eV when the input asks for it."""
    in_ev = ccread(str(DATADIR / "water_hf_ev.log"))
    in_hartree = ccread(str(DATADIR / "water_mp2.log"))
    assert in_ev.scfenergies[0] == pytest.approx(in_hartree.scfenergies[0], abs=1e-3)


def test_double_hybrid() -> None:
    """The double-hybrid total energy goes to mpenergies, as niedoida's tests expect."""
    data = ccread(str(DATADIR / "water_b2plyp.log"))
    assert data.metadata["methods"] == ["DFT"]
    assert data.metadata["functional"] == "B2PLYP"
    total = convertor(data.mpenergies[0][0], "eV", "hartree")
    assert total == pytest.approx(-75.21190050, abs=1e-7)
    assert total < convertor(data.scfenergies[0], "eV", "hartree")


def test_abnormal_termination() -> None:
    data = ccread(str(DATADIR / "water_bad_input.log"))
    assert data.metadata["success"] is False


def test_dipole_moment() -> None:
    """The dipole is taken in the standard frame, about the nuclear charge centre."""
    data = ccread(str(DATADIR / "dvb_sp.log"))
    reference, dipole = data.moments
    assert reference.tolist() == [0.0, 0.0, 0.0]
    # centrosymmetric
    assert numpy.abs(dipole).max() < 1e-3
    # the origin of atomcoords is the centre of nuclear charge
    centre = (data.atomnos[:, None] * data.atomcoords[-1]).sum(axis=0)
    assert numpy.abs(centre).max() < 1e-4


def test_dipole_moment_away_from_standard_frame() -> None:
    """The transformation of the input to the standard frame turns nothing.

    The coordinates, like the dipole, are already in the standard frame.
    """
    data = ccread(str(DATADIR_26_12 / "h3o_hf.log"))
    reference, dipole = data.moments
    assert reference.tolist() == [0.0, 0.0, 0.0]
    printed = [-0.03804537, -0.05503204, -0.68491882]
    assert dipole == pytest.approx(convertor(numpy.array(printed), "ebohr", "Debye"), abs=1e-6)


def test_dipole_moment_input_coords() -> None:
    """With use_input_coords the dipole is turned to the frame of atomcoords.

    The molecule is an ion, so the dipole also depends on its origin.
    """
    data = ccread(str(DATADIR_26_12 / "h3o_hf_input_coords.log"))
    reference, dipole = data.moments

    # the origin is the centre of nuclear charge, here not that of atomcoords
    centre = data.atomnos @ data.atomcoords[-1] / data.atomnos.sum()
    assert reference == pytest.approx(centre, abs=1e-6)
    assert numpy.abs(reference).max() > 0.1

    # the log also has the dipole about the origin of the input
    in_input_frame = convertor(numpy.array([2.53314013, -0.82113755, 0.27461447]), "ebohr", "Debye")
    about_input_origin = dipole + data.charge * convertor(
        convertor(reference, "Angstrom", "bohr"), "ebohr", "Debye"
    )
    assert about_input_origin == pytest.approx(in_input_frame, abs=1e-6)

    # relative to the atoms, it is that of the calculation in the standard frame
    standard = ccread(str(DATADIR_26_12 / "h3o_hf.log"))
    assert (data.atomcoords[-1] - reference) @ dipole == pytest.approx(
        standard.atomcoords[-1] @ standard.moments[1], abs=1e-5
    )


def test_dipole_moment_optimization() -> None:
    """The dipole after an optimization is in the frame of the last step.

    The standard frame turns on the way: the molecule starts in Cs, with its
    long axis along y, and ends in C3v, with that axis along z.
    """
    data = ccread(str(DATADIR_26_12 / "h3o_hf_gopt.log"))
    reference, dipole = data.moments
    assert reference.tolist() == [0.0, 0.0, 0.0]
    printed = [0.0, 0.0, 0.63168587]
    assert dipole == pytest.approx(convertor(numpy.array(printed), "ebohr", "Debye"), abs=1e-6)

    # the origin is the centre of nuclear charge
    centre = data.atomnos @ data.atomcoords[-1] / data.atomnos.sum()
    assert numpy.abs(centre).max() < 1e-6

    # the dipole is along the threefold axis of the last step, not of the first
    along_dipole = data.atomcoords[:, 1:] @ dipole
    assert numpy.ptp(along_dipole[-1]) < 1e-6
    assert numpy.ptp(along_dipole[0]) > 1.0


def test_dipole_moment_optimization_input_coords() -> None:
    """With use_input_coords, too, the dipole is in the frame of the last step."""
    data = ccread(str(DATADIR_26_12 / "h3o_hf_gopt_input_coords.log"))
    reference, dipole = data.moments

    # the origin is the centre of nuclear charge of the last step
    centre = data.atomnos @ data.atomcoords[-1] / data.atomnos.sum()
    assert reference == pytest.approx(centre, abs=1e-6)
    assert numpy.abs(reference).max() > 0.1

    # the log also has the dipole about the origin of the input
    in_input_frame = convertor(numpy.array([2.53212964, -0.84517974, 0.31605069]), "ebohr", "Debye")
    about_input_origin = dipole + data.charge * convertor(
        convertor(reference, "Angstrom", "bohr"), "ebohr", "Debye"
    )
    assert about_input_origin == pytest.approx(in_input_frame, abs=1e-6)

    # relative to the atoms, it is that of the optimization in the standard
    # frame, up to the convergence of the two geometries
    standard = ccread(str(DATADIR_26_12 / "h3o_hf_gopt.log"))
    assert (data.atomcoords[-1] - reference) @ dipole == pytest.approx(
        standard.atomcoords[-1] @ standard.moments[1], abs=1e-3
    )


# The excited states of an unrestricted TDHF job (NH2, UHF/6-31G), cut down
# to two states, with the de-excitation amplitudes of another job added.
UNRESTRICTED_TD = """\
begin niedoida
begin job info
multiplicity: 2
end job info
begin excited states
begin unrestricted tdhf
begin rpa davidson diagonalization
iteration: 0
eigenvalues: 2, 5
             1             2
    0.09679483    0.29868700
end rpa davidson diagonalization
end unrestricted tdhf
energies: 2, 5
             1             2
    0.07643151    0.28413268
energies (eV): 2, 5
             1             2
    2.07980721    7.73164369
deexcitation weights: 2, 5
             1             2
    0.00067111    0.00041527
ground state S^2:     0.75683474
S^2: 2, 5
             1             2
    0.75826139    0.75968847
state: 1
energy (eV):     2.07980721
symmetry: A1
beta coefficients: 2, 5
          4->5         4->10
    0.98890015    0.14751083
state: 2
energy (eV):     7.73164369
symmetry: B1
alpha coefficients: 1, 5
          4->7
    0.08359416
beta coefficients: 2, 5
          3->5         3->10
   -0.98864665   -0.12403026
alpha deexcitation coefficients: 1, 5
          4<-7
   -0.05591877
ground state -> excited states transition dipole moments: 2x3, 4
                 1             2             3
   1    0.31373364   -0.00000000   -0.00000000
   2   -0.00000000    0.00000000   -0.00000000

oscillator_strength: 2, 5
             1             2
    0.00501537    0.00000000
end excited states
termination: normal
end niedoida
"""


@pytest.mark.parametrize(
    "keys, detected, used",
    [
        # the symmetry of the molecule
        ("finite_group: C2h\n", "c2h", "c2h"),
        # a lower symmetry requested with the input's symmetry_group
        ("detected_group: C2h\nfinite_group: Cs\n", "c2h", "cs"),
        # a linear molecule: the orbitals are labelled in a finite subgroup
        ("group: D*h\nrank: inf\nfinite_group: D4h\n", "d*h", "d4h"),
        # an atom lowered to D*h
        ("detected_group: Kh\ngroup: D*h\nrank: inf\nfinite_group: D4h\n", "kh", "d4h"),
    ],
)
def test_symmetry_groups(tmp_path, keys, detected, used) -> None:
    """The group of the molecule is detected, the finite group is used."""
    text = (DATADIR / "dvb_sp.log").read_text()
    old = "finite_group: C2h\n"
    assert text.count(old) == 1
    log = tmp_path / "symmetry.log"
    log.write_text(text.replace(old, keys))
    data = ccread(str(log))
    assert data.metadata["symmetry_detected"] == detected
    assert data.metadata["symmetry_used"] == used


def test_symmetry_groups_optimization(tmp_path) -> None:
    """Each geometry has a symmetry section; the last one counts.

    Optimised in a lower symmetry, the molecule may start with a higher one,
    which only the first section gives as detected_group.
    """
    text = (DATADIR / "water_hf_gopt.log").read_text()
    old = "finite_group: C2v\n"
    assert text.count(old) > 1
    log = tmp_path / "symmetry.log"
    log.write_text(text.replace(old, "detected_group: D3h\n" + old, 1))
    data = ccread(str(log))
    assert data.metadata["symmetry_detected"] == "c2v"
    assert data.metadata["symmetry_used"] == "c2v"


def test_unrestricted_excited_states() -> None:
    data = Niedoida(io.StringIO(UNRESTRICTED_TD)).parse()
    assert data.metadata["excited_states_method"] == "RPA"
    assert data.etenergies == pytest.approx(
        convertor(numpy.array([0.07643151, 0.28413268]), "hartree", "wavenumber")
    )
    assert data.etoscs.tolist() == [0.00501537, 0.0]
    assert data.etdips[0].tolist() == [0.31373364, 0.0, 0.0]
    # the alpha (0) and beta (1) amplitudes of each state, without the
    # de-excitation ones
    assert data.etsecs == [
        [[(3, 1), (4, 1), 0.98890015], [(3, 1), (9, 1), 0.14751083]],
        [
            [(3, 0), (6, 0), 0.08359416],
            [(2, 1), (4, 1), -0.98864665],
            [(2, 1), (9, 1), -0.12403026],
        ],
    ]
    # spin labelled with sqrt(1 + 4<S^2>), as Gaussian does
    assert data.etsyms == ["2.008-A1", "2.010-B1"]


def test_unrestricted_excited_states_without_s2() -> None:
    """Without <S^2>, the states get the multiplicity of the reference."""
    s2 = "S^2: 2, 5\n             1             2\n    0.75826139    0.75968847\n"
    assert s2 in UNRESTRICTED_TD
    data = Niedoida(io.StringIO(UNRESTRICTED_TD.replace(s2, ""))).parse()
    assert data.etsyms == ["Doublet-A1", "Doublet-B1"]


# The singlet states of a dressed TDA job (butadiene, B3LYP/6-31G), cut down
# to two states, their largest amplitudes and the last dressing iteration.
# Dressing moves the Ag state below the Bu one.
DRESSED_TD = """\
begin niedoida
begin job info
multiplicity: 1
end job info
begin singlet states
begin restricted tdks tda
end restricted tdks tda
energies: 2, 5
             1             2
    0.24665231    0.26494009
energies (eV): 2, 5
             1             2
    6.71175095    7.20938654
state: 1
energy (eV):     6.71175095
symmetry: Bu
coefficients: 2, 5
        14->17        15->16
   -0.16834126    0.95943898
state: 2
energy (eV):     7.20938654
symmetry: Ag
coefficients: 2, 5
        14->16        15->17
    0.72074305   -0.69241210
ground state -> excited states transition dipole moments: 2x3, 4
                 1             2             3
   1   -2.49328168   -0.29955818    0.00000000
   2    0.00000000    0.00000000   -0.00000000

begin dress construction
state to dress: 2
dressed with double excitation: 15->16,15->16
end dress construction
dress iteration: 0
begin restricted tdks dressed tda
dressed state: 1
end restricted tdks dressed tda
@FINAL@max energy change:     0.00005872
dressing converged: 1
@FINAL@oscillator_strength: 2, 5
             1             2
    0.00000000    1.03695908
end singlet states
termination: normal
end niedoida
""".replace(
    "@FINAL@",
    """\
energies: 2, 5
             1             2
    0.20373597    0.24665231
energies (eV): 2, 5
             1             2
    5.54393785    6.71175095
state: 1
energy (eV):     5.54393785
symmetry: Ag
coefficients: 2, 5
        14->16        15->17
   -0.73518717    0.67708508
state: 2
energy (eV):     6.71175095
symmetry: Bu
coefficients: 2, 5
        14->17        15->16
   -0.16834109    0.95943921
ground state -> excited states transition dipole moments: 2x3, 4
                 1             2             3
   1    0.00000063   -0.00000017   -0.00000005
   2   -2.49328368   -0.29955909    0.00000000

""",
)


def test_dressed_excited_states() -> None:
    """The states are printed once per dressing iteration; the last ones count."""
    data = Niedoida(io.StringIO(DRESSED_TD)).parse()
    assert data.metadata["excited_states_method"] == "dressed TDA"
    assert data.etenergies == pytest.approx(
        convertor(numpy.array([0.20373597, 0.24665231]), "hartree", "wavenumber")
    )
    assert data.etsyms == ["Singlet-Ag", "Singlet-Bu"]
    assert data.etsecs == [
        [[(13, 0), (15, 0), -0.73518717], [(14, 0), (16, 0), 0.67708508]],
        [[(13, 0), (16, 0), -0.16834109], [(14, 0), (15, 0), 0.95943921]],
    ]
    assert data.etoscs.tolist() == [0.0, 1.03695908]
    assert data.etdips[1].tolist() == [-2.49328368, -0.29955909, 0.0]


# The singlet states of a linear dressed TDHF job (HNO, RHF/6-31G), cut down
# to two states before dressing and three after it.  The second dressed state
# is the double excitation: no single excitation is large enough to print.
DRESSED_RPA = """\
begin niedoida
begin job info
multiplicity: 1
end job info
begin singlet states
begin restricted tdhf
end restricted tdhf
energies: 2, 5
             1             2
    0.05077508    0.25753835
deexcitation weights: 2, 5
             1             2
    0.05739729    0.01467602
state: 1
energy (eV):     1.38166035
symmetry: A"
coefficients: 2, 5
          5->9          8->9
    0.08745358    1.01697218
deexcitation coefficients: 1, 5
          8<-9
   -0.22579702
state: 2
energy (eV):     7.00797518
symmetry: A"
coefficients: 2, 5
          3->9          6->9
    0.07045637    0.99464018
deexcitation coefficients: 3, 5
          6<-9         7<-11         7<-13
   -0.05274281   -0.07378173    0.05227648
ground state -> excited states transition dipole moments: 2x3, 4
                 1             2             3
   1   -0.00000000    0.00000000   -0.11326591
   2    0.00000000    0.00000000   -0.07101553

state of the single excitation: 1
its weight in that state:     0.98324811
dressed with double excitation: 8->9,8->9
energy of the double excitation:     0.10155017
begin restricted dressed tdhf
end restricted dressed tdhf
energies: 3, 5
             1             2             3
    0.05077508    0.10134590    0.25753835
deexcitation weights: 3, 5
             1             2             3
    0.05739729    0.00000418    0.01467602
double excitation weights: 3, 5
             1             2             3
    0.00000000    0.99956806    0.00000000
state: 1
energy (eV):     1.38166035
symmetry: A"
coefficients: 2, 5
          5->9          8->9
    0.08745358    1.01697218
deexcitation coefficients: 1, 5
          8<-9
   -0.22579702
state: 2
energy (eV):     2.75776223
symmetry: A'
coefficients: 0, 1
double excitation coefficients: 1, 5
     8->9,8->9
   -0.99978401
state: 3
energy (eV):     7.00797518
symmetry: A"
coefficients: 2, 5
          3->9          6->9
    0.07045637    0.99464018
deexcitation coefficients: 3, 5
          6<-9         7<-11         7<-13
   -0.05274281   -0.07378173    0.05227648
ground state -> excited states transition dipole moments: 3x3, 4
                 1             2             3
   1   -0.00000000    0.00000000   -0.11326591
   2    0.00955885   -0.00321064    0.00000000
   3   -0.00000000    0.00000000   -0.07101553

oscillator_strength: 3, 5
             1             2             3
    0.00043427    0.00000687    0.00086588
end singlet states
termination: normal
end niedoida
"""


def test_dressed_rpa_excited_states() -> None:
    """A state made of a double excitation has no single excitations."""
    data = Niedoida(io.StringIO(DRESSED_RPA)).parse()
    assert data.metadata["excited_states_method"] == "dressed RPA"
    assert data.etenergies == pytest.approx(
        convertor(numpy.array([0.05077508, 0.10134590, 0.25753835]), "hartree", "wavenumber")
    )
    assert data.etsyms == ['Singlet-A"', "Singlet-A'", 'Singlet-A"']
    # neither the de-excitation nor the double excitation amplitudes
    assert data.etsecs == [
        [[(4, 0), (8, 0), 0.08745358], [(7, 0), (8, 0), 1.01697218]],
        [],
        [[(2, 0), (8, 0), 0.07045637], [(5, 0), (8, 0), 0.99464018]],
    ]
    assert data.etoscs.tolist() == [0.00043427, 0.00000687, 0.00086588]
    assert data.etdips[1].tolist() == [0.00955885, -0.00321064, 0.0]


def test_dressed_tddft_method() -> None:
    log = DRESSED_RPA.replace("restricted dressed tdhf", "restricted tdks dressed rpa")
    # after the undressed TDDFT, or without it, as when the energy of the
    # double excitation comes from the orbital energies
    for undressed in ("restricted tdks rpa", "initial guess"):
        data = Niedoida(io.StringIO(log.replace("restricted tdhf", undressed))).parse()
        assert data.metadata["excited_states_method"] == "dressed TD-DFT"


# The optimization of the lowest singlet state of BH (dressed CIS/6-31G), cut
# down to its first and last steps and, in the single point after them, to
# three states.
EXCITED_STATE_OPTIMIZATION = """\
begin niedoida
begin job info
charge: 0
multiplicity: 1
theory: HF
run type: geometry optimization
energy unit: hartree
end job info
begin Geometry optimization
begin energy gradient
begin scf
target_dE: 1.000000e-10
target_dPRMS: 1.000000e-11
target_dPMax: 1.000000e-09
end scf
dressed with double excitation: 3->4,3->4
energy of the double excitation:     0.82666296
begin restricted dressed cis
begin davidson-liu diagonalization
iteration: 0
eigenvalues: 3, 5
             1             2             3
    0.10865325    0.10865325    0.39200027
end davidson-liu diagonalization
end restricted dressed cis
excited state: 1
excitation energy:     0.10865325
end energy gradient
geometry step: 0
energy:   -24.99881847
gradient norm:     0.03927747
coordinates: 2x3, 4
                       x             y             z
         B    0.00000000    0.00000000   -0.40944066
         H    0.00000000    0.00000000    2.04720330

gradient: 2x3, 4
                       x             y             z
         B    0.00000000    0.00000000   -0.02777337
         H    0.00000000    0.00000000    0.02777337

begin energy gradient
begin scf
target_dE: 1.000000e-10
target_dPRMS: 1.000000e-11
target_dPMax: 1.000000e-09
end scf
begin restricted dressed cis
end restricted dressed cis
excited state: 1
excitation energy:     0.10755600
end energy gradient
geometry step: 5
energy:   -25.00129097
gradient norm:     0.00000285
coordinates: 2x3, 4
                       x             y             z
         B    0.00000000    0.00000000   -0.38217741
         H    0.00000000    0.00000000    1.91088703

gradient: 2x3, 4
                       x             y             z
         B    0.00000000    0.00000000    0.00000202
         H    0.00000000    0.00000000   -0.00000202

status: converged
optimized coordinates: 2x3, 4
                       x             y             z
         B    0.00000000    0.00000000   -0.38217741
         H    0.00000000    0.00000000    1.91088703

begin scf
begin results
total_energy:   -25.10884697
end results
end scf
begin singlet states
dressed with double excitation: 3->4,3->4
energy of the double excitation:     0.82594870
begin restricted dressed cis
end restricted dressed cis
energies: 3, 5
             1             2             3
    0.10755600    0.10755600    0.40949834
energies (eV): 3, 5
             1             2             3
    2.92674777    2.92674777   11.14301690
double excitation weights: 3, 5
             1             2             3
    0.00000000    0.00000000    0.00094000
state: 1
energy (eV):     2.92674777
symmetry: E
coefficients: 3, 5
          2->4          3->4          3->8
   -0.12168137    0.98400862   -0.12747374
state: 2
energy (eV):     2.92674777
symmetry: E
coefficients: 3, 5
          2->5          3->5          3->9
   -0.12168137    0.98400862   -0.12747374
state: 3
energy (eV):    11.14301690
symmetry: A1
coefficients: 3, 5
          3->6          3->7         3->10
    0.98650359   -0.12184115   -0.08655631
ground state -> excited states transition dipole moments: 3x3, 4
                 1             2             3
   1   -0.88840403    0.00000000    0.00000000
   2    0.00000000   -0.88840403    0.00000000
   3    0.00000000    0.00000000    1.82294588

oscillator_strength: 3, 5
             1             2             3
    0.05659322    0.05659322    0.90721128
begin NTO
state: 1
contribution:     0.99989487
h coeffs: 3, 5
             1             2             3
   -0.00269224   -0.12396839    0.99228252
end NTO
end singlet states
end Geometry optimization
termination: normal
end niedoida
"""


def test_excited_states_optimization() -> None:
    """The excited states after an optimization are those of the last geometry."""
    data = Niedoida(io.StringIO(EXCITED_STATE_OPTIMIZATION)).parse()
    assert data.metadata["excited_states_method"] == "dressed CIS"
    assert data.etenergies == pytest.approx(
        convertor(numpy.array([0.10755600, 0.10755600, 0.40949834]), "hartree", "wavenumber")
    )
    assert data.etsyms == ["Singlet-E", "Singlet-E", "Singlet-A1"]
    assert data.etoscs.tolist() == [0.05659322, 0.05659322, 0.90721128]
    assert data.etdips.tolist() == [
        [-0.88840403, 0.0, 0.0],
        [0.0, -0.88840403, 0.0],
        [0.0, 0.0, 1.82294588],
    ]
    assert data.etsecs == [
        [
            [(1, 0), (3, 0), -0.12168137],
            [(2, 0), (3, 0), 0.98400862],
            [(2, 0), (7, 0), -0.12747374],
        ],
        [
            [(1, 0), (4, 0), -0.12168137],
            [(2, 0), (4, 0), 0.98400862],
            [(2, 0), (8, 0), -0.12747374],
        ],
        [
            [(2, 0), (5, 0), 0.98650359],
            [(2, 0), (6, 0), -0.12184115],
            [(2, 0), (9, 0), -0.08655631],
        ],
    ]

    # the steps are read as before, without the single point after them
    assert convertor(data.scfenergies, "eV", "hartree") == pytest.approx(
        numpy.array([-24.99881847, -25.00129097])
    )
    assert data.geovalues.tolist() == [[0.03927747], [0.00000285]]
    assert data.atomcoords.shape == data.grads.shape == (2, 2, 3)
    assert data.optstatus[-1] == data.OPT_DONE


@pytest.mark.parametrize(
    "scaling, methods",
    [
        ("", ["HF", "MP2"]),
        # the total energy of a double hybrid is not an MP2 one
        ("mp2_scaling_factor:     0.27000000\n", ["HF"]),
    ],
)
def test_mp2_optimization(tmp_path, scaling, methods) -> None:
    """The MP2 energy is computed once, after the optimization.

    The lines added here are those of water_mp2.log.
    """
    text = (DATADIR / "water_hf_gopt.log").read_text()
    end = "end Geometry optimization\n"
    assert text.count(end) == 1
    log = tmp_path / "mp2.log"
    log.write_text(
        text.replace(
            end,
            "begin mp2\nend mp2\n"
            "mp2_energy_correction:    -0.03590088\n"
            f"{scaling}"
            "total_mp2_energy:   -74.99947701\n" + end,
        )
    )
    data = ccread(str(log))
    assert data.metadata["methods"] == methods
    assert convertor(data.mpenergies, "eV", "hartree") == pytest.approx(
        numpy.array([[-74.99947701]])
    )
    assert len(data.scfenergies) == 6
