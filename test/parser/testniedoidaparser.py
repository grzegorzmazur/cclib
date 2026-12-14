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
