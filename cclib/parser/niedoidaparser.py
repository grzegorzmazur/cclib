# Copyright (c) 2018-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Parser for niedoida output files.

niedoida (https://github.com/grzegorzmazur/niedoida) writes a structured log
through its ``SimpleLogger``: nested ``begin <section>`` / ``end <section>``
blocks containing ``key: value`` lines.  Vectors and matrices are written as

    key: <n>, <elements per row>                 (vector)
    key: <rows>x<cols>, <columns per section>    (matrix)

followed by blocks of a header line (labels, right-aligned in the same
fixed-width columns as the values) and the values; every block of a matrix
ends with a blank line.  Labels may contain spaces (molecular orbital labels
look like ``1 - ag``), so they are cut out by column position rather than
split on whitespace.

Coordinates and gradients are printed in bohr in niedoida's standard frame, or
in the frame of the input when it asks for ``use_input_coords``, energies in
hartree (``total_energy`` in eV when the input asks for ``energy: ev``).
"""

import datetime
import re

from cclib.parser import data, logfileparser, utils

import numpy


# Sections whose SCF iterations, energies and orbitals belong to auxiliary
# calculations (atomic SCFs of the promolecule guess, the SCFs of gradient
# evaluations during an optimisation), not to the reported wavefunction.
_AUXILIARY_SECTIONS = ("promolecule", "initial guess", "energy gradient")

# Keys read in the section "Geometry optimization" itself.  All else there is
# printed by the single point at the final geometry, which is inside that
# section too, with the same keys and sections as without an optimisation.
_OPTIMIZATION_KEYS = (
    "geometry step",
    "target_gradient_norm",
    "energy",
    "gradient norm",
    "gradient",
    "status",
)

# Excited-state section name -> metadata["excited_states_method"].
_TD_METHODS = {
    "restricted cis": "CIS",
    "restricted dressed cis": "dressed CIS",
    "restricted tdks tda": "TDA",
    "restricted tdks dressed tda": "dressed TDA",
    "restricted tdks rpa": "TD-DFT",
    "restricted tdks dressed rpa": "dressed TD-DFT",
    "restricted tdhf": "RPA",
    "restricted dressed tdhf": "dressed RPA",
    "unrestricted cis": "CIS",
    "unrestricted tdks tda": "TDA",
    "unrestricted tdks rpa": "TD-DFT",
    "unrestricted tdhf": "RPA",
}

_MULTIPLICITIES = {1: "Singlet", 2: "Doublet", 3: "Triplet", 4: "Quartet", 5: "Quintet"}

# Number of basis functions in a shell of angular momentum l.
_SHELL_L = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4, "H": 5, "I": 6}


def _spherical(l):
    return 2 * l + 1


def _cartesian(l):
    return (l + 1) * (l + 2) // 2


class Niedoida(logfileparser.Logfile):
    """A niedoida log file."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, logname="niedoida", **kwargs)

    def __str__(self):
        """Return a string representation of the object."""
        return f"niedoida log file {self.filename}"

    def __repr__(self):
        """Return a representation of the object."""
        return f'Niedoida("{self.filename}")'

    def normalisesym(self, label):
        """Normalise niedoida's lower-case Mulliken labels (ag, b1u, a', e'')."""
        label = label.strip()
        if not label or label.startswith("?"):
            return "?"
        return label[0].upper() + label[1:]

    # ------------------------------------------------------------------
    # readers for the SimpleLogger vector and matrix format

    @staticmethod
    def _column_labels(header, row, n):
        """Cut the labels of the last n columns of row out of header.

        Each label is right-aligned to the end of its value.
        """
        ends = [m.end() for m in re.finditer(r"\S+", row)][-n:]
        starts = [0] + ends[:-1]
        return [header[s:e].strip() for s, e in zip(starts, ends)]

    def _read_vector(self, inputfile, size_info):
        """Read a vector, returning (labels, values)."""
        n = int(size_info.split(",")[0])
        labels, values = [], []
        while len(values) < n:
            header = next(inputfile).rstrip("\n")
            row = next(inputfile).rstrip("\n")
            tokens = row.split()
            values.extend(utils.float(t) for t in tokens)
            labels.extend(self._column_labels(header, row, len(tokens)))
        return labels, values

    def _read_matrix(self, inputfile, size_info):
        """Read a matrix, returning (row labels, column labels, rows)."""
        dims, per_block = size_info.split(",")
        nrows, ncols = (int(x) for x in dims.split("x"))
        per_block = int(per_block)
        row_labels, col_labels = [], []
        rows = [[] for _ in range(nrows)]
        if nrows == 0 or ncols == 0:
            return row_labels, col_labels, rows
        for first in range(0, ncols, per_block):
            n = min(per_block, ncols - first)
            header = next(inputfile).rstrip("\n")
            for i in range(nrows):
                row = next(inputfile).rstrip("\n")
                tokens = row.split()
                rows[i].extend(utils.float(t) for t in tokens[-n:])
                if first == 0:
                    row_labels.append(" ".join(tokens[:-n]))
                if i == 0:
                    col_labels.extend(self._column_labels(header, row, n))
            next(inputfile)  # blank line closing the block
        return row_labels, col_labels, rows

    # ------------------------------------------------------------------

    def before_parsing(self):
        self.sections = []
        self.last_ended = None
        self.energy_unit = "hartree"
        self.metadata["methods"] = []
        self.metadata["success"] = False
        self.metadata["unrestricted"] = False

        self.elements = []  # element symbols, from the orbital basis set
        self.double_hybrid = False
        self.opt_converged = False
        # the SCF of the latest energy and gradient evaluation of an
        # optimisation, as (values, targets); it belongs to the next
        # geometry step unless another evaluation (a trial point of the
        # line search) replaces it first
        self.step_scf = None

        # the symmetry group of the molecule, as given by the current
        # symmetry section when it differs from the finite group used
        self.symmetry_detected = None

        # excited states: per multiplicity block, then all states together
        self.td_states = []  # (energy, osc, sym, secs, transition dipole)
        self._start_td_block()

    def after_parsing(self):
        super().after_parsing()

        if self.td_states:
            self.td_states.sort(key=lambda state: state[0])
            energies, oscs, syms, secs, dips = zip(*self.td_states)
            self.set_attribute("etenergies", list(energies))
            self.set_attribute("etoscs", list(oscs))
            self.set_attribute("etsyms", list(syms))
            self.set_attribute("etsecs", list(secs))
            if any(dip is not None for dip in dips):
                self.set_attribute(
                    "etdips", numpy.array([dip if dip is not None else [0.0] * 3 for dip in dips])
                )

        if hasattr(self, "moenergies"):
            self.set_attribute("nmo", len(self.moenergies[0]))
        if hasattr(self, "mocoeffs"):
            self.set_attribute("nbasis", self.mocoeffs[0].shape[1])
        self._set_atombasis()

        if hasattr(self, "geovalues") and not hasattr(self, "geotargets"):
            # builds before target_gradient_norm was printed used this
            # threshold (hartree/bohr), hard-coded since the first release
            self.set_attribute("geotargets", numpy.array([1e-3]))

        if hasattr(self, "optstatus"):
            if self.opt_converged:
                self.optstatus[-1] += data.ccData.OPT_DONE
                self.set_attribute("optdone", [len(self.optstatus) - 1])
            else:
                self.optstatus[-1] += data.ccData.OPT_UNCONVERGED
                self.set_attribute("optdone", [])

    def _set_atombasis(self):
        """Derive atombasis (and nbasis, if not printed) from gbasis.

        niedoida uses spherical or Cartesian functions depending on the basis
        set, which the log does not say; the convention is taken as the one
        that reproduces the number of basis functions (or of MOs, which is
        the same unless linear dependencies were removed).
        """
        if not hasattr(self, "gbasis") or len(self.gbasis) != getattr(self, "natom", -1):
            return
        target = getattr(self, "nbasis", getattr(self, "nmo", None))
        if target is None:
            return
        for count in (_spherical, _cartesian):
            sizes = [sum(count(_SHELL_L[shell]) for shell, _ in atom) for atom in self.gbasis]
            if sum(sizes) == target:
                break
        else:
            return
        if not hasattr(self, "nbasis"):
            self.set_attribute("nbasis", target)
        atombasis, start = [], 0
        for size in sizes:
            atombasis.append(list(range(start, start + size)))
            start += size
        self.set_attribute("atombasis", atombasis)

    def _in(self, name):
        return name in self.sections

    def _auxiliary(self):
        return any(s in self.sections for s in _AUXILIARY_SECTIONS)

    def _step_scf(self):
        """Is this the SCF of an energy and gradient evaluation of an optimisation?"""
        return self._in("scf") and self._in("energy gradient")

    def _final_scf(self):
        """Is this the single point that repeats the last optimisation step?"""
        return self._in("Geometry optimization") and not self._in("energy gradient")

    def _energy(self, value):
        """Convert an energy printed in the job's energy unit to hartree."""
        if self.energy_unit == "ev":
            return utils.convertor(value, "eV", "hartree")
        return value

    def _start_td_block(self):
        """Forget the per-state data read so far, if not combined yet.

        A block starts with its energies.  A dressed job may print one for
        the undressed states, one per dressing iteration and one for the
        final states, all in the same section; only the last one counts.
        """
        self.td_energies = []
        self.td_syms = []
        self.td_secs = []
        self.td_oscs = []
        self.td_dips = []
        self.td_s2 = []  # <S^2> of unrestricted states

    def _end_td_block(self, multiplicities):
        """Combine the per-state data of one block, given each state's spin label."""
        for i, (energy, multiplicity) in enumerate(zip(self.td_energies, multiplicities)):
            sym = self.td_syms[i] if i < len(self.td_syms) else "?"
            secs = self.td_secs[i] if i < len(self.td_secs) else []
            osc = self.td_oscs[i] if i < len(self.td_oscs) else 0.0
            dip = self.td_dips[i] if i < len(self.td_dips) else None
            self.td_states.append(
                (energy, osc, f"{multiplicity}-{self.normalisesym(sym)}", secs, dip)
            )
        self._start_td_block()

    def _unrestricted_spin_labels(self):
        """Spin labels of unrestricted states, which are not spin eigenstates.

        Like Gaussian, label each state with sqrt(1 + 4<S^2>), the
        multiplicity 2S + 1 for which S(S + 1) = <S^2> (2.009 for a slightly
        contaminated doublet); without <S^2>, with the reference multiplicity.
        """
        if len(self.td_s2) == len(self.td_energies):
            return [f"{numpy.sqrt(1.0 + 4.0 * s2):.3f}" for s2 in self.td_s2]
        mult = getattr(self, "mult", None)
        return [_MULTIPLICITIES.get(mult, "???")] * len(self.td_energies)

    # ------------------------------------------------------------------

    def extract(self, inputfile, line):
        """Extract information from the file object inputfile."""

        line = line.rstrip("\n")

        # section bookkeeping
        if line.startswith("begin ") and ":" not in line:
            name = line[6:].strip()
            self.sections.append(name)
            if name in _TD_METHODS:
                self.metadata["excited_states_method"] = _TD_METHODS[name]
            elif name == "symmetry":
                self.symmetry_detected = None
            elif name == "el-stat-prop":
                # The axes (in rows) and the origin (in bohr) of the standard
                # frame in the frame of atomcoords: the same frame, unless this
                # section says otherwise.  The same keys elsewhere in the log
                # refer to the coordinates of the input, not to atomcoords.
                self.std_frame_axes = numpy.identity(3)
                self.std_frame_origin = numpy.zeros(3)
            elif name == "scf" and (not self._auxiliary() or self._step_scf()):
                self.scfvalues_current = []
                self.scftargets_current = []
            return

        if line.startswith("end ") and ":" not in line:
            name = line[4:].strip()
            if self.sections and self.sections[-1] == name:
                self.sections.pop()
                self.last_ended = name
                if name in ("singlet states", "triplet states"):
                    self._end_td_block([name.split()[0].capitalize()] * len(self.td_energies))
                elif name == "excited states" and self.td_energies:
                    # unrestricted states; restricted ones are in the
                    # singlet and triplet blocks, already combined
                    self._end_td_block(self._unrestricted_spin_labels())
                elif name == "scf" and self._in("energy gradient"):
                    self.step_scf = (numpy.array(self.scfvalues_current), self.scftargets_current)
                elif name == "scf" and not self._auxiliary() and not self._final_scf():
                    self.append_attribute("scfvalues", numpy.array(self.scfvalues_current))
                    self.append_attribute("scftargets", self.scftargets_current)
            return

        if ":" not in line:
            return

        key, _, value = line.partition(":")
        value = value.strip()

        # ---- whole job ---------------------------------------------------
        if key == "version" and len(self.sections) == 1:
            self.metadata["legacy_package_version"] = value
            self.metadata["package_version"] = value

        elif key == "termination":
            self.metadata["success"] = value == "normal"

        elif key == "timing" and self.last_ended == "niedoida":
            # "<wall>s wall, <user>s user + <system>s system = <cpu>s CPU (...)"
            times = re.findall(r"([0-9.]+)s (wall|CPU)", value)
            for seconds, kind in times:
                name = "wall_time" if kind == "wall" else "cpu_time"
                self.metadata.setdefault(name, []).append(
                    datetime.timedelta(seconds=float(seconds))
                )

        elif key == "number of processes":
            self.metadata["num_cpu"] = int(value)

        # ---- job info ----------------------------------------------------
        elif self._in("job info"):
            if key == "job name" and not re.fullmatch(r"niedoida-\d+", value):
                # the job name is the input file name without ".inp"
                self.metadata["input_file_name"] = f"{value}.inp"
            elif key == "charge":
                self.set_attribute("charge", int(value))
            elif key == "multiplicity":
                self.set_attribute("mult", int(value))
            elif key == "basis set":
                self.metadata["basis_set"] = value
            elif key == "theory":
                if value.lower() == "hf":
                    self.metadata["methods"].append("HF")
                elif value.lower().startswith("extended"):
                    self.metadata["methods"].append("EHT")
                else:
                    self.metadata["methods"].append("DFT")
                    self.metadata["functional"] = value
            elif key == "energy unit":
                self.energy_unit = value.lower()

        # ---- symmetry ----------------------------------------------------
        # One section per geometry.  "detected_group" (written when the
        # input's symmetry_group lowers the symmetry) and "group" (written for
        # the infinite groups of linear molecules and atoms) come before
        # "finite_group", the group the orbitals and states are labelled in.
        elif self._in("symmetry") and key in ("detected_group", "group"):
            if self.symmetry_detected is None:
                self.symmetry_detected = value.lower()
        elif self._in("symmetry") and key == "finite_group":
            self.metadata["symmetry_detected"] = self.symmetry_detected or value.lower()
            self.metadata["symmetry_used"] = value.lower()

        # ---- orbital basis set (not the auxiliary ones) -----------------
        elif self.sections and self.sections[-1] == "basis set":
            if key == "element":
                self.elements.append(value)
                self.append_attribute("gbasis", [])
            elif key == "type":
                self.shell_type = value.upper()
            elif key == "exps":
                self.shell_exps = self._read_vector(inputfile, value)[1]
            elif key == "coeffs":
                # one row of contraction coefficients per angular momentum
                # (two for an SP shell)
                _, _, coeffs = self._read_matrix(inputfile, value)
                for shell, c in zip(self.shell_type, coeffs):
                    self.gbasis[-1].append((shell, list(zip(self.shell_exps, c))))

        # ---- geometry ----------------------------------------------------
        elif key == "coordinates" and "x" in value:
            labels, _, coords = self._read_matrix(inputfile, value)
            coords = utils.convertor(numpy.array(coords), "bohr", "Angstrom")
            self.append_attribute("atomcoords", coords.tolist())
            if not hasattr(self, "atomnos"):
                symbols = self.elements if len(self.elements) == len(labels) else labels
                pt = utils.PeriodicTable()
                atomnos = [pt.number[re.sub(r"[^A-Za-z]", "", s).capitalize()] for s in symbols]
                self.set_attribute("atomnos", atomnos)
                self.set_attribute("natom", len(atomnos))

        elif key == "optimized coordinates" and "x" in value:
            # repeats the geometry of the last optimisation step
            self._read_matrix(inputfile, value)

        # ---- geometry optimisation --------------------------------------
        elif self.sections[-1:] == ["Geometry optimization"] and key in _OPTIMIZATION_KEYS:
            if key == "geometry step":
                if int(value) == 0:
                    # step 0 prints the input geometry again
                    self.atomcoords = []
                    status = data.ccData.OPT_NEW
                else:
                    status = data.ccData.OPT_UNKNOWN
                self.append_attribute("optstatus", status)
                # the last evaluation before a step is at its geometry
                if self.step_scf is not None:
                    values, targets = self.step_scf
                    self.append_attribute("scfvalues", values)
                    self.append_attribute("scftargets", targets)
                    self.step_scf = None
            elif key == "target_gradient_norm":
                # in hartree/bohr, like the gradient norms in geovalues
                self.set_attribute("geotargets", numpy.array([utils.float(value)]))
            elif key == "energy":
                self.append_attribute("scfenergies", utils.float(value))
            elif key == "gradient norm":
                self.append_attribute("geovalues", [utils.float(value)])
            elif key == "gradient" and "x" in value:
                # dE/dx in hartree/bohr, in the frame of atomcoords
                self.append_attribute("grads", self._read_matrix(inputfile, value)[2])
            elif key == "status":
                # "converged" or "not converged: <reason>" since the DL-FIND
                # optimiser (niedoida commit d1c4986); before, TAO's reason,
                # e.g. "absolute tolerance criterium satisfied"
                self.opt_converged = value.split(":")[0].strip() == "converged" or (
                    "satisfied" in value and "NOT" not in value
                )

        # ---- SCF ---------------------------------------------------------
        elif self._step_scf():
            self._extract_scf_convergence(key, value)

        elif self._in("scf") and not self._auxiliary():
            self._extract_scf(inputfile, key, value)

        # ---- MP2 ---------------------------------------------------------
        elif key == "mp2_scaling_factor":
            self.double_hybrid = True

        elif key == "total_mp2_energy" and not self._auxiliary():
            # for double-hybrid functionals this is the total DFT energy,
            # which niedoida's own tests read from mpenergies too
            if not self.double_hybrid and "MP2" not in self.metadata["methods"]:
                self.metadata["methods"].append("MP2")
            self.append_attribute("mpenergies", [utils.float(value)])

        # ---- electric properties ----------------------------------------
        elif self._in("el-stat-prop"):
            if key == "rotation_to_std_frame":
                self.std_frame_axes = numpy.array(self._read_matrix(inputfile, value)[2])
            elif key == "translation_to_std_frame":
                self.std_frame_origin = numpy.array(self._read_vector(inputfile, value)[1])
            elif key == "dipoles (in std-frame) [total, electrons contribution]":
                # The standard frame has its origin at the centre of nuclear
                # charge, where the nuclear contribution vanishes, so this is
                # the total dipole about that origin.  atomcoords are in the
                # standard frame too, unless the input has use_input_coords:
                # they are then in the frame of the input, and this section
                # starts with the transformation r' = R (r - t) from there to
                # the standard frame, which is undone here.  The standard
                # frame may turn during an optimisation; the one meant here,
                # after it, is that of the last step.  (Builds before
                # niedoida/niedoida#169 do not print it, and their dipole with
                # use_input_coords lacks the nuclear contribution.  The
                # input-frame dipole of charged molecules is also wrong in
                # builds before niedoida commit fd4b5ce, which shifted it by a
                # translation in angstrom as if in bohr.)
                dipole = self.std_frame_axes.T @ self._read_vector(inputfile, value)[1]
                self.set_attribute(
                    "moments",
                    [
                        utils.convertor(self.std_frame_origin, "bohr", "Angstrom"),
                        utils.convertor(dipole, "ebohr", "Debye"),
                    ],
                    check_change=False,
                )

        # ---- excited states ----------------------------------------------
        elif (self._in("singlet states") or self._in("triplet states")) and not self._in("NTO"):
            if key == "energies":
                self._start_td_block()
                self.td_energies = self._read_vector(inputfile, value)[1]
            elif key == "symmetry":
                self.td_syms.append(value)
            elif key == "coefficients":
                # labels are "<occupied>-><virtual>", counted from 1; there
                # are none in a dressed state made of a double excitation,
                # whose own amplitude etsecs has no form for
                labels, coeffs = self._read_vector(inputfile, value)
                secs = []
                for label, c in zip(labels, coeffs):
                    occ, virt = (int(x) - 1 for x in label.split("->"))
                    secs.append([(occ, 0), (virt, 0), c])
                self.td_secs.append(secs)
            elif key == "oscillator_strength":
                self.td_oscs = self._read_vector(inputfile, value)[1]
            elif key == "ground state -> excited states transition dipole moments":
                # in atomic units (e bohr); zero for triplets
                self.td_dips = self._read_matrix(inputfile, value)[2]

        elif self.sections and self.sections[-1] == "excited states":
            # unrestricted states, printed after the section of the method;
            # as for restricted ones, the de-excitation amplitudes of RPA
            # ("<occupied><-<virtual>") are not read
            if key == "energies":
                self._start_td_block()
                self.td_energies = self._read_vector(inputfile, value)[1]
            elif key == "S^2":
                self.td_s2 = self._read_vector(inputfile, value)[1]
            elif key == "state":
                # a state may have only alpha or only beta amplitudes
                self.td_secs.append([])
            elif key == "symmetry":
                self.td_syms.append(value)
            elif key in ("alpha coefficients", "beta coefficients"):
                # labels are "<occupied>-><virtual>" in the MOs of that
                # spin, counted from 1
                spin = 0 if key.startswith("alpha") else 1
                labels, coeffs = self._read_vector(inputfile, value)
                for label, c in zip(labels, coeffs):
                    occ, virt = (int(x) - 1 for x in label.split("->"))
                    self.td_secs[-1].append([(occ, spin), (virt, spin), c])
            elif key == "oscillator_strength":
                self.td_oscs = self._read_vector(inputfile, value)[1]
            elif key == "ground state -> excited states transition dipole moments":
                # in atomic units (e bohr)
                self.td_dips = self._read_matrix(inputfile, value)[2]

    def _extract_scf_convergence(self, key, value):
        """Collect the convergence targets and values of the current SCF."""
        if key in ("target_dE", "target_dPRMS", "target_dPMax"):
            self.scftargets_current.append(utils.float(value))

        elif key == "i":
            self.scfvalues_current.append([])

        elif key in ("dE", "dPRMS", "dPMax") and self.scfvalues_current:
            self.scfvalues_current[-1].append(abs(utils.float(value)))

    def _extract_scf(self, inputfile, key, value):
        if key in ("target_dE", "target_dPRMS", "target_dPMax", "i", "dE", "dPRMS", "dPMax"):
            self._extract_scf_convergence(key, value)

        elif key == "dispersion_energy":
            self.append_attribute("dispersionenergies", self._energy(utils.float(value)))

        elif key == "total_energy":
            # after an optimisation, the final single point repeats the
            # energy of the last step
            if not self._in("Geometry optimization"):
                self.append_attribute("scfenergies", self._energy(utils.float(value)))

        elif key in ("alpha_orbital_energies", "beta_orbital_energies"):
            labels, energies = self._read_vector(inputfile, value)
            # labels are "<number> - <irrep>"
            syms = [self.normalisesym(label.split("-", 1)[-1]) for label in labels]
            if key.startswith("alpha"):
                self.moenergies = [numpy.array(energies)]
                self.mosyms = [syms]
            else:
                self.metadata["unrestricted"] = True
                self.moenergies.append(numpy.array(energies))
                self.mosyms.append(syms)

        elif key in (
            "alpha_orbital_occupations",
            "beta_orbital_occupations",
            "beta orbital occupations",  # spelling of niedoida 18.10
        ):
            occupations = numpy.array(self._read_vector(inputfile, value)[1])
            occupied = numpy.nonzero(occupations > 1.0e-8)[0]
            homo = int(occupied[-1]) if len(occupied) else -1
            if key.startswith("alpha"):
                self.homos = [homo]
            else:
                self.homos.append(homo)

        elif key in ("alpha_mo_coefficients", "beta_mo_coefficients"):
            # printed as basis functions x MOs; cclib wants MOs x basis
            coeffs = numpy.array(self._read_matrix(inputfile, value)[2]).T
            if key.startswith("alpha"):
                self.mocoeffs = [coeffs]
            else:
                self.mocoeffs.append(coeffs)

        elif key in ("Mulliken atomic charges", "Lowdin atomic charges", "Bader atomic charges"):
            charges = self._read_vector(inputfile, value)[1]
            if not hasattr(self, "atomcharges"):
                self.atomcharges = {}
            self.atomcharges[key.split()[0].lower()] = charges
