"""Read and parse a molden file."""

import logging
from collections.abc import Iterator
from os import PathLike
from pathlib import Path
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from .models import Atom, GaussianPrimitive, MolecularOrbital, Shell

__all__ = ['BOHR_PER_ANGSTROM', 'Atom', 'GaussianPrimitive', 'MolecularOrbital', 'Parser', 'Shell']

BOHR_PER_ANGSTROM = 1.8897259886

logger = logging.getLogger(__name__)


def _validate_molden_input(filename: str | PathLike[str] | None, content: str | None) -> None:
    """Validate the mutually exclusive Molden input arguments."""
    if filename is not None and not isinstance(filename, (str, PathLike)):
        raise TypeError('filename must be a string or path-like object.')
    if content is not None and not isinstance(content, str):
        raise TypeError('content must be a string.')
    if (filename is None) == (content is None):
        raise ValueError('Exactly one of filename or content must be provided.')


def _parse_mo_coefficients(lines: Iterator[str], size: int, mo_number: int) -> NDArray[np.float64]:
    """Collect one orbital's coefficients in Molden basis-function order.

    Parameters
    ----------
    lines : Iterator[str]
        Input positioned at the first coefficient row.
    size : int
        Number of basis functions.
    mo_number : int
        One-based orbital number in file order.

    Returns
    -------
    NDArray[np.float64]
        Coefficients indexed by basis function before harmonic permutation.

    Raises
    ------
    ValueError
        If a coefficient row is missing, or if an index is repeated, outside
        the basis, or not an integer.
    """
    coeffs = [''] * size
    for _ in range(size):
        line = next(lines, '')
        if not line or line.startswith(('Sym=', '[')):
            raise ValueError(f'Truncated [MO] coefficients for orbital {mo_number}.')
        index_text, coeff = line.split()
        try:
            index = int(index_text)
        except ValueError as exc:
            raise ValueError(f'Invalid basis-function index {index_text!r} in MO {mo_number}.') from exc
        if not 1 <= index <= size:
            raise ValueError(f'Basis-function index {index} in MO {mo_number} is outside 1..{size}.')
        if coeffs[index - 1]:
            raise ValueError(f'Duplicate basis-function index {index} in MO {mo_number}.')
        coeffs[index - 1] = coeff
    return np.array(coeffs, dtype=float)


class Parser:
    """Parser for molden files.

    Parameters
    ----------
    filename : str | os.PathLike[str] | None, optional
        Path to the Molden file. Exactly one of ``filename`` and ``content``
        must be provided.
    content : str | None, optional
        Complete contents of a Molden file. Exactly one of ``filename`` and
        ``content`` must be provided.
    only_molecule : bool, optional
        Only parse the atoms and skip molecular orbitals.
        Default is `False`.
    mo_order : {'energy', 'file'}, optional
        Order molecular orbitals by ascending energy or preserve their order
        in the Molden file. Default is ``'energy'``.

    Attributes
    ----------
    atoms : list[Atom]
        A list of Atom objects containing the label, atomic number,
        and position for each atom.
    shells : list[Shell]
        A list of `Shell` objects containing the atom, angular
        momentum quantum number (l), and GTOs for each shell.
    mos : list[MolecularOrbital]
        A list of MolecularOrbital objects containing the symmetry,
        energy, and coefficients for each MO.
    mo_coeffs : NDArray[np.floating]
        A 2D array containing all molecular orbital coefficients, where
        each row represents the coefficients for one molecular orbital.

    Raises
    ------
    TypeError
        If ``filename`` is not a string or path-like object, or ``content`` is
        not a string.
    ValueError
        If exactly one input is not provided, or if ``mo_order`` is not
        ``'energy'`` or ``'file'``, or if an MO contains duplicate or invalid
        one-based basis-function indices, or if required orbital rows are missing.
    """

    def __init__(
        self,
        *,
        filename: str | PathLike[str] | None = None,
        content: str | None = None,
        only_molecule: bool = False,
        mo_order: Literal['energy', 'file'] = 'energy',
    ) -> None:
        """Initialize the Parser with a filename or complete Molden content."""
        if mo_order not in {'energy', 'file'}:
            raise ValueError("'mo_order' must be either 'energy' or 'file'.")

        _validate_molden_input(filename, content)
        if filename is not None:
            molden_content = Path(filename).read_text(encoding='utf-8')
        else:
            assert content is not None
            molden_content = content

        # Remove leading/trailing whitespace and newline characters
        self._molden_lines = [line.strip() for line in molden_content.splitlines()]

        self._check_molden_format(only_molecule=only_molecule)

        self._atom_ind, self._gto_ind, self._mo_ind = self._divide_molden_lines(
            only_molecule=only_molecule,
        )

        self.atoms = self._parse_atoms()
        self.shells: list[Shell] = []
        self.mos: list[MolecularOrbital] = []
        self.mo_coeffs: NDArray[np.floating] = np.empty((0, 0), dtype=float)

        if only_molecule:
            return

        self.shells = self._parse_shells()
        self.mos, self.mo_coeffs = self._parse_mos(sort=mo_order == 'energy')

    def _check_molden_format(self, *, only_molecule: bool = False) -> None:
        """Check if the provided molden lines conform to the expected format.

        Parameters
        ----------
        only_molecule : bool, optional
            Whether only the atom section will be parsed. When true, basis and
            molecular-orbital sections are not required or validated.

        Raises
        ------
        ValueError
            If the molden lines do not contain the required sections
            or if they are in an unsupported format.

        """
        logger.info('Checking molden format...')
        if not self._molden_lines:
            raise ValueError('The provided molden lines are empty.')

        uppercase_lines = [line.upper() for line in self._molden_lines]

        if not any('[ATOMS]' in line for line in uppercase_lines):
            raise ValueError("No '[Atoms]' section found in the molden file.")

        if only_molecule:
            logger.info('Molden molecule format check passed.')
            return

        if '[GTO]' not in uppercase_lines:
            raise ValueError("No '[GTO]' section found in the molden file.")

        if '[MO]' not in uppercase_lines:
            raise ValueError("No '[MO]' section found in the molden file.")

        if not any(orbs in line for orbs in ['5D', '9G'] for line in uppercase_lines):
            raise ValueError('Cartesian orbitals functions are not currently supported.')

        logger.info('Molden format check passed.')

    def _divide_molden_lines(self, *, only_molecule: bool = False) -> tuple[int, int, int]:
        """Divide the molden lines into sections for atoms, GTOs, and MOs.

        Parameters
        ----------
        only_molecule : bool, optional
            Whether only the atom section will be parsed. When true, the next
            section header or end of input bounds the atom lines.

        Returns
        -------
        tuple[int, int, int]
            Indices of the '[Atoms]', '[GTO]', and '[MO]' lines.

        Raises
        ------
        ValueError
            If the molden lines do not contain the required sections.

        """
        logger.info('Dividing molden lines into sections...')
        uppercase_lines = [line.upper() for line in self._molden_lines]
        atom_ind = next(
            (
                index
                for index, line in enumerate(uppercase_lines)
                if line.startswith('[ATOMS]') and any(unit in line for unit in ('AU', 'ANGS'))
            ),
            None,
        )
        if atom_ind is None:
            raise ValueError('No (AU/Angs) in [Atoms] section found in the molden file.')

        if only_molecule:
            atom_end_ind = next(
                (
                    index
                    for index, line in enumerate(uppercase_lines[atom_ind + 1 :], start=atom_ind + 1)
                    if line.startswith('[')
                ),
                len(uppercase_lines),
            )
            logger.info('Finished dividing molecule lines.')
            return atom_ind, atom_end_ind, atom_end_ind

        gto_ind = uppercase_lines.index('[GTO]')
        mo_ind = uppercase_lines.index('[MO]')

        logger.info('Finished dividing molden lines.')
        return atom_ind, gto_ind, mo_ind

    def _parse_atoms(self) -> list[Atom]:
        """Parse the atoms from the molden file.

        Returns
        -------
        list[Atom]
            A list of Atom objects containing the label, atomic number,
            and position for each atom.

        """
        logger.info('Parsing atoms...')
        angs = 'ANGS' in self._molden_lines[self._atom_ind].upper()

        atoms = []
        for line in self._molden_lines[self._atom_ind + 1 : self._gto_ind]:
            label, _, atomic_number, *coords = line.split()

            position = np.array([float(coord) for coord in coords], dtype=float)
            if angs:
                position *= BOHR_PER_ANGSTROM

            atoms.append(Atom(label, int(atomic_number), position, []))

        logger.info('Parsed %s atoms.', len(atoms))
        return atoms

    def _parse_shells(self) -> list[Shell]:
        """Parse the Gaussian-type orbitals (GTOs) from the molden file.

        Returns
        -------
        list[Shell]
            A list of `Shell` objects containing the atom, angular
            momentum quantum number (l), and GTOs for each shell.

        Raises
        ------
        ValueError
            If the shell label is not supported or if the GTOs are not
            formatted correctly in the molden file.

        """
        logger.info('Parsing GTO lines...')

        shell_labels = ['s', 'p', 'd', 'f', 'g']

        lines = iter(self._molden_lines[self._gto_ind + 1 : self._mo_ind])

        shells = []
        for atom_number, atom in enumerate(self.atoms, start=1):
            logger.debug('Parsing GTOs for atom: %s', atom.label)
            if next(lines, None) is None:  # Skip atom index
                raise ValueError(f'Missing [GTO] block for atom {atom_number} ({atom.label}).')

            # Read shells until a blank line
            while True:
                line = next(lines, None)
                if line is None:
                    raise ValueError(f'Truncated [GTO] block for atom {atom_number} ({atom.label}).')
                if not line:
                    break

                shell_label, num_gtos, _ = line.split()
                if shell_label not in shell_labels:
                    raise ValueError(f"Shell label '{shell_label}' is currently not supported.")

                gtos = []
                for _ in range(int(num_gtos)):
                    primitive_line = next(lines, '')
                    if not primitive_line or primitive_line.startswith('['):
                        raise ValueError(
                            f'Truncated [GTO] primitives for atom {atom_number} ({atom.label}), {shell_label} shell.',
                        )
                    exp, coeff = primitive_line.split()
                    gtos.append(GaussianPrimitive(float(exp), float(coeff)))

                shell = Shell(shell_labels.index(shell_label), gtos)
                shell._normalize()  # ruff:ignore[private-member-access]

                atom.shells.append(shell)
                shells.append(shell)

        logger.info('Parsed %s GTOs.', len(shells))
        return shells

    def _parse_mos(self, *, sort: bool = True) -> tuple[list[MolecularOrbital], NDArray[np.floating]]:
        """Parse the molecular orbitals (MOs) from the molden file.

        Parameters
        ----------
        sort : bool, optional
            If true (default), returns the MOs sorted by energy. If false,
            returns the MOs in the order given in the molden file.

        Returns
        -------
        tuple[list[MolecularOrbital], NDArray[np.floating]]
            Two-item tuple: the first element contains the parsed molecular
            orbitals (symmetry, energy, spin, occupation), and the second is a
            2D NumPy array of orbital coefficients shaped
            ``(num_mos, num_basis_functions)``.
        """
        logger.info('Parsing MO coefficients...')

        num_total_gtos = sum(2 * gto.l + 1 for gto in self.shells)

        order = self._gto_order()

        mo_lines = self._molden_lines[self._mo_ind + 1 :]
        # Count partial blocks too, even when the last orbital lacks Sym=.
        section_end = next((i for i, line in enumerate(mo_lines) if line.startswith('[')), len(mo_lines))
        while section_end and not mo_lines[section_end - 1]:
            section_end -= 1
        labels = ('Sym=', 'Ene=', 'Spin=', 'Occup=')
        orbital_starts = range(0, section_end, len(labels) + num_total_gtos)
        lines = iter(mo_lines)

        mos = []
        mo_coeffs = np.empty((len(orbital_starts), num_total_gtos), dtype=float)

        for mo_ind, start in enumerate(orbital_starts):
            for index, label in enumerate(labels, start=start):
                if index < section_end:
                    match mo_lines[index].split():
                        case [key, _] if key == label:
                            continue
                raise ValueError(f'Truncated [MO] header for orbital {mo_ind + 1}: expected {label}.')

            _, sym = next(lines).split()

            energy_line = next(lines)
            energy = float(energy_line.split()[1])

            _, spin = next(lines).split()

            occ_line = next(lines)
            occ = int(float(occ_line.split()[1]))

            coeffs = _parse_mo_coefficients(lines, num_total_gtos, mo_ind + 1)
            mo_coeffs[mo_ind] = coeffs[order]

            mo = MolecularOrbital(
                sym=sym,
                energy=energy,
                spin=spin,
                occ=occ,
            )

            mos.append(mo)

        logger.info('Parsed MO coefficients.')

        if sort:
            # Sort MOs and reorder mo_coeffs to match
            sorted_indices = sorted(range(len(mos)), key=lambda i: mos[i].energy)
            mos = [mos[i] for i in sorted_indices]
            mo_coeffs = mo_coeffs[sorted_indices]

        return mos, mo_coeffs

    def _gto_order(self) -> list[int]:
        """Return the order of the GTOs in the molden file.

        Molden defines the order of the orbitals as m = 0, 1, -1, 2, -2, ...
        We want it to be m = -l, -l + 1, ..., l - 1, l.

        Note: For l = 1, the order is 1, -1, 0, which is different from the
        general pattern. This is handled separately.

        Returns
        -------
        list[int]
            The order of the atomic orbitals.

        """
        order = []
        ind = 0
        for shell in self.shells:
            l = shell.l
            if l == 1:
                order.extend([ind + 1, ind + 2, ind])
            else:
                order.extend([ind + i for i in range(2 * l, -1, -2)])
                order.extend([ind + i for i in range(1, 2 * l, 2)])
            ind += 2 * l + 1

        return order
