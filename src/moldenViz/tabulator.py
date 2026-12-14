"""Tabulator module for creating grids and tabulating Gaussian-type orbitals (GTOs) from Molden files."""

import logging
import os
from concurrent.futures import ThreadPoolExecutor, wait
from enum import Enum
from math import factorial
from os import PathLike
from pathlib import Path
from threading import Lock
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._generated_solid_harmonics import tabulate_solid_harmonics
from .models import Atom, MolecularOrbital
from .parser import Parser

__all__ = ['GridType', 'Tabulator']

logger = logging.getLogger(__name__)

_MOIndices = NDArray[np.integer] | list[int] | tuple[int, ...] | range
_DEFAULT_POINT_CHUNK_SIZE = 32_768
_GTO_DIMENSIONS = 2
_MAX_GTO_WORKERS = 4
_PARALLEL_GTO_POINT_LIMIT = 125_000
_S_HARMONIC_SCALE = np.sqrt(1.0 / (4.0 * np.pi))
_P_HARMONIC_SCALE = np.sqrt(3.0 / (4.0 * np.pi))
_GENERATED_SOLID_HARMONIC_LMAX = 4
_GTO_EXECUTOR: ThreadPoolExecutor | None = None
_GTO_EXECUTOR_LOCK = Lock()


def _gto_executor() -> ThreadPoolExecutor:
    """Return the shared pool, creating it on the first parallel tabulation.

    Returns
    -------
    ThreadPoolExecutor
        Process-wide pool shared by concurrent tabulation calls.
    """
    global _GTO_EXECUTOR  # ruff: ignore[global-statement]
    with _GTO_EXECUTOR_LOCK:
        if _GTO_EXECUTOR is None:
            _GTO_EXECUTOR = ThreadPoolExecutor(
                max_workers=min(_MAX_GTO_WORKERS, os.cpu_count() or 1),
                thread_name_prefix='moldenViz-gto',
            )
        return _GTO_EXECUTOR


def _grid_creation_with_only_molecule_error() -> RuntimeError:
    """Return a consistent error for grid creation when only the molecule is parsed.

    Returns
    -------
    RuntimeError
        The error indicating that grid creation is not allowed when `only_molecule` is set to `True`.

    """
    return RuntimeError('Grid creation is not allowed when `only_molecule` is set to `True`.')


class GridType(Enum):
    """Grid types allowed."""

    SPHERICAL = 'spherical'
    CARTESIAN = 'cartesian'
    UNKNOWN = 'unknown'


class Tabulator:
    """Extends Parser, create grids and tabulates Gaussian-type orbitals (GTOs) from Molden files.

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
        Default is ``False``.
    max_workers : int | None, optional
        Maximum concurrent workers for GTO tabulation. ``None`` uses up to four
        workers through 125,000 grid points and switches to sequential work for
        larger grids. Explicit values override the grid-size policy but remain
        capped at four and further bounded by the CPU and atom counts. Set to
        ``1`` for sequential tabulation. Default is ``None``.

    Attributes
    ----------
    grid : NDArray[np.floating]
        The grid points where GTOs and MOs are tabulated.
    gtos : NDArray[np.floating]
        The cached Gaussian-type orbitals (GTOs) on the grid. Access raises
        ``RuntimeError`` when no cache is available.
    has_gtos : bool
        Whether GTO values are currently cached.
    max_workers : int
        Effective GTO worker count after applying the configured policy.
    """

    def __init__(
        self,
        *,
        filename: str | PathLike[str] | None = None,
        content: str | None = None,
        only_molecule: bool = False,
        max_workers: int | None = None,
    ) -> None:
        """Initialize the Tabulator with a filename or complete Molden content."""
        if isinstance(max_workers, bool) or (max_workers is not None and not isinstance(max_workers, int)):
            raise TypeError('max_workers must be a positive integer or None.')
        if max_workers is not None and max_workers < 1:
            raise ValueError('max_workers must be at least 1.')

        self._parser = Parser(filename=filename, content=content, only_molecule=only_molecule)

        self._only_molecule = only_molecule
        self._configured_max_workers = max_workers

        self._grid: NDArray[np.floating]
        self._grid_type = GridType.UNKNOWN
        self._grid_dimensions: tuple[int, int, int] = (0, 0, 0)

        # Used for when exporting to cube format
        self._grid_axes: tuple[NDArray[np.floating], ...] | None = None
        self._gtos: NDArray[np.floating] | None = None

    @property
    def grid(self) -> NDArray[np.floating]:
        """The 2D array of Cartesian grid points used for tabulation."""
        return self._grid

    def set_grid(self, new_grid: Any) -> None:
        """Set an arbitrary Cartesian point grid after validating its structure.

        Parameters
        ----------
        new_grid : Any
            Candidate 2D array whose rows are XYZ coordinates.

        Raises
        ------
        TypeError
            If ``new_grid`` is not a NumPy array.
        ValueError
            If the array does not have three columns or contains no rows.
        """
        if self._only_molecule:
            raise _grid_creation_with_only_molecule_error()

        min_num_rows = 1
        num_cols = 3
        num_dim = 2

        if not isinstance(new_grid, np.ndarray):
            raise TypeError(f"Expected a NumPy array for 'grid', but got {type(new_grid).__name__}.")

        if new_grid.ndim != num_dim:
            raise ValueError(f"'grid' must be a 2D array, but got shape {new_grid.shape}.")

        if new_grid.shape[0] < min_num_rows:
            raise ValueError("'grid' must have at least one row (one point in space).")

        if new_grid.shape[1] != num_cols:
            raise ValueError(f"'grid' must have exactly 3 columns, but got {new_grid.shape[1]} columns.")

        self._grid = new_grid
        self._grid_type = GridType.UNKNOWN
        self._grid_dimensions = (0, 0, 0)
        self._grid_axes = None
        self.clear_gtos()

    @property
    def has_gtos(self) -> bool:
        """Whether Gaussian-type orbitals are currently cached."""
        return self._gtos is not None

    @property
    def gtos(self) -> NDArray[np.floating]:
        """The tabulated Gaussian-type orbitals (GTOs) on the grid.

        Raises
        ------
        RuntimeError
            If GTOs have not been tabulated or the cache was cleared.
        """
        if self._gtos is None:
            raise RuntimeError('GTOs are not available. Call tabulate_gtos() first.')
        return self._gtos

    def clear_gtos(self) -> None:
        """Release any cached Gaussian-type orbital values."""
        self._gtos = None

    @property
    def max_workers(self) -> int:
        """Configured GTO worker ceiling after CPU and atom limits."""
        requested_workers = self._configured_max_workers or _MAX_GTO_WORKERS
        return min(requested_workers, _MAX_GTO_WORKERS, os.cpu_count() or 1, max(1, len(self._parser.atoms)))

    def _workers_for_grid(self, total_points: int) -> int:
        """Return the effective worker count for a grid.

        Returns
        -------
        int
            Number of workers to use for the grid.
        """
        if self._configured_max_workers is None and total_points > _PARALLEL_GTO_POINT_LIMIT:
            return 1
        return self.max_workers

    def set_gtos(self, gtos: NDArray[np.floating]) -> None:
        """Install GTO values produced for the current grid.

        Parameters
        ----------
        gtos : NDArray[np.floating]
            Two-dimensional GTO values with one row per grid point.

        Raises
        ------
        ValueError
            If the values are not two-dimensional or do not match the grid.
        """
        expected_dimensions = 2
        if gtos.ndim != expected_dimensions:
            raise ValueError('GTO data must be a two-dimensional array.')
        if gtos.shape[0] != self.grid.shape[0]:
            raise ValueError('GTO data must contain one row per grid point.')
        self._gtos = gtos

    @property
    def atoms(self) -> list[Atom]:
        """Atoms parsed from the Molden input."""
        return self._parser.atoms

    @property
    def molecular_orbitals(self) -> list[MolecularOrbital]:
        """Molecular-orbital metadata parsed from the Molden input."""
        return self._parser.mos

    @property
    def grid_type(self) -> GridType:
        """The coordinate grid type."""
        return self._grid_type

    @property
    def grid_dimensions(self) -> tuple[int, int, int]:
        """The three-dimensional grid shape used by structured exporters."""
        return self._grid_dimensions

    @property
    def grid_axes(self) -> tuple[NDArray[np.floating], ...] | None:
        """The original coordinate axes, if the grid was built from axes."""
        return self._grid_axes

    @staticmethod
    def _axis_spacing(axis: NDArray[np.floating], name: str) -> float:
        if axis.size <= 1:
            return 0.0

        diffs = np.diff(axis)
        if np.any(diffs <= 0):
            raise ValueError(f'{name}-axis values must be strictly increasing.')
        if not np.allclose(diffs, diffs[0]):
            raise ValueError(f'{name}-axis must be evenly spaced.')
        return float(diffs[0])

    @staticmethod
    def spherical_to_cartesian(
        r: NDArray[np.floating],
        theta: NDArray[np.floating],
        phi: NDArray[np.floating],
    ) -> tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]:
        """Convert spherical coordinates to Cartesian coordinates.

        Returns
        -------
        tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]
            Tuple containing the Cartesian coordinates ``(x, y, z)``.
        """
        x = r * np.sin(theta) * np.cos(phi)
        y = r * np.sin(theta) * np.sin(phi)
        z = r * np.cos(theta)
        return x, y, z

    @staticmethod
    def cartesian_to_spherical(
        x: NDArray[np.floating],
        y: NDArray[np.floating],
        z: NDArray[np.floating],
    ) -> tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]:
        """Convert Cartesian coordinates to spherical coordinates.

        Returns
        -------
        tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]
            Tuple containing spherical coordinates ``(r, theta, phi)``.
        """
        r = np.sqrt(x * x + y * y + z * z)

        eps = np.finfo(float).eps
        safe_r = np.clip(r, eps, None)
        if np.isclose(safe_r, 0.0).all():
            return r, np.zeros_like(r), np.zeros_like(r)

        safe_ratio = Tabulator._check_bounds(z / safe_r)
        theta = np.arccos(safe_ratio)
        phi = np.arctan2(y, x)
        return r, theta, phi

    _spherical_to_cartesian = spherical_to_cartesian
    _cartesian_to_spherical = cartesian_to_spherical

    @staticmethod
    def _build_grid(
        x: NDArray[np.floating],
        y: NDArray[np.floating],
        z: NDArray[np.floating],
        grid_type: GridType,
    ) -> NDArray[np.floating]:
        """Build a structured Cartesian point grid without changing state.

        Parameters
        ----------
        x : NDArray[np.floating]
            1D array of x (or r) coordinates.
        y : NDArray[np.floating]
            1D array of y (or theta) coordinates.
        z : NDArray[np.floating]
            1D array of z (or phi) coordinates.
        grid_type : GridType
            Coordinate system represented by the input axes.

        Returns
        -------
        NDArray[np.floating]
            Cartesian points with one XYZ coordinate per row.

        Raises
        ------
        ValueError
            If ``grid_type`` is ``GridType.UNKNOWN``.
        """
        if grid_type == GridType.UNKNOWN:
            raise ValueError('Grid type cannot be unknown.')

        xx, yy, zz = np.meshgrid(x, y, z, indexing='ij')
        if grid_type == GridType.SPHERICAL:
            xx, yy, zz = Tabulator.spherical_to_cartesian(xx, yy, zz)
        return np.column_stack((xx.ravel(), yy.ravel(), zz.ravel()))

    def _set_structured_grid(
        self,
        grid: NDArray[np.floating],
        axes: tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]],
        grid_type: GridType,
    ) -> None:
        """Install a prebuilt structured grid and its coordinate metadata.

        Parameters
        ----------
        grid : NDArray[np.floating]
            Cartesian points built from ``axes``.
        axes : tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]
            Original structured-grid coordinate axes.
        grid_type : GridType
            Coordinate system represented by ``axes``.

        Raises
        ------
        ValueError
            If ``grid_type`` is ``GridType.UNKNOWN``.
        """
        if grid_type == GridType.UNKNOWN:
            raise ValueError('Grid type cannot be unknown.')
        self.set_grid(grid)
        self._grid_type = grid_type
        self._grid_dimensions = (len(axes[0]), len(axes[1]), len(axes[2]))
        self._grid_axes = tuple(axis.copy() for axis in axes)

    def _set_grid(
        self,
        x: NDArray[np.floating],
        y: NDArray[np.floating],
        z: NDArray[np.floating],
        grid_type: GridType,
        *,
        tabulate_gtos: bool = True,
    ) -> None:
        r"""Create grid from x, y, z (or r, theta, phi) arrays and tabulate GTOs.

        Parameters
        ----------
        x : NDArray[np.floating]
            1D array of x (or r) coordinates.
        y : NDArray[np.floating]
            1D array of y (or theta) coordinates.
        z : NDArray[np.floating]
            1D array of z (or phi) coordinates.
        grid_type : GridType
            What type of grid. Determines if x, y, z are actual
            x, y, z or r, theta, phi.
        tabulate_gtos : bool, optional
            Whether to tabulate Gaussian-type orbitals (GTOs) after creating the grid.
            Defaults to True.

        Raises
        ------
        ValueError
            If ``grid_type`` is ``GridType.UNKNOWN``.
        """
        if self._only_molecule:
            raise _grid_creation_with_only_molecule_error()
        if grid_type == GridType.UNKNOWN:
            raise ValueError('Grid type cannot be unknown.')

        grid = self._build_grid(x, y, z, grid_type)
        self._set_structured_grid(grid, (x, y, z), grid_type)
        logger.info(
            'Created %s grid with %d points (%dx%dx%d).',
            grid_type.value,
            self._grid.shape[0],
            len(x),
            len(y),
            len(z),
        )

        if tabulate_gtos:
            self._gtos = self.tabulate_gtos()

    def cartesian_grid(
        self,
        x: NDArray[np.floating],
        y: NDArray[np.floating],
        z: NDArray[np.floating],
        *,
        tabulate_gtos: bool = True,
    ) -> None:
        r"""Create cartesian grid from x, y, z arrays and tabulate GTOs.

        Parameters
        ----------
        x : NDArray[np.floating]
            1D array of x coordinates.
        y : NDArray[np.floating]
            1D array of y coordinates.
        z : NDArray[np.floating]
            1D array of z coordinates.
        tabulate_gtos : bool, optional
            Whether to tabulate Gaussian-type orbitals (GTOs) after creating the grid.
            Defaults to True.
        """
        logger.debug('Setting cartesian grid axes with lengths x=%d, y=%d, z=%d.', len(x), len(y), len(z))
        self._set_grid(x, y, z, GridType.CARTESIAN, tabulate_gtos=tabulate_gtos)

    def spherical_grid(
        self,
        r: NDArray[np.floating],
        theta: NDArray[np.floating],
        phi: NDArray[np.floating],
        *,
        tabulate_gtos: bool = True,
    ) -> None:
        r"""Create spherical grid from r, theta, phi arrays and tabulate GTOs.

        Parameters
        ----------
        r : NDArray[np.floating]
            1D array of radial coordinates.
        theta : NDArray[np.floating]
            1D array of polar angles (radians).
        phi : NDArray[np.floating]
            1D array of azimuthal angles (radians).
        tabulate_gtos : bool, optional
            Whether to tabulate Gaussian-type orbitals (GTOs) after creating the grid.
            Defaults to True.

        Notes
        -----
        Grid points are converted to Cartesian coordinates.

        """
        logger.debug('Setting spherical grid axes with lengths r=%d, theta=%d, phi=%d.', len(r), len(theta), len(phi))
        self._set_grid(r, theta, phi, GridType.SPHERICAL, tabulate_gtos=tabulate_gtos)

    def compute_gtos(
        self,
        grid: NDArray[np.floating],
        *,
        point_chunk_size: int | None = _DEFAULT_POINT_CHUNK_SIZE,
    ) -> NDArray[np.floating]:
        """Compute GTO values for an explicit Cartesian grid.

        This method does not read or update the Tabulator's current grid or GTO
        cache, so it is safe to use for background work on a grid snapshot.
        By default, each worker evaluates at most 32,768 points at a time so
        temporary arrays do not grow with the full grid.

        Parameters
        ----------
        grid : NDArray[np.floating]
            Cartesian grid points with shape ``(n_points, 3)``.
        point_chunk_size : int or None, optional
            Maximum number of points evaluated by one worker task. ``None``
            evaluates each atom on the full grid and is mainly useful for
            performance comparisons. Defaults to 32,768.

        Returns
        -------
        NDArray[np.floating]
            Array containing the tabulated GTO data.

        Raises
        ------
        RuntimeError
            If the `only_molecule` flag is set to `True`.
        ValueError
            If `point_chunk_size` is not a positive integer or ``None``.
        """
        if self._only_molecule:
            raise RuntimeError('Grid creation is not allowed when `only_molecule` is set to `True`.')

        total_points = grid.shape[0]
        total_coeffs = self._parser.mo_coeffs.shape[1]
        logger.info('Tabulating GTOs on %d grid points.', total_points)

        if point_chunk_size is None:
            chunk_size = max(total_points, 1)
        elif isinstance(point_chunk_size, bool) or not isinstance(point_chunk_size, int) or point_chunk_size <= 0:
            raise ValueError('point_chunk_size must be a positive integer or None.')
        else:
            chunk_size = point_chunk_size

        # Having a predefined array makes it faster to fill the data
        gto_data = np.empty((total_points, total_coeffs))
        atom_tasks: list[tuple[Any, slice]] = []
        idx_shell_start = 0

        # Calculate the slices for each atom's shells
        for atom in self._parser.atoms:
            num_gtos_in_shell = sum(2 * shell.l + 1 for shell in atom.shells)
            atom_slice = slice(idx_shell_start, idx_shell_start + num_gtos_in_shell)
            atom_tasks.append((atom, atom_slice))
            idx_shell_start += num_gtos_in_shell

        point_slices = [
            slice(point_start, min(point_start + chunk_size, total_points))
            for point_start in range(0, total_points, chunk_size)
        ]
        chunk_tasks = [
            (atom, atom_slice, point_slice) for atom, atom_slice in atom_tasks for point_slice in point_slices
        ]

        max_workers = min(len(chunk_tasks), self._workers_for_grid(total_points))
        if max_workers <= 1:
            for atom, atom_slice, point_slice in chunk_tasks:
                self._tabulate_atom(
                    grid[point_slice],
                    atom,
                    gto_data[point_slice, atom_slice],
                )
        else:
            task_batches = [chunk_tasks[index::max_workers] for index in range(max_workers)]
            executor = _gto_executor()
            futures = [
                executor.submit(self._tabulate_atom_batch, grid, task_batch, gto_data) for task_batch in task_batches
            ]
            wait(futures)
            for future in futures:
                future.result()

        logger.debug('GTO data shape: %s', gto_data.shape)
        return gto_data

    def tabulate_gtos(
        self,
        *,
        point_chunk_size: int | None = _DEFAULT_POINT_CHUNK_SIZE,
    ) -> NDArray[np.floating]:
        """Tabulate Gaussian-type orbitals (GTOs) on the current grid.

        Parameters
        ----------
        point_chunk_size : int or None, optional
            Maximum number of points evaluated by one worker task. ``None``
            evaluates each atom on the full grid. Defaults to 32,768.

        Returns
        -------
        NDArray[np.floating]
            Array containing the tabulated GTOs data.

        Raises
        ------
        RuntimeError
            If the grid is not defined before tabulating GTOs,
            or if the `only_molecule` flag is set to `True`.
        """
        if self._only_molecule:
            raise RuntimeError('Grid creation is not allowed when `only_molecule` is set to `True`.')

        if not hasattr(self, 'grid'):
            raise RuntimeError('Grid is not defined. Please create a grid before tabulating GTOs.')

        gto_data = self.compute_gtos(self._grid, point_chunk_size=point_chunk_size)
        self.set_gtos(gto_data)
        return gto_data

    def _tabulate_atom_batch(
        self,
        grid: NDArray[np.floating],
        chunk_tasks: list[tuple[Any, slice, slice]],
        gto_data: NDArray[np.floating],
    ) -> None:
        """Tabulate a batch of atom and point-slice tasks."""
        for atom, atom_slice, point_slice in chunk_tasks:
            self._tabulate_atom(
                grid[point_slice],
                atom,
                gto_data[point_slice, atom_slice],
            )

    def _tabulate_atom(
        self,
        grid: NDArray[np.floating],
        atom: Any,
        atom_block: NDArray[np.floating],
    ) -> None:
        """Tabulate all shells for a single atom into its GTO block."""
        centered_grid = grid - atom.position
        max_l = atom.shells[-1].l
        r_sq = np.einsum('ij,ij->i', centered_grid, centered_grid)
        solid_harmonics = self._tabulate_real_solid_harmonics(centered_grid, max_l)
        block_cursor = 0
        # Group only lightweight shell metadata so one exponential block can
        # be reused for every shell with the same exact exponent sequence.
        shell_groups: dict[tuple[int, bytes], list[tuple[Any, slice]]] = {}

        for shell in atom.shells:
            l = shell.l
            num_m = 2 * l + 1
            inner_slice = slice(block_cursor, block_cursor + num_m)
            exponent_key = (
                shell._gto_exps.size,  # ruff:ignore[private-member-access]
                shell._gto_exps.tobytes(),  # ruff:ignore[private-member-access]
            )
            shell_groups.setdefault(exponent_key, []).append((shell, inner_slice))
            block_cursor += num_m

        for compatible_shells in shell_groups.values():
            first_shell = compatible_shells[0][0]
            exponentials = np.multiply(
                -first_shell._gto_exps[:, None],  # ruff:ignore[private-member-access]
                r_sq[None, :],
            )
            np.exp(exponentials, out=exponentials)

            for shell, inner_slice in compatible_shells:
                l = shell.l
                m_inds = np.arange(-l, l + 1)
                contraction = shell._prefactor @ exponentials  # ruff:ignore[private-member-access]
                atom_block[:, inner_slice] = contraction[:, None] * solid_harmonics[l, m_inds, ...].T

    def tabulate_mos(
        self,
        mo_inds: int | np.integer | _MOIndices | None = None,
        *,
        gtos: NDArray[np.floating] | None = None,
    ) -> NDArray[np.floating]:
        """Tabulate molecular orbitals (MOs) on the current grid.

        Parameters
        ----------
        mo_inds : int, array-like, or None, optional
            An integer or a nonempty one-dimensional sequence of integer indices.
            Order and repeated indices are preserved. If None, all MOs are tabulated.
        gtos : NDArray[np.floating] or None, optional
            Explicit GTO values to contract instead of the current grid cache.
            This does not modify the current grid or cached GTOs.

        Returns
        -------
        NDArray[np.floating]
            Shape ``(n_points,)`` for a scalar index and ``(n_points, n_orbitals)``
            for a sequence (including a singleton) or None.

        Raises
        ------
        RuntimeError
            If the grid is not defined before tabulating MOs.
        RuntimeError
            If GTOs are not tabulated before tabulating MOs.
        ValueError
            If provided mo_inds is invalid.
        """
        if gtos is None and not hasattr(self, '_grid'):
            raise RuntimeError('Grid is not defined. Please create a grid before tabulating MOs.')
        if gtos is None and not self.has_gtos:
            raise RuntimeError('GTOs are not tabulated. Please tabulate GTOs before tabulating MOs.')

        resolved_gtos = self.gtos if gtos is None else np.asarray(gtos)
        expected_coeffs = self._parser.mo_coeffs.shape[1]
        if resolved_gtos.ndim != _GTO_DIMENSIONS or resolved_gtos.shape[1] != expected_coeffs:
            raise ValueError(f'GTO data must have shape (n_points, {expected_coeffs}).')

        num_mos = len(self._parser.mos)
        if isinstance(mo_inds, (int, np.integer)):
            if isinstance(mo_inds, bool) or mo_inds < 0 or mo_inds >= num_mos:
                raise ValueError('Provided mo_index is invalid. Please provide valid index.')
            logger.info('Tabulating 1 molecular orbital.')
            return resolved_gtos @ self._parser.mo_coeffs[mo_inds]

        indices = np.arange(num_mos) if mo_inds is None else np.asarray(mo_inds)
        if indices.size == 0:
            raise ValueError('Provided mo_inds is empty. Please provide valid indices.')
        if indices.ndim != 1 or not np.issubdtype(indices.dtype, np.integer):
            raise ValueError('Provided mo_inds must be a 1D integer sequence. Please provide valid indices.')
        if np.any(indices < 0) or np.any(indices >= num_mos):
            raise ValueError('Provided mo_inds contains invalid indices. Please provide valid indices.')

        logger.info('Tabulating %d molecular orbital(s).', indices.size)
        mo_data = resolved_gtos @ self._parser.mo_coeffs[indices].T
        logger.debug('MO data shape: %s', mo_data.shape)
        return mo_data

    def export(self, path: str | Path, *, mo_index: int | None = None) -> None:
        """Export the current grid data to a VTK-based or cube file.

        Parameters
        ----------
        path : str | Path
            Target path for the exported data. The file extension should
            match the desired exporter (``.vtk`` for VTK,
            ``.cube`` for cube files).
        mo_index : int | None, optional
            Molecular orbital index to export.
            The parameter is optional for VTK exports. If none is given
            then all the molecular orbitals will be exported.
            Required for cube exports.

        Raises
        ------
        RuntimeError
            If a grid has not been generated or only the molecular geometry
            was parsed.
        ValueError
            If an unsupported ``filetype`` is provided, or if ``mo_index`` is
            missing when exporting cube files.
        """
        if not hasattr(self, '_grid'):
            raise RuntimeError('Grid is not defined. Please create a grid before exporting.')

        if any(dim <= 0 for dim in self._grid_dimensions):
            raise RuntimeError('Grid dimensions are not defined. Create a grid before exporting.')

        if mo_index is not None and (mo_index < 0 or mo_index >= len(self._parser.mos)):
            raise ValueError('Provided molecular orbital index is out of range.')

        if self._only_molecule:
            raise RuntimeError('Orbital exports are unavailable when only the molecule was parsed.')

        destination = Path(path)
        filetype = destination.suffix
        logger.info('Exporting data to %s (format: %s).', destination, filetype or 'unknown')

        if filetype == '.vtk':
            self.export_vtk(destination, mo_index)
        elif filetype == '.cube':
            if mo_index is None:
                raise ValueError('Cube exports require a molecular orbital index.')
            self.export_cube(destination, mo_index)
        else:
            raise ValueError("Unsupported export format. Use '.vtk' or '.cube'.")

    def export_vtk(self, destination: Path, mo_index: int | None = None) -> None:
        """Write orbital data to a VTK structured-grid dataset."""
        # Import lazily so tabulator-only workflows do not require PyVista/VTK at import time.
        import pyvista as pv  # ruff:ignore[import-outside-top-level]

        if not self.has_gtos:
            self.tabulate_gtos()

        mo_data = self.tabulate_mos(mo_index)
        dims = self._grid_dimensions[::-1]
        logger.debug('Writing VTK file %s with grid dimensions %s.', destination, dims)

        struct_grid = pv.StructuredGrid()
        struct_grid.points = self._grid.copy()
        struct_grid.dimensions = dims

        if mo_index is None:
            for mo_ind in range(mo_data.shape[1]):
                struct_grid.point_data[f'mo_{mo_ind}'] = mo_data[:, mo_ind]
        else:
            struct_grid.point_data[f'mo_{mo_index}'] = mo_data

        struct_grid.save(str(destination))

    def export_cube(self, destination: Path, mo_index: int) -> None:
        """Write a single molecular orbital to a Gaussian cube file."""
        cube_values_per_line = 6
        if self._grid_type != GridType.CARTESIAN or self._grid_axes is None:
            raise RuntimeError('Cube exports are only supported for Cartesian grids.')

        mo_values = self.tabulate_mos(mo_index)
        logger.debug('Writing cube file %s for MO %d.', destination, mo_index)

        x, y, z = self._grid_axes
        dx = self._axis_spacing(x, 'x')
        dy = self._axis_spacing(y, 'y')
        dz = self._axis_spacing(z, 'z')

        nx = len(x)
        ny = len(y)
        nz = len(z)

        with destination.open('w', encoding='ascii') as cube_file:
            cube_file.write('Generated by moldenViz Tabulator\n')
            cube_file.write(f'Molecular orbital {mo_index}\n')
            cube_file.write(f'{len(self._parser.atoms):5d} {x[0]:13.6f} {y[0]:13.6f} {z[0]:13.6f}\n')
            cube_file.write(f'{nx:5d} {dx:13.6f} {0.0:13.6f} {0.0:13.6f}\n')
            cube_file.write(f'{ny:5d} {0.0:13.6f} {dy:13.6f} {0.0:13.6f}\n')
            cube_file.write(f'{nz:5d} {0.0:13.6f} {0.0:13.6f} {dz:13.6f}\n')

            for atom in self._parser.atoms:
                cube_file.write(
                    f'{atom.atomic_number:5d} {0.0:13.6f} '
                    f'{atom.position[0]:13.6f} {atom.position[1]:13.6f} {atom.position[2]:13.6f}\n',
                )

            data_3d = mo_values.reshape(self._grid_dimensions, order='C')
            for ix in range(nx):
                for iy in range(ny):
                    for iz in range(nz):
                        cube_file.write(f'{data_3d[ix, iy, iz]:13.5e} ')
                        if iz % cube_values_per_line == (cube_values_per_line - 1):
                            cube_file.write('\n')
                    cube_file.write('\n')

    @staticmethod
    def _tabulate_real_solid_harmonics(
        centered_grid: NDArray[np.floating],
        lmax: int,
    ) -> NDArray[np.floating]:
        """Tabulate normalized real solid harmonics in Cartesian coordinates.

        Generated straight-line NumPy kernels handle the Molden-supported range
        through ``l=4``. Higher angular momenta retain the finite-polynomial
        implementation as a fallback.

        Parameters
        ----------
        centered_grid : NDArray[np.floating]
            Cartesian coordinates relative to an atom, shaped ``(n, 3)``.
        lmax : int
            Maximum angular momentum quantum number.

        Returns
        -------
        NDArray[np.floating]
            Solid harmonics indexed by ``[l, m, point]``. Negative ``m``
            values use NumPy's negative indexing convention.

        Raises
        ------
        ValueError
            If the grid is not a non-empty ``(n, 3)`` array or ``lmax`` is
            negative.
        """
        expected_dimensions = 2
        cartesian_dimensions = 3
        if (
            centered_grid.ndim != expected_dimensions
            or centered_grid.shape[1] != cartesian_dimensions
            or centered_grid.shape[0] == 0
        ):
            raise ValueError('centered_grid must be a non-empty array shaped (n, 3).')
        if lmax < 0:
            raise ValueError('lmax must be a non-negative integer.')

        if lmax <= _GENERATED_SOLID_HARMONIC_LMAX:
            x, y, z = np.asarray(centered_grid, dtype=float).T
            return tabulate_solid_harmonics(x, y, z, lmax)
        return Tabulator._tabulate_real_solid_harmonics_generic(centered_grid, lmax)

    @staticmethod
    def _tabulate_real_solid_harmonics_generic(
        centered_grid: NDArray[np.floating],
        lmax: int,
    ) -> NDArray[np.floating]:
        r"""Tabulate solid harmonics with the general finite-polynomial kernel.

        The polynomial is obtained by differentiating the finite power series
        for the Legendre polynomial, following the Rodrigues formulas in
        NIST DLMF sections 14.30 and 18.5:

        .. math::

            r^l X_{lm} =
            N_{lm} Q_m(x, y)
            \sum_{k=0}^{\lfloor(l-m)/2\rfloor}
            \frac{(-1)^k(2l-2k)!}
                 {2^l k!(l-k)!(l-2k-m)!}
            z^{l-m-2k}(x^2+y^2+z^2)^k,

        where :math:`Q_m` is the real or imaginary part of
        :math:`(x+iy)^m`. The normalization ``N_lm`` preserves the spherical
        kernel's normalization and Condon--Shortley phase convention.

        Parameters
        ----------
        centered_grid : NDArray[np.floating]
            Cartesian coordinates relative to an atom, shaped ``(n, 3)``.
        lmax : int
            Maximum angular momentum quantum number.

        Returns
        -------
        NDArray[np.floating]
            Solid harmonics indexed by ``[l, m, point]``. Negative ``m``
            values use NumPy's negative indexing convention.

        Raises
        ------
        ValueError
            If the grid is not a non-empty ``(n, 3)`` array or ``lmax`` is
            negative.
        """
        expected_dimensions = 2
        cartesian_dimensions = 3
        if (
            centered_grid.ndim != expected_dimensions
            or centered_grid.shape[1] != cartesian_dimensions
            or centered_grid.shape[0] == 0
        ):
            raise ValueError('centered_grid must be a non-empty array shaped (n, 3).')
        if lmax < 0:
            raise ValueError('lmax must be a non-negative integer.')

        x, y, z = np.asarray(centered_grid, dtype=float).T
        if lmax <= 1:
            solid_harmonics = np.zeros((lmax + 1, 2 * lmax + 1, x.size), dtype=float)
            solid_harmonics[0, 0, :] = _S_HARMONIC_SCALE
            if lmax == 1:
                solid_harmonics[1, 0, :] = _P_HARMONIC_SCALE * z
                solid_harmonics[1, 1, :] = _P_HARMONIC_SCALE * x
                solid_harmonics[1, -1, :] = _P_HARMONIC_SCALE * y
            return solid_harmonics

        r_sq = x * x + y * y + z * z
        solid_harmonics = np.zeros((lmax + 1, 2 * lmax + 1, x.size), dtype=float)

        xy_real = np.ones_like(x)
        xy_imag = np.zeros_like(x)
        for m in range(lmax + 1):
            if m:
                xy_real, xy_imag = xy_real * x - xy_imag * y, xy_real * y + xy_imag * x

            for l in range(m, lmax + 1):
                polynomial = np.zeros_like(x)
                for k in range((l - m) // 2 + 1):
                    coefficient = (
                        (-1) ** k
                        * factorial(2 * l - 2 * k)
                        / (2**l * factorial(k) * factorial(l - k) * factorial(l - 2 * k - m))
                    )
                    polynomial += coefficient * z ** (l - m - 2 * k) * r_sq**k

                normalization = np.sqrt(
                    (2 * l + 1) * factorial(l - m) / (4 * np.pi * factorial(l + m)),
                )
                if m == 0:
                    solid_harmonics[l, 0, :] = normalization * polynomial
                else:
                    scale = np.sqrt(2) * normalization
                    solid_harmonics[l, m, :] = scale * xy_real * polynomial
                    solid_harmonics[l, -m, :] = scale * xy_imag * polynomial

        return solid_harmonics

    @staticmethod
    def _check_bounds(x: np.ndarray) -> np.ndarray:
        """Clip values to the valid cosine interval.

        Parameters
        ----------
        x : np.ndarray
            Input array of x values.

        Returns
        -------
        np.ndarray
            Clipped array with values in the closed interval [-1, 1].
        """
        return np.clip(x, -1.0, 1.0)
