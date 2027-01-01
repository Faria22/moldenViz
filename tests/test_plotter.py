"""Tests for the Qt-native viewer and standalone facade."""
# ruff:file-ignore[undocumented-public-function]

from __future__ import annotations

import logging
import os
import subprocess
import sys
from pathlib import Path
from queue import Queue
from typing import TYPE_CHECKING, cast
from unittest.mock import Mock

import numpy as np
import pytest
from PySide6.QtCore import QEvent
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QAbstractSpinBox, QApplication, QCheckBox, QPushButton, QWidget

import moldenViz.qt.viewer as qt_module
from moldenViz.models import MolecularOrbital
from moldenViz.plotter import Plotter
from moldenViz.qt import OrbitalViewer
from moldenViz.testing import NullInteractor, without_rendering

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator

MOLDEN_PATH = Path(__file__).parent / 'sample_molden.inp'


@pytest.fixture(scope='session')
def qapplication() -> QApplication:
    """Provide the host-owned Qt application required by widgets.

    Returns
    -------
    QApplication
        Process-wide application used by viewer tests.
    """
    application = QApplication.instance()
    return QApplication([]) if application is None else cast(QApplication, application)


@pytest.fixture(autouse=True)
def null_interactor(qapplication: QApplication) -> Iterator[None]:
    """Use the supported non-rendering context for widget tests."""
    del qapplication
    with without_rendering():
        yield


def test_viewer_requires_existing_qapplication(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(qt_module.QApplication, 'instance', lambda: None)
    with pytest.raises(RuntimeError, match='existing QApplication'):
        OrbitalViewer()


def test_viewer_is_parentable_and_does_not_show_itself(qapplication: QApplication) -> None:
    parent = QWidget()
    viewer = OrbitalViewer(parent=parent)

    assert viewer.parent() is parent
    assert viewer.isAncestorOf(viewer.interactor)
    assert not viewer.isVisible()
    assert QApplication.instance() is qapplication
    assert isinstance(viewer.interactor, NullInteractor)

    viewer.close()


def test_dpr_change_repaints_native_widgets_after_repeated_shows(qapplication: QApplication) -> None:
    viewer = OrbitalViewer()
    viewer.winId()
    handle = viewer.window().windowHandle()
    assert handle is not None
    install_event_filter = Mock(wraps=handle.installEventFilter)
    handle.installEventFilter = install_event_filter  # type: ignore[method-assign]

    viewer.show()
    qapplication.processEvents()
    viewer.hide()
    qapplication.processEvents()
    viewer.show()
    qapplication.processEvents()

    install_event_filter.assert_called_once_with(viewer)

    viewer_repaint = Mock()
    controls_repaint = Mock()
    handle_repaints = [Mock() for _index in range(1, viewer._splitter.count())]  # ruff:ignore[private-member-access]
    viewer.repaint = viewer_repaint  # type: ignore[method-assign]
    viewer.controls.repaint = controls_repaint  # type: ignore[method-assign]
    for index, repaint in enumerate(handle_repaints, start=1):
        viewer._splitter.handle(index).repaint = repaint  # type: ignore[method-assign]  # ruff:ignore[private-member-access]

    QApplication.sendEvent(handle, QEvent(QEvent.Type.DevicePixelRatioChange))
    qapplication.processEvents()

    viewer_repaint.assert_called_once_with()
    controls_repaint.assert_called_once_with()
    for repaint in handle_repaints:
        repaint.assert_called_once_with()
    viewer.close()


def test_viewer_can_hide_and_restore_builtin_controls() -> None:
    viewer = OrbitalViewer(show_controls=False)

    assert not viewer.controls_visible
    assert viewer.controls.isHidden()

    viewer.set_controls_visible(visible=True)

    assert viewer.controls_visible
    assert not viewer.controls.isHidden()
    viewer.close()


def test_reset_camera_button_remains_below_tabs(monkeypatch: pytest.MonkeyPatch) -> None:
    view_isometric = Mock()
    monkeypatch.setattr(NullInteractor, 'view_isometric', view_isometric)
    viewer = OrbitalViewer()
    layout = viewer.controls.layout()

    assert layout is not None
    tabs_item = layout.itemAt(0)
    reset_camera_item = layout.itemAt(1)
    assert tabs_item is not None
    assert reset_camera_item is not None
    assert tabs_item.widget() is viewer.controls.tabs
    assert reset_camera_item.widget() is viewer.controls.reset_camera_button

    viewer.controls.tabs.setCurrentIndex(viewer.controls.tabs.count() - 1)
    viewer.controls.reset_camera_button.click()

    view_isometric.assert_called_once_with()
    viewer.close()


@pytest.mark.parametrize('initially_visible', [True, False])
def test_viewer_axes_follow_config_and_public_api(
    initially_visible: bool,  # ruff: ignore[boolean-type-hint-positional-argument]
) -> None:
    viewer = OrbitalViewer(config={'show_axes': initially_visible})

    assert viewer.axes_visible is initially_visible
    assert viewer.interactor.axes_visible is initially_visible
    assert viewer.controls.show_axes.isChecked() is initially_visible

    viewer.set_axes_visible(visible=not initially_visible)

    assert viewer.axes_visible is not initially_visible
    assert viewer.interactor.axes_visible is not initially_visible
    assert viewer.controls.show_axes.isChecked() is not initially_visible
    viewer.close()


def test_axes_toggle_is_alongside_molecule_visibility_controls() -> None:
    viewer = OrbitalViewer(config={'show_axes': False})
    controls = viewer.controls

    assert controls.show_axes.parentWidget() is controls.show_atoms.parentWidget()
    assert controls.show_axes.parentWidget() is controls.show_bonds.parentWidget()
    assert [checkbox.text() for checkbox in controls.appearance_tab.findChildren(QCheckBox)] == [
        'Show atoms',
        'Show bonds',
        'Show axes',
    ]

    controls.show_axes.setChecked(True)

    assert viewer.axes_visible
    assert viewer.interactor.axes_visible
    viewer.close()


def test_orbital_columns_fit_their_contents_with_padding() -> None:
    viewer = OrbitalViewer(filename=str(MOLDEN_PATH), only_molecule=False)
    table = viewer.controls.orbital_table

    assert all(table.columnWidth(column) > table.sizeHintForColumn(column) for column in range(table.columnCount()))
    viewer.close()


def test_orbital_table_displays_fractional_and_whole_occupations() -> None:
    viewer = OrbitalViewer()
    occupancies = [0.875, 1.25, 0.0, 1.0, 2.0]
    viewer.controls.set_molecular_orbitals(
        [MolecularOrbital(sym='A', energy=0.0, spin='Alpha', occ=occ) for occ in occupancies],
    )
    table = viewer.controls.orbital_table

    expected = ['0.875', '1.25', '0', '1', '2']
    assert table.rowCount() == len(expected)
    for row, label in enumerate(expected):
        item = table.item(row, 3)
        assert item is not None
        assert item.text() == label
    viewer.close()


def test_orbital_navigation_is_above_table() -> None:
    viewer = OrbitalViewer()
    layout = viewer.controls.orbitals_tab.layout()

    assert layout is not None
    navigation_item = layout.itemAt(1)
    table_item = layout.itemAt(2)
    assert navigation_item is not None
    assert table_item is not None
    navigation = navigation_item.layout()
    assert navigation is not None
    previous_item = navigation.itemAt(0)
    assert previous_item is not None
    assert previous_item.widget() is viewer.controls.previous_button
    assert table_item.widget() is viewer.controls.orbital_table
    viewer.close()


def test_control_tabs_follow_workflow_order() -> None:
    viewer = OrbitalViewer()

    assert [viewer.controls.tabs.tabText(index) for index in range(viewer.controls.tabs.count())] == [
        'Orbitals',
        'Appearance',
        'Grid',
        'Export',
    ]
    viewer.close()


def test_cartesian_grid_uses_column_headers_and_axis_row_labels() -> None:
    viewer = OrbitalViewer()
    controls = viewer.controls

    assert [label.text() for label in controls.cartesian_column_labels] == ['Min', 'Max', 'Num points']
    assert [controls.cartesian_axis_labels[axis].text() for axis in 'xyz'] == ['X', 'Y', 'Z']

    controls.grid_type.setCurrentText('cartesian')
    assert not controls.cartesian_grid.isHidden()
    assert all(not controls.cartesian_axis_labels[axis].isHidden() for axis in 'xyz')
    viewer.close()


def test_adaptive_grid_controls_show_scale_field() -> None:
    viewer = OrbitalViewer(config={'grid': {'default_type': 'adaptive', 'adaptive': {'scale': [2, 3, 4]}}})
    controls = viewer.controls

    assert controls.grid_type.currentText() == 'adaptive'
    assert not controls.cartesian_grid.isHidden()
    assert not controls.adaptive_scale.isHidden()
    assert controls.adaptive_scale.text() == '(2.0, 3.0, 4.0)'
    viewer.close()


def test_switching_to_adaptive_grid_loads_coarse_point_counts() -> None:
    viewer = OrbitalViewer()
    controls = viewer.controls

    controls.grid_type.setCurrentText('cartesian')
    assert tuple(controls.cartesian_fields[axis][2].value() for axis in 'xyz') == (100, 100, 100)

    controls.grid_type.setCurrentText('adaptive')
    assert tuple(controls.cartesian_fields[axis][2].value() for axis in 'xyz') == (20, 20, 20)
    viewer.close()


def test_applied_grid_counts_survive_settings_reload(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr('moldenViz._config_module.CUSTOM_CONFIG_PATH', tmp_path / 'config.toml')
    viewer = OrbitalViewer()
    viewer.tabulator = Mock()
    monkeypatch.setattr(viewer, '_update_mesh', Mock())
    controls = viewer.controls
    apply_grid = next(button for button in controls.grid_tab.findChildren(QPushButton) if button.text() == 'Apply grid')

    controls.grid_type.setCurrentText('spherical')
    controls.radius_points.setValue(3)
    controls.theta_points.setValue(4)
    controls.phi_points.setValue(5)
    apply_grid.click()
    for mode, counts in [('cartesian', (6, 7, 8)), ('adaptive', (9, 10, 11))]:
        controls.grid_type.setCurrentText(mode)
        for axis, count in zip('xyz', counts, strict=True):
            controls.cartesian_fields[axis][2].setValue(count)
        if mode == 'adaptive':
            controls.adaptive_scale.setText('(2, 3, 4)')
        apply_grid.click()
    viewer.save_settings()
    viewer.close()

    reloaded = OrbitalViewer()
    grid = reloaded.config.grid
    assert grid.default_type == 'adaptive'
    spherical = grid.spherical
    assert (spherical.num_r_points, spherical.num_theta_points, spherical.num_phi_points) == (3, 4, 5)
    cartesian = grid.cartesian
    assert (cartesian.num_x_points, cartesian.num_y_points, cartesian.num_z_points) == (6, 7, 8)
    adaptive = grid.adaptive
    assert (adaptive.num_x_points, adaptive.num_y_points, adaptive.num_z_points) == (9, 10, 11)
    assert adaptive.scale == (2.0, 3.0, 4.0)
    reloaded.close()


def test_appearance_control_steps_and_contour_buttons() -> None:
    viewer = OrbitalViewer()
    controls = viewer.controls

    assert controls.mo_opacity.singleStep() == pytest.approx(0.1)
    assert controls.molecule_opacity.singleStep() == pytest.approx(0.1)
    assert controls.bond_radius.singleStep() == pytest.approx(0.05)
    assert controls.contour.buttonSymbols() is QAbstractSpinBox.ButtonSymbols.NoButtons
    viewer.close()


def test_color_fields_follow_appearance_selections() -> None:
    viewer = OrbitalViewer()
    controls = viewer.controls

    controls.color_scheme.setCurrentText('coolwarm')
    assert controls.negative_color.text() == '#3b4cc0'
    assert controls.positive_color.text() == '#b40426'
    assert not controls.negative_color.isEnabled()
    assert not controls.positive_color.isEnabled()

    controls.color_scheme.setCurrentText('custom')
    assert controls.negative_color.isEnabled()
    assert controls.positive_color.isEnabled()

    controls.bond_color_type.setCurrentText('split')
    assert controls.bond_color_label.isHidden()
    assert controls.bond_color.isHidden()
    controls.bond_color_type.setCurrentText('uniform')
    assert not controls.bond_color_label.isHidden()
    assert not controls.bond_color.isHidden()
    viewer.close()


def test_background_color_presets_and_custom_field() -> None:
    viewer = OrbitalViewer()
    controls = viewer.controls

    assert controls.background_color_choice.currentData() == 'white'
    assert controls.background_color.isHidden()

    controls.background_color_choice.setCurrentText('Light gray')
    assert controls.selected_background_color == '#A0A0A0'

    controls.background_color_choice.setCurrentText('Dark gray')
    assert controls.selected_background_color == '#202124'

    controls.background_color_choice.setCurrentText('Custom')
    controls.background_color.setText('#123456')
    assert not controls.background_color.isHidden()
    assert controls.selected_background_color == '#123456'

    viewer.set_background_color('navy')
    assert controls.background_color_choice.currentText() == 'Custom'
    assert controls.background_color.text() == 'navy'
    viewer.close()


def test_export_scope_uses_descriptive_labels_and_stable_values() -> None:
    viewer = OrbitalViewer()
    scope = viewer.controls.data_scope

    assert [scope.itemText(index) for index in range(scope.count())] == [
        'current orbital',
        'all orbitals',
    ]
    assert [scope.itemData(index) for index in range(scope.count())] == ['current', 'all']

    scope.setCurrentIndex(scope.findData('all'))
    viewer.controls.data_format.setCurrentText('cube')
    assert scope.currentData() == 'current'
    viewer.close()


def test_export_buttons_warn_without_host_handler(caplog: pytest.LogCaptureFixture) -> None:
    viewer = OrbitalViewer()

    assert not viewer.has_export_handler
    with caplog.at_level(logging.WARNING, logger='moldenViz.qt'):
        viewer.controls.image_export_button.click()
    assert 'without an export_requested receiver' in caplog.text

    requests: list[tuple[str, object]] = []
    viewer.export_requested.connect(lambda kind, options: requests.append((kind, options)))
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger='moldenViz.qt'):
        viewer.controls.image_export_button.click()

    assert viewer.has_export_handler
    assert requests
    assert requests[-1][0] == 'image'
    assert 'without an export_requested receiver' not in caplog.text
    viewer.close()


def test_viewers_copy_live_settings_and_explicit_atoms(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = tmp_path / 'config.toml'
    monkeypatch.setattr('moldenViz._config_module.CUSTOM_CONFIG_PATH', path)
    path.write_text('[Atom.6]\ncolor = "123456"\n')
    source = OrbitalViewer(config={'mo': {'opacity': 0.6}})
    source.update_appearance(custom_colors=['red', 'blue'], background_color='black')
    source.update_appearance(bond_color_type='split', bond_color='purple')
    source.config.grid.adaptive.scale = (2, 3, 4)
    path.unlink()

    clone = OrbitalViewer(config=source.config)
    assert clone.interactor.background == 'black'
    assert clone.config.mo.opacity == pytest.approx(0.6)
    assert clone.config.atom_types[6].color == '123456'
    clone.config.mo.custom_colors[0] = 'green'
    clone.config.atom_types[6].color = 'abcdef'
    assert source.config.mo.custom_colors == ['red', 'blue']
    assert source.config.atom_types[6].color == '123456'
    clone.save_settings()
    reloaded = OrbitalViewer()
    assert reloaded.config.mo.custom_colors == ['green', 'blue']
    assert reloaded.config.molecule.bond.color == 'purple'
    assert reloaded.config.grid.adaptive.scale == (2, 3, 4)
    assert reloaded.config.atom_types[6].color == '123456'
    for viewer in (source, clone, reloaded):
        viewer.close()


def test_viewers_have_isolated_configuration() -> None:
    first = OrbitalViewer(config={'background_color': '#112233'})
    second = OrbitalViewer(config={'background_color': '#abcdef'})

    first.set_background_color('red')

    assert first.config.background_color == 'red'
    assert second.config.background_color == '#abcdef'
    assert first.interactor.background == 'red'
    first.close()
    second.close()


def test_deferred_molecule_input_loading() -> None:
    viewer = OrbitalViewer(config={'molecule': {'bond': {'show': False}}})
    ready_calls: list[bool] = []
    viewer.input_ready.connect(lambda: ready_calls.append(True))

    viewer.set_input(filename=str(MOLDEN_PATH), only_molecule=True)

    assert viewer.tabulator.atoms
    assert viewer.gtos_ready
    assert ready_calls == [True]
    assert not viewer.controls.tabs.isTabVisible(0)
    viewer.close()


def test_rejected_replacements_preserve_orbital_viewer() -> None:
    original = qt_module.Tabulator(filename=MOLDEN_PATH)
    axis = np.linspace(-1, 1, 5)
    original.cartesian_grid(axis, axis, axis)
    viewer = OrbitalViewer(tabulator=original)
    viewer.show_orbital(0)
    assert isinstance(viewer.interactor, NullInteractor)
    actors = viewer.interactor.actors.copy()
    assert actors

    with pytest.raises(ValueError, match='Atoms'):
        viewer.set_input(content='invalid', only_molecule=True)
    assert viewer.current_orbital_index == 0
    assert viewer.interactor.actors == actors
    assert viewer.data_export_ready

    replacement = qt_module.Tabulator(filename=MOLDEN_PATH)
    replacement.cartesian_grid(axis, axis, axis, tabulate_gtos=False)
    with pytest.raises(ValueError, match='tabulated GTOs'):
        viewer.set_input(tabulator=replacement)
    assert viewer.tabulator is original
    assert viewer.current_orbital_index == 0
    assert viewer.interactor.actors == actors
    viewer.controls.next_button.click()
    assert viewer.current_orbital_index == 1

    viewer.set_input(tabulator=replacement, only_molecule=True)
    assert viewer.tabulator is replacement
    assert viewer.current_orbital_index == -1
    assert not viewer.controls.tabs.isTabVisible(0)
    viewer.close()


def test_orbital_input_tabulation_and_selection() -> None:
    viewer = OrbitalViewer(
        filename=MOLDEN_PATH,
        config={
            'grid': {
                'spherical': {'num_r_points': 3, 'num_theta_points': 3, 'num_phi_points': 3},
            },
        },
    )
    viewer.wait_for_gtos(timeout=5)
    changes: list[int] = []
    viewer.orbital_changed.connect(changes.append)

    viewer.show_orbital(0)
    viewer.show_orbital(-1)

    assert viewer.gtos_ready
    assert changes == [0, -1]
    assert viewer.current_orbital_index == -1
    assert viewer.molecular_orbitals == tuple(viewer.tabulator.molecular_orbitals)
    assert viewer.controls.current_mo_ind == -1
    viewer.close()


def test_partial_appearance_updates_do_not_require_controls() -> None:
    viewer = OrbitalViewer(show_controls=False)
    contour = 0.25
    opacity = 0.7

    viewer.update_appearance(contour=contour, mo_opacity=opacity, background_color='#123456')

    assert viewer.config.mo.contour == pytest.approx(contour)
    assert viewer.config.mo.opacity == pytest.approx(opacity)
    assert viewer.config.molecule.opacity == pytest.approx(1.0)
    assert viewer.interactor.background == '#123456'
    assert viewer.controls.contour.value() == pytest.approx(contour)
    with pytest.raises(ValueError, match='between 0 and 1'):
        viewer.update_appearance(mo_opacity=2.0)
    with pytest.raises(ValueError, match='background_color'):
        viewer.update_appearance(contour=0.5, background_color='invalid')
    assert viewer.config.mo.contour == pytest.approx(contour)
    with pytest.raises(ValueError, match='contour'):
        viewer.config.mo.contour = -1
    assert viewer.config.mo.contour == pytest.approx(contour)
    viewer.close()


def test_dashboard_grid_convenience_methods(monkeypatch: pytest.MonkeyPatch) -> None:
    viewer = OrbitalViewer(show_controls=False)
    viewer.tabulator = Mock()
    monkeypatch.setattr(viewer, '_update_mesh', Mock())
    update_grid = Mock(wraps=viewer.update_grid)
    x_points = 3
    monkeypatch.setattr(viewer, 'update_grid', update_grid)

    viewer.set_spherical_grid(radius=4.0, radial_points=x_points, theta_points=4, phi_points=5)

    spherical_axes, spherical_type = update_grid.call_args.args
    assert spherical_type == qt_module.GridType.SPHERICAL
    np.testing.assert_allclose(spherical_axes[0], [0.0, 2.0, 4.0])
    assert tuple(map(len, spherical_axes)) == (3, 4, 5)
    assert viewer.config.grid.default_type == 'spherical'
    assert viewer.config.grid.spherical.num_r_points == x_points

    viewer.set_cartesian_grid(
        x_range=(-1.0, 1.0),
        y_range=(-2.0, 2.0),
        z_range=(-3.0, 3.0),
        x_points=x_points,
        y_points=4,
        z_points=5,
    )

    cartesian_axes, cartesian_type = update_grid.call_args.args
    assert cartesian_type == qt_module.GridType.CARTESIAN
    np.testing.assert_allclose(cartesian_axes[0], [-1.0, 0.0, 1.0])
    assert tuple(map(len, cartesian_axes)) == (3, 4, 5)
    assert viewer.config.grid.default_type == 'cartesian'
    assert viewer.config.grid.cartesian.num_x_points == x_points

    viewer.set_adaptive_grid(
        x_range=(-1.0, 1.0),
        y_range=(-2.0, 2.0),
        z_range=(-3.0, 3.0),
        x_points=x_points,
        y_points=4,
        z_points=5,
        scale=(2.0, 3.0, 4.0),
    )

    adaptive_axes, adaptive_type = update_grid.call_args.args
    assert adaptive_type == qt_module.GridType.CARTESIAN
    assert update_grid.call_args.kwargs == {'mode': 'adaptive', 'adaptive_scale': (2.0, 3.0, 4.0)}
    assert tuple(map(len, adaptive_axes)) == (3, 4, 5)
    assert viewer.controls.grid_type.currentText() == 'adaptive'
    assert viewer.controls.adaptive_scale.text() == '(2.0, 3.0, 4.0)'
    with pytest.raises(ValueError, match='minimum'):
        viewer.set_cartesian_grid(
            x_range=(1.0, -1.0),
            y_range=(-1.0, 1.0),
            z_range=(-1.0, 1.0),
            x_points=3,
            y_points=3,
            z_points=3,
        )
    viewer.close()


def test_adaptive_grid_builds_one_reusable_fine_gto_cache(tmp_path: Path) -> None:
    viewer = OrbitalViewer(
        filename=MOLDEN_PATH,
        config={
            'grid': {
                'default_type': 'adaptive',
                'adaptive': {
                    'num_x_points': 5,
                    'num_y_points': 5,
                    'num_z_points': 5,
                    'scale': 1.5,
                },
            },
        },
    )

    viewer.wait_for_gtos(timeout=5)
    assert not viewer.gtos_ready
    assert viewer.controls.data_export_button.isEnabled()
    destination = tmp_path / 'coarse.vtk'
    viewer.export_data(destination, file_format='vtk', scope='all')
    assert pytest.importorskip('pyvista').read(destination).dimensions == (5, 5, 5)
    coarse_gtos = viewer.tabulator.gtos.copy()
    viewer.wait_for_adaptive_grid(timeout=10)

    assert viewer.gtos_ready
    assert viewer._adaptive_gtos is not None  # ruff:ignore[private-member-access]
    assert viewer._adaptive_gtos.shape[0] == viewer._adaptive_mesh.n_points  # ruff:ignore[private-member-access]
    np.testing.assert_array_equal(viewer.tabulator.gtos, coarse_gtos)
    viewer.close()


def test_grid_update_requires_input() -> None:
    viewer = OrbitalViewer(show_controls=False)

    with pytest.raises(RuntimeError, match='Load input'):
        viewer.set_spherical_grid(radius=4.0, radial_points=3, theta_points=4, phi_points=5)

    viewer.close()


def test_set_input_rejects_closed_viewer() -> None:
    viewer = OrbitalViewer()
    viewer.close()

    with pytest.raises(RuntimeError, match='closed'):
        viewer.set_input(filename=str(MOLDEN_PATH), only_molecule=True)


def test_viewer_accepts_complete_content() -> None:
    viewer = OrbitalViewer(content=MOLDEN_PATH.read_text(encoding='utf-8'), only_molecule=True)

    assert viewer.tabulator.atoms
    assert viewer.gtos_ready
    viewer.close()


def test_viewer_rejects_conflicting_inputs() -> None:
    with pytest.raises(ValueError, match='Exactly one'):
        OrbitalViewer(filename=MOLDEN_PATH, content='contents')


def test_viewer_rejects_input_with_tabulator() -> None:
    tabulator = qt_module.Tabulator(filename=MOLDEN_PATH, only_molecule=True)

    with pytest.raises(ValueError, match='must not be provided'):
        OrbitalViewer(filename=MOLDEN_PATH, tabulator=tabulator)


def test_close_releases_interactor_once() -> None:
    viewer = OrbitalViewer()
    interactor = viewer.interactor

    viewer.close()
    viewer.close()

    assert interactor.closed_count == 1


def test_errors_are_emitted_without_dialogs() -> None:
    viewer = OrbitalViewer()
    errors: list[tuple[str, object]] = []
    viewer.error_occurred.connect(lambda title, exc: errors.append((title, exc)))

    viewer.report_error('Example failure', ValueError('bad input'))

    assert errors
    assert errors[0][0] == 'Example failure'
    assert isinstance(errors[0][1], ValueError)
    viewer.close()


def test_exports_use_explicit_paths(tmp_path: Path) -> None:
    viewer = OrbitalViewer(
        filename=MOLDEN_PATH,
        config={
            'grid': {
                'spherical': {'num_r_points': 3, 'num_theta_points': 3, 'num_phi_points': 3},
            },
        },
        show_controls=False,
    )
    viewer.wait_for_gtos(timeout=5)
    viewer.show_orbital(0)
    viewer.tabulator = Mock()

    viewer.export_data(tmp_path / 'orbital', file_format='vtk', scope='current')
    viewer.export_image(tmp_path / 'scene', file_format='png', transparent=True)

    viewer.tabulator.export.assert_called_once_with(tmp_path / 'orbital.vtk', mo_index=0)
    assert viewer.interactor.saved_screenshot == (tmp_path / 'scene.png', True)
    viewer.close()


@pytest.mark.parametrize('fail', [False, True])
def test_export_waits_for_grid_completion(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, fail: bool) -> None:
    pv = pytest.importorskip('pyvista')
    callbacks: Queue[Callable[[], None]] = Queue()
    monkeypatch.setattr(qt_module._CompletionDispatcher, 'dispatch', Mock(side_effect=callbacks.put))  # ruff:ignore[private-member-access]
    show_error = Mock()
    monkeypatch.setattr(Plotter, '_show_error', show_error)
    tabulator = qt_module.Tabulator(filename=MOLDEN_PATH)
    axis = np.linspace(-1, 1, 2)
    tabulator.cartesian_grid(axis, axis, axis)
    window = Plotter(tabulator=tabulator)
    viewer = window.viewer
    action = next(a for a in window.findChildren(QAction) if a.text() == 'Orbital data…')
    if fail:
        monkeypatch.setattr(tabulator, 'compute_gtos', Mock(side_effect=RuntimeError('grid failed')))
    axis = np.linspace(-1, 1, 5)
    viewer.update_grid((axis, axis, axis), qt_module.GridType.CARTESIAN)
    complete = callbacks.get(timeout=5)

    destination = tmp_path / 'orbitals.vtk'
    assert not action.isEnabled()
    assert not viewer.controls.data_export_button.isEnabled()
    assert viewer.controls.image_export_button.isEnabled()
    with pytest.raises(RuntimeError, match='structured grid'):
        viewer.export_data(destination, file_format='vtk', scope='all')
    assert not destination.exists()

    complete()
    assert show_error.called == fail
    assert action.isEnabled()
    assert viewer.controls.data_export_button.isEnabled()
    viewer.export_data(destination, file_format='vtk', scope='all')
    assert pv.read(destination).dimensions == ((2, 2, 2) if fail else (5, 5, 5))
    window.close()


def test_cube_export_rejects_all_orbitals(tmp_path: Path) -> None:
    viewer = OrbitalViewer()
    viewer.tabulator = Mock()

    with pytest.raises(ValueError, match='only supports one'):
        viewer.export_data(tmp_path / 'all.cube', file_format='cube', scope='all')

    viewer.close()


def test_plotter_returns_inside_existing_application() -> None:
    window = Plotter(filename=str(MOLDEN_PATH), only_molecule=True)

    assert window.viewer.isVisible()
    assert not window._owns_application  # ruff: ignore[private-member-access]
    window.close()


def test_plotter_rejects_removed_positional_input() -> None:
    with pytest.raises(TypeError):
        Plotter(str(MOLDEN_PATH))  # type: ignore[misc]


def test_plotter_rejects_conflicting_inputs() -> None:
    with pytest.raises(ValueError, match='Exactly one'):
        Plotter(filename=MOLDEN_PATH, content='contents')


def test_plotter_menus_follow_reordered_tabs_and_export_values(monkeypatch: pytest.MonkeyPatch) -> None:
    window = Plotter(filename=str(MOLDEN_PATH), only_molecule=True)
    actions = {action.text(): action for action in window.findChildren(QAction)}
    assert 'Reset camera' not in actions
    assert 'Clear orbital' not in actions
    assert 'View' not in {action.text() for action in window.menuBar().actions()}

    actions['Grid'].setEnabled(True)
    actions['Grid'].trigger()
    assert window.viewer.controls.tabs.currentWidget() is window.viewer.controls.grid_tab
    actions['Appearance'].trigger()
    assert window.viewer.controls.tabs.currentWidget() is window.viewer.controls.appearance_tab

    window.viewer.controls.data_scope.setCurrentIndex(window.viewer.controls.data_scope.findData('all'))
    handle_export_request = Mock()
    monkeypatch.setattr(window, '_handle_export_request', handle_export_request)
    actions['Orbital data…'].setEnabled(True)
    actions['Orbital data…'].trigger()

    assert handle_export_request.call_args.args[1]['scope'] == 'all'
    window.close()


def test_plotter_view_menu_omits_axes_toggle() -> None:
    window = Plotter(filename=str(MOLDEN_PATH), only_molecule=True)

    assert 'Show axes' not in {action.text() for action in window.findChildren(QAction)}
    window.close()


def test_plotter_owns_event_loop_when_it_creates_application() -> None:
    script = f"""
from PySide6.QtCore import QTimer
from moldenViz.plotter import Plotter
from moldenViz.testing import without_rendering

original_initialize = Plotter._initialize_viewer
def initialize_then_close(window, *args, **kwargs):
    assert window.isVisible()
    assert window.centralWidget().objectName() == 'moldenVizLoadingPlaceholder'
    original_initialize(window, *args, **kwargs)
    QTimer.singleShot(0, window.close)
Plotter._initialize_viewer = initialize_then_close
with without_rendering():
    window = Plotter(filename={str(MOLDEN_PATH)!r}, only_molecule=True)
assert window._owns_application
assert window.viewer is not None
"""
    environment = os.environ.copy()
    environment['QT_QPA_PLATFORM'] = 'offscreen'
    subprocess.run([sys.executable, '-c', script], check=True, env=environment)


def test_offscreen_viewer_fails_cleanly_without_testing_context() -> None:
    script = """
from PySide6.QtWidgets import QApplication
from moldenViz.qt import OrbitalViewer

application = QApplication([])
try:
    OrbitalViewer()
except RuntimeError as exc:
    assert 'without_rendering' in str(exc)
else:
    raise AssertionError('Expected the offscreen safety guard')
"""
    environment = os.environ.copy()
    environment['QT_QPA_PLATFORM'] = 'offscreen'

    result = subprocess.run([sys.executable, '-c', script], env=environment, check=False)

    assert result.returncode == 0


def test_qt_gui_import_path_does_not_load_tkinter() -> None:
    assert 'tkinter' not in sys.modules
