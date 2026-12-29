"""Standalone Qt window for the embeddable orbital viewer."""

from __future__ import annotations

import logging
import sys
from collections.abc import Mapping
from functools import partial
from typing import TYPE_CHECKING, Any, cast

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QAction, QCloseEvent
from PySide6.QtWidgets import (
    QApplication,
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QVBoxLayout,
    QWidget,
)

from .parser import _validate_molden_input
from .qt import OrbitalViewer
from .qt.export import export_data_dialog, export_image_dialog

if TYPE_CHECKING:
    from concurrent.futures import Future
    from os import PathLike

    from ._config_module import Config, MainConfig
    from .qt.workers import _GTOResult
    from .tabulator import Tabulator

logger = logging.getLogger(__name__)

__all__ = ['Plotter']

# Qt does not retain an unparented top-level Python wrapper. Keep windows made
# inside an existing application alive until Qt emits ``destroyed``.
_OPEN_WINDOWS: set[Plotter] = set()
_LOADING_DELAY_MS = 50


class Plotter(QMainWindow):
    """Free-floating Qt window containing an :class:`OrbitalViewer`.

    If no :class:`QApplication` exists, ``Plotter`` creates one and blocks in
    its event loop until the window closes. Inside an existing Qt application,
    construction returns immediately and the host keeps ownership of the loop.

    Parameters
    ----------
    filename : str | os.PathLike[str] | None, optional
        Path to the Molden file. Required when neither ``content`` nor
        ``tabulator`` is provided.
    content : str | None, optional
        Complete contents of a Molden file. Required when neither ``filename``
        nor ``tabulator`` is provided.
    only_molecule : bool, optional
        Skip molecular-orbital parsing and controls.
    tabulator : Tabulator, optional
        Existing structured-grid tabulator with cached GTO values.
    config : Config | MainConfig | Mapping, optional
        Per-window configuration overrides.
    parent : QWidget, optional
        Optional Qt parent for the free-floating window.
    """

    def __init__(
        self,
        *,
        filename: str | PathLike[str] | None = None,
        content: str | None = None,
        only_molecule: bool = False,
        tabulator: Tabulator | None = None,
        config: Config | MainConfig | Mapping[str, Any] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        if tabulator is not None:
            if filename is not None or content is not None:
                raise ValueError('filename and content must not be provided with tabulator.')
        else:
            _validate_molden_input(filename, content)

        application = QApplication.instance()
        self._owns_application = application is None
        if application is None:
            application = QApplication(sys.argv[:1])
        elif not application.inherits('QApplication'):
            raise RuntimeError('Plotter requires QApplication, but a non-GUI QCoreApplication already exists.')
        self._application = cast(QApplication, application)

        super().__init__(parent)
        self.setWindowTitle('moldenViz')
        self.resize(1200, 760)
        self._closing = False
        self.viewer: OrbitalViewer
        _OPEN_WINDOWS.add(self)
        self.destroyed.connect(lambda: _OPEN_WINDOWS.discard(self))

        if self._owns_application:
            self.setCentralWidget(self._create_loading_placeholder())
            self.show()
            initialize = partial(
                self._initialize_owned_viewer,
                filename=filename,
                content=content,
                only_molecule=only_molecule,
                tabulator=tabulator,
                config=config,
            )
            QTimer.singleShot(_LOADING_DELAY_MS, initialize)
            self._application.exec()
        else:
            self._initialize_viewer(
                filename=filename,
                content=content,
                only_molecule=only_molecule,
                tabulator=tabulator,
                config=config,
            )
            self.show()

    def _create_loading_placeholder(self) -> QWidget:
        """Build the lightweight view shown before VTK initialization.

        Returns
        -------
        QWidget
            Loading label and indeterminate progress indicator.
        """
        placeholder = QWidget(self)
        placeholder.setObjectName('moldenVizLoadingPlaceholder')
        layout = QVBoxLayout(placeholder)
        layout.addStretch()
        label = QLabel('Loading molecular viewer…', placeholder)
        label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(label)
        progress = QProgressBar(placeholder)
        progress.setRange(0, 0)
        progress.setTextVisible(False)
        progress.setFixedWidth(320)
        layout.addWidget(progress, alignment=Qt.AlignmentFlag.AlignCenter)
        layout.addStretch()
        return placeholder

    def _initialize_owned_viewer(
        self,
        *,
        filename: str | PathLike[str] | None,
        content: str | None,
        only_molecule: bool,
        tabulator: Tabulator | None,
        config: Config | MainConfig | Mapping[str, Any] | None,
    ) -> None:
        """Initialize a standalone viewer and report startup failures in Qt."""
        if self._closing:
            return
        try:
            self._initialize_viewer(
                filename=filename,
                content=content,
                only_molecule=only_molecule,
                tabulator=tabulator,
                config=config,
            )
        except Exception as exc:
            logger.exception('Unable to initialize the molecular viewer.')
            self._show_error('Unable to launch moldenViz', exc)
            self.close()

    def _initialize_viewer(
        self,
        *,
        filename: str | PathLike[str] | None,
        content: str | None,
        only_molecule: bool,
        tabulator: Tabulator | None,
        config: Config | MainConfig | Mapping[str, Any] | None,
    ) -> None:
        """Construct the viewer and replace any loading placeholder."""
        self.viewer = OrbitalViewer(
            filename=filename,
            content=content,
            only_molecule=only_molecule,
            tabulator=tabulator,
            config=config,
            parent=self,
        )
        self.setCentralWidget(self.viewer)
        self._pv_plotter = self.viewer.interactor
        self.viewer.error_occurred.connect(self._show_error)
        self.viewer.export_requested.connect(self._handle_export_request)
        self._build_menus(only_molecule=only_molecule)

    @property
    def tabulator(self) -> Tabulator:
        """Tabulator used by the contained viewer."""
        return self.viewer.tabulator

    @property
    def _gto_future(self) -> Future[_GTOResult] | None:
        """Compatibility view of pending GTO computation."""
        return self.viewer._gto_future  # ruff:ignore[private-member-access]

    def _build_menus(self, *, only_molecule: bool) -> None:
        settings_menu = self.menuBar().addMenu('Settings')
        appearance_tab = self.viewer.controls.tabs.indexOf(self.viewer.controls.appearance_tab)
        settings_tabs = (
            ('Grid', self.viewer.controls.tabs.indexOf(self.viewer.controls.grid_tab)),
            ('Appearance', appearance_tab),
        )
        for label, tab_index in settings_tabs:
            action = QAction(label, self)
            action.setEnabled(not only_molecule or tab_index == appearance_tab)
            action.triggered.connect(
                lambda _checked=False, index=tab_index: self.viewer.controls.tabs.setCurrentIndex(index),
            )
            settings_menu.addAction(action)
        save_action = QAction('Save settings', self)
        save_action.triggered.connect(self._save_settings)
        settings_menu.addAction(save_action)

        export_menu = self.menuBar().addMenu('Export')
        data_action = QAction('Orbital data…', self)

        def update_data_action() -> None:
            data_action.setEnabled(self.viewer.data_export_ready)

        update_data_action()
        self.viewer.loading_changed.connect(update_data_action)
        self.viewer.input_ready.connect(update_data_action)
        data_action.triggered.connect(
            lambda: self._handle_export_request(
                'data',
                {
                    'format': self.viewer.controls.data_format.currentText(),
                    'scope': self.viewer.controls.data_scope.currentData(),
                },
            ),
        )
        export_menu.addAction(data_action)
        image_action = QAction('Image…', self)
        image_action.triggered.connect(
            lambda: self._handle_export_request(
                'image',
                {
                    'format': self.viewer.controls.image_format.currentText(),
                    'transparent': self.viewer.controls.transparent_background.isChecked(),
                },
            ),
        )
        export_menu.addAction(image_action)

    def _save_settings(self) -> None:
        try:
            self.viewer.save_settings()
        except OSError as exc:
            self._show_error('Saving settings failed', exc)
        else:
            QMessageBox.information(self, 'Settings saved', 'Configuration saved successfully.')

    def _handle_export_request(self, kind: str, options: object) -> None:
        values = dict(options) if isinstance(options, Mapping) else {}
        if kind == 'data':
            self._export_data(values)
        elif kind == 'image':
            self._export_image(values)
        else:
            self._show_error('Export failed', ValueError(f'Unknown export kind: {kind}'))

    def _export_data(self, options: Mapping[str, Any]) -> None:
        export_data_dialog(self, self.viewer, options, self._show_error)

    def _export_image(self, options: Mapping[str, Any]) -> None:
        export_image_dialog(self, self.viewer, options, self._show_error)

    def _show_error(self, title: str, exc: object) -> None:
        QMessageBox.critical(self, title, str(exc))

    def show_orbital(self, index: int) -> None:
        """Delegate orbital selection to the contained viewer."""
        self.viewer.show_orbital(index)

    def plot_orbital(self, index: int) -> None:
        """Compatibility alias for :meth:`show_orbital`."""
        self.viewer.show_orbital(index)

    def wait_for_gtos(self, timeout: float | None = None) -> None:
        """Wait for background GTO tabulation."""
        self.viewer.wait_for_gtos(timeout)

    def toggle_molecule(self) -> None:
        """Toggle all molecule actors."""
        self.viewer.toggle_molecule()

    def toggle_atoms(self) -> None:
        """Toggle atom actors."""
        self.viewer.toggle_atoms()

    def toggle_bonds(self) -> None:
        """Toggle bond actors."""
        self.viewer.toggle_bonds()

    def is_molecule_visible(self) -> bool:
        """Return whether molecule actors are visible.

        Returns
        -------
        bool
            Whether at least one molecule actor is visible.
        """
        return self.viewer.is_molecule_visible()

    def are_atoms_visible(self) -> bool:
        """Return whether atom actors are visible.

        Returns
        -------
        bool
            Whether at least one atom actor is visible.
        """
        return self.viewer.are_atoms_visible()

    def are_bonds_visible(self) -> bool:
        """Return whether bond actors are visible.

        Returns
        -------
        bool
            Whether at least one bond actor is visible.
        """
        return self.viewer.are_bonds_visible()

    def closeEvent(self, event: QCloseEvent) -> None:  # ruff: ignore[invalid-function-name]
        """Close VTK resources before the top-level Qt window is destroyed."""
        self._closing = True
        viewer = getattr(self, 'viewer', None)
        if viewer is not None:
            viewer.close()
        _OPEN_WINDOWS.discard(self)
        event.accept()
