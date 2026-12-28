"""Unit tests for the configuration save functionality."""
# ruff:file-ignore[private-member-access]

import importlib
from pathlib import Path

import pytest
import toml

pytest.importorskip('pydantic')
config_module = importlib.import_module('moldenViz._config_module')

BACKGROUND_COLOR = 'black'
MO_CONTOUR = 0.2
MO_OPACITY = 0.5
GRID_MIN_RADIUS = 10
BOND_MAX_LENGTH = 5.0


def test_save_current_config_creates_file(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Test that _save_current_config creates the config file."""
    # Temporarily change the CUSTOM_CONFIG_PATH to a temp directory
    test_config_dir = tmp_path / '.config' / 'moldenViz'
    test_config_dir.mkdir(parents=True, exist_ok=True)
    test_config_path = test_config_dir / 'config.toml'
    monkeypatch.setattr(config_module, 'CUSTOM_CONFIG_PATH', test_config_path)

    # Create a config instance
    config = config_module.Config()

    # Save the config
    config._save_current_config()

    # Verify the file was created
    assert test_config_path.exists()
    assert 'Atom' not in toml.loads(test_config_path.read_text())


def test_save_preserves_partial_atom_overrides(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep explicit atom properties while saving an unrelated appearance change."""
    path = tmp_path / 'config.toml'
    monkeypatch.setattr(config_module, 'CUSTOM_CONFIG_PATH', path)
    defaults = config_module.Config().atom_types
    overrides = {'6': {'color': '123456'}, '8': {'radius': 0.75}}
    path.write_text(toml.dumps({'Atom': overrides}))

    config = config_module.Config()
    config.config.background_color = BACKGROUND_COLOR
    config._save_current_config()

    assert toml.loads(path.read_text())['Atom'] == overrides
    reloaded = config_module.Config()
    assert reloaded.config.background_color == BACKGROUND_COLOR
    assert reloaded.atom_types[6].color == overrides['6']['color']
    assert reloaded.atom_types[6].radius == defaults[6].radius
    assert reloaded.atom_types[8].radius == overrides['8']['radius']
    assert reloaded.atom_types[8].color == defaults[8].color
    assert reloaded.atom_types[1] == defaults[1]


def test_save_current_config_preserves_values(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Test that _save_current_config correctly saves all configuration values."""
    # Temporarily change the CUSTOM_CONFIG_PATH to a temp directory
    test_config_dir = tmp_path / '.config' / 'moldenViz'
    test_config_dir.mkdir(parents=True, exist_ok=True)
    test_config_path = test_config_dir / 'config.toml'
    monkeypatch.setattr(config_module, 'CUSTOM_CONFIG_PATH', test_config_path)

    # Create a config instance
    config = config_module.Config()

    # Modify some values
    config.config.background_color = BACKGROUND_COLOR
    config.config.show_axes = False
    config.config.mo.contour = MO_CONTOUR
    config.config.mo.opacity = MO_OPACITY
    config.config.grid.min_radius = GRID_MIN_RADIUS
    config.config.grid.default_type = 'adaptive'
    config.config.grid.adaptive.scale = (1.5, 2.0, 3.0)
    config.config.molecule.bond.max_length = BOND_MAX_LENGTH

    # Save the config
    config._save_current_config()

    # Load and verify the saved config
    with test_config_path.open('r') as f:
        saved_config = toml.load(f)

    assert saved_config['background_color'] == BACKGROUND_COLOR
    assert saved_config['show_axes'] is False
    assert saved_config['MO']['contour'] == MO_CONTOUR
    assert saved_config['MO']['opacity'] == MO_OPACITY
    assert saved_config['grid']['min_radius'] == GRID_MIN_RADIUS
    assert saved_config['grid']['default_type'] == 'adaptive'
    assert saved_config['grid']['adaptive']['scale'] == [1.5, 2.0, 3.0]
    assert saved_config['molecule']['bond']['max_length'] == BOND_MAX_LENGTH


def test_save_current_config_with_custom_colors(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Test that _save_current_config correctly saves custom MO colors."""
    # Temporarily change the CUSTOM_CONFIG_PATH to a temp directory
    test_config_dir = tmp_path / '.config' / 'moldenViz'
    test_config_dir.mkdir(parents=True, exist_ok=True)
    test_config_path = test_config_dir / 'config.toml'
    monkeypatch.setattr(config_module, 'CUSTOM_CONFIG_PATH', test_config_path)

    # Create a config instance
    config = config_module.Config()

    # Set custom colors
    config.config.mo.custom_colors = ['blue', 'red']

    # Save the config
    config._save_current_config()

    # Load and verify the saved config
    with test_config_path.open('r') as f:
        saved_config = toml.load(f)

    assert saved_config['MO']['custom_colors'] == ['blue', 'red']


def test_save_current_config_without_custom_colors(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Test that _save_current_config doesn't include custom_colors when None."""
    # Temporarily change the CUSTOM_CONFIG_PATH to a temp directory
    test_config_dir = tmp_path / '.config' / 'moldenViz'
    test_config_dir.mkdir(parents=True, exist_ok=True)
    test_config_path = test_config_dir / 'config.toml'
    monkeypatch.setattr(config_module, 'CUSTOM_CONFIG_PATH', test_config_path)

    # Create a config instance
    config = config_module.Config()

    # Ensure custom_colors is None
    config.config.mo.custom_colors = None

    # Save the config
    config._save_current_config()

    # Load and verify the saved config
    with test_config_path.open('r') as f:
        saved_config = toml.load(f)

    assert 'custom_colors' not in saved_config['MO']
