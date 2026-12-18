from importlib.resources import files
from pathlib import Path

import numpy as np
import pytest
import pyvista

from f4enix.input.ww_gvr.cli import Menu
from f4enix.input.ww_gvr.models import ParticleType
from f4enix.input.ww_gvr.weight_window import WW

RESOURCES = files("tests.test_ww_gvr.resources")


def test_cli_gvr_parameters(monkeypatch):
    monkeypatch.setattr(Menu, "_main_menu_loop", lambda self: None)
    answers = iter([str(RESOURCES.joinpath("meshtally_cart")), "7", "0.5"])
    monkeypatch.setattr("builtins.input", lambda prompt: next(answers))
    menu = Menu()
    menu._handle_gvr()
    values = menu.weight_windows["meshtally_cart"].values[ParticleType.NEUTRON]
    assert values[100.0].max() == pytest.approx(0.5)


def test_cartesian_ww_bounds():
    ww = WW.load_from_ww_file(RESOURCES.joinpath("ww_simple_cart"))
    assert ww.geometry._grid.bounds == pytest.approx((-15, 15, -15, 16, -15, 20))


def test_cylindrical_gvr_directions():
    ww = WW.create_gvr_from_meshtally_file(RESOURCES.joinpath("meshtal_cyl"))
    grid = ww.geometry._grid
    # At zero angle, radius increases along +Z and height along +X.
    np.testing.assert_allclose(grid.points[3], [-50, -50, 0], atol=1e-10)
    np.testing.assert_allclose(grid.points[-1], [0, -50, 0], atol=1e-10)


def test_replace_ww_data_in_vtk(tmp_path):
    ww = WW.load_from_ww_file(RESOURCES.joinpath("ww_complex_cart"))
    ww.remove_particle()
    assert not any("PHOTON" in name for name in ww.geometry._grid.array_names)
    values = np.ones((1, 3, 7))
    ww.values = {ParticleType.NEUTRON: {0.001: values, 0.002: values * 2}}
    ww.export_as_vtk(tmp_path / "small.vts")
    arrays = pyvista.read(tmp_path / "small.vts").cell_data
    assert len(arrays) == 5
    assert sorted(arrays[name][0] for name in arrays if name.startswith("WW")) == [1, 2]


def test_read_fmesh_and_export_cartesian_has_correct_parameters(tmpdir):
    ww = WW.create_gvr_from_meshtally_file(
        Path("tests") / "test_ww_gvr" / "resources" / "meshtal_complex_cart"
    )
    ww.export_as_vtk(tmpdir / "test.vts")
    mesh = pyvista.read(tmpdir / "test.vts")
    assert mesh is not None
    assert mesh.bounds == pytest.approx((-200.0, 200.0, -250.0, 300.0, -200.0, 100.0))


def test_write_multi_particle_ww_has_no_blank_line_between_particles(tmpdir):
    """Regression test: no blank line should appear between particle sections."""
    gvr = WW.create_gvr_from_meshtally_file(
        Path("tests") / "test_ww_gvr" / "resources" / "meshtal_cyl"
    )
    gvr.add_particle(norm=1.0, soft=1.0)
    ww_path = tmpdir / "test.ww"
    gvr.write_to_ww_file(ww_path)

    content = Path(ww_path).read_text()
    assert "\n\n" not in content, (
        "Blank line found in WW file (likely between particle sections)"
    )
