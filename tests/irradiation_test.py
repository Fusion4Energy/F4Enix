import math
from importlib.resources import as_file, files

import pytest

from f4enix.core.irradiation import (
    TIME_UNITS,
    IrradiationScenario,
    Nuclide,
    Pulse,
    TCF_Computer,
    _process_irr_line,
)
from f4enix.input.d1suned import IrradiationFile
from tests.resources import irradiation

# ruff: noqa: PLR2004

RES = files(irradiation)


class TestNuclide:
    @pytest.mark.parametrize(
        "symbol, mass, zaid", [("Fe", 56, 26056), ("Sm", 0, 62000)]
    )
    def test_equivalent_identifiers(self, symbol, mass, zaid):
        nuclide = Nuclide(element=symbol, isotope=mass)
        assert nuclide.zaid == zaid
        assert nuclide == Nuclide(zaid)
        assert nuclide == Nuclide.from_formula(symbol + (str(mass) if mass else ""))

    def test_incomplete_identifier(self):
        with pytest.raises(ValueError, match="ZAID"):
            Nuclide(element="Fe")

    def test_from_formula_basic(self):
        n = Nuclide.from_formula("Li3")
        assert n.zaid == 3003
        assert not n.metastable
        assert not n.IRS_active
        assert n.lib is None

    def test_from_formula_complex(self):
        n = Nuclide.from_formula("irsLi3m.99c")
        assert n.zaid == 3003
        assert n.metastable
        assert n.IRS_active
        assert n.lib == "99c"

    def test_from_int_string_basic(self):
        n = Nuclide.from_int_string("3003")
        assert n.zaid == 3003
        assert not n.metastable
        assert not n.IRS_active
        assert n.lib is None

    def test_from_int_string_complex(self):
        n = Nuclide.from_int_string("9993003900.99c")
        assert n.zaid == 3003
        assert n.metastable
        assert n.IRS_active
        assert n.lib == "99c"

    def test_write_to_formula(self):
        n = Nuclide(3003, metastable=True, IRS_active=True, lib="99c")
        formula = n.write_to_formula()
        assert formula == "irsLi3m.99c"

    def test_write_to_int_string(self):
        n = Nuclide(3003, metastable=True, IRS_active=True, lib="99c")
        int_string = n.write_to_int_string()
        assert int_string == "9993003900.99c"

    def test_from_isotope_element(self):
        zaid = Nuclide(element="U", isotope=235)
        assert zaid.write_to_formula() == "U235"


class TestIrradiationScenario:
    @pytest.mark.parametrize(
        "body", ["(\n1 s 1", "(\n1 s 1\nCOOLING\n0 s", "1 s", ") * 3"]
    )
    def test_reject_truncated_sequence(self, tmp_path, body):
        path = tmp_path / "invalid.irr"
        path.write_text(f"IRRADIATION\n{body}")
        with pytest.raises(ValueError, match="block|pulse"):
            IrradiationScenario.from_ascii(path)

    def test_ascii_preserves_precision_and_custom_labels(self, tmp_path):
        path = tmp_path / "scenario.irr"
        path.write_text(
            "IRRADIATION\n(\n1.23456789 s 123456789\n) * 2\n"
            "COOLING\n3600 s 2h\n12345678.9 s custom label\n"
        )
        scenario = IrradiationScenario.from_ascii(path)
        scenario.to_ascii(path)
        loaded = IrradiationScenario.from_ascii(path)
        assert loaded.pulses == [Pulse(1.23456789, 123456789)] * 2
        assert loaded.cooling_labels == ["2h", "custom label"]
        assert loaded.cooling_times == scenario.cooling_times

    def test_from_fispact(self):
        with as_file(RES.joinpath("inp_fispact.i")) as fisp_file:
            irr_scenario = IrradiationScenario.from_fispact(fisp_file)

        assert irr_scenario.pulses[-1].time == 400
        assert irr_scenario.pulses[-1].intensity == 0

    def test_from_legacy_d1stime(self):
        with as_file(RES.joinpath("inp_d1stime")) as d1s_file:
            irr_scenario = IrradiationScenario.from_legacy_d1stime(d1s_file)

        assert len(irr_scenario.pulses) == 62

    def test_get_collapsed_table(self):
        scenario = IrradiationScenario(
            (
                [
                    Pulse(2, 2.68, TIME_UNITS.YEAR),
                    Pulse(10, 20.6, TIME_UNITS.YEAR),
                    Pulse(0.667, 0, TIME_UNITS.YEAR),
                    Pulse(1.325, 41.5, TIME_UNITS.YEAR),
                ]
                + [Pulse(3290, 0), Pulse(400, 500)] * 17
                + [Pulse(3290, 0), Pulse(400, 700)] * 3
                + [Pulse(2, 2.68, TIME_UNITS.YEAR)]
            ),
        )
        table = scenario.get_collapsed_table()
        assert len(table) == 9
        assert table.reset_index().iloc[4]["Repetition"] == 17
        assert table.reset_index().iloc[6]["Repetition"] == 3

        scenario = IrradiationScenario(
            ([Pulse(3290, 0), Pulse(400, 500)] + [Pulse(3290, 0)] * 3),
        )
        table = scenario.get_collapsed_table()
        assert len(table) == 3

    def test_to_from_ascii(self, tmp_path):
        pulses = [Pulse(1, 1e10, TIME_UNITS.DAY), Pulse(2, 0, TIME_UNITS.DAY)] * 4 + [
            Pulse(1, 1e11, TIME_UNITS.HOUR)
        ]
        scenario = IrradiationScenario(pulses, name="test_scenario")
        scenario.set_cooling_times(
            [(1, TIME_UNITS.HOUR), (1, TIME_UNITS.DAY), (1, TIME_UNITS.YEAR)]
        )

        out_path = tmp_path / "test.irr"
        scenario.to_ascii(out_path)
        loaded = IrradiationScenario.from_ascii(out_path)

        assert loaded.name == "test_scenario"
        assert len(loaded.pulses) == len(scenario.pulses)
        for orig, read in zip(scenario.pulses, loaded.pulses):
            assert pytest.approx(orig.time) == read.time
            assert pytest.approx(orig.intensity) == read.intensity
            assert orig.unit == read.unit
        assert len(loaded.cooling_times) == len(scenario.cooling_times)
        for orig, read in zip(scenario.cooling_times, loaded.cooling_times):
            assert pytest.approx(orig.time) == read.time
        assert loaded.cooling_labels == scenario.cooling_labels

    def test_to_from_ascii_two_same_rep_blocks(self, tmp_path):
        # Two separate repeated blocks that happen to share the same multiplier;
        # the writer must not merge them into one block.
        p1 = Pulse(1, 0.0, TIME_UNITS.SECOND)
        p2 = Pulse(2, 1e10, TIME_UNITS.SECOND)
        p3 = Pulse(3, 2e10, TIME_UNITS.SECOND)
        pulses = [p1] * 3 + [p2, p3] * 3
        scenario = IrradiationScenario(pulses)

        out_path = tmp_path / "rep.irr"
        scenario.to_ascii(out_path)
        loaded = IrradiationScenario.from_ascii(out_path)

        assert len(loaded.pulses) == 9
        for orig, read in zip(scenario.pulses, loaded.pulses):
            assert pytest.approx(orig.time) == read.time
            assert pytest.approx(orig.intensity) == read.intensity

    def test_from_ascii_no_name_default_cooling(self, tmp_path):
        # Minimal file: no NAME, no COOLING section → name is None, one 0s cooling
        content = "IRRADIATION\n  1  h  1e10\n  2  h  0\n"
        out_path = tmp_path / "minimal.irr"
        out_path.write_text(content)
        loaded = IrradiationScenario.from_ascii(out_path)

        assert loaded.name is None
        assert len(loaded.pulses) == 2
        assert pytest.approx(loaded.pulses[0].time) == 3600.0
        assert len(loaded.cooling_times) == 1
        assert loaded.cooling_times[0].time == 0.0


class TestTFC_Computer:
    def test_half_life_ignores_library_and_irs(self):
        computer = TCF_Computer()
        assert computer.get_half_life(Nuclide.from_formula("irsCo60m.99c")) == 628.02

    def test_short_pulse_long_half_life(self):
        computer = TCF_Computer()
        nuclide = Nuclide.from_formula("U238")
        scenario = IrradiationScenario([Pulse(1, 1)])
        result = computer.compute_correction_factors(scenario, [nuclide])
        assert result[0, 0] == pytest.approx(computer.get_lambda(nuclide), abs=0)

    def test_get_lambda(self):
        tcf_computer = TCF_Computer()
        decay_constant = tcf_computer.get_lambda(Nuclide.from_formula("Co60m"))
        assert pytest.approx(decay_constant) == math.log(2) / 628.02

        assert tcf_computer.get_lambda(Nuclide.from_formula("H1")) == 0.0

    def test_compute_correction_factors(self):
        # test en masse all the correction factors of 93c
        with as_file(RES.joinpath("irrad_93c.txt")) as infile:
            irr_file = IrradiationFile.from_text(infile)

        # read the irr scenario
        with as_file(RES.joinpath("irrad_d1stime.i")) as file:
            irr_scenario = IrradiationScenario.from_legacy_d1stime(file)

        tcf = TCF_Computer()
        for irrad in irr_file.irr_schedules:
            nuclide = irrad.daughter
            factors = tcf.compute_correction_factors(
                irr_scenario, [nuclide], norm=2.0e19
            )
            print(nuclide)
            assert pytest.approx(factors[0][0], rel=5e-2) == float(irrad.times[0])
            # assert np.allclose(factors, expected_factors, rtol=2e-2)


def test_process_irr_line():
    line = "(0   /4381 s/     1.111111e16 /50 w/)*4\n"
    pulses = _process_irr_line(line)
    assert len(pulses) == 8
    assert pytest.approx(pulses[0].time) == 4381
    assert (
        pytest.approx(pulses[-1].time) == 50 * 60 * 60 * 24 * 7
    )  # 50 weeks in seconds
    print(pulses)
