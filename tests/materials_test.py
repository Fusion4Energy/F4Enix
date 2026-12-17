import re
from copy import deepcopy
from importlib.resources import as_file, files

import pytest

import f4enix.resources as pkg_res
import tests.resources.materials as mat_res
from f4enix.core.irradiation import Nuclide
from f4enix.input.libmanager import LibManager
from f4enix.input.materials import Element, MatCardsList, Material, Zaid
from f4enix.input.MCNPinput import Input

resources = files(mat_res)
resources_pkg = files(pkg_res)

XSDIR = as_file(resources.joinpath("xsdir_mcnp6.2"))
ISOTOPES_FILE = as_file(resources_pkg.joinpath("Isotopes.txt"))
# Other
with XSDIR as xsdir_file, ISOTOPES_FILE as isotopes_file:
    LIBMAN = LibManager(xsdir_file, isotopes_file=isotopes_file, defaultlib="81c")


class TestZaid:
    tests = [
        {"str": "1001.31c   -2.3", "res": [-2.3, 1, 1, "31c"]},
        {"str": "1001.31c\t-2.3", "res": [-2.3, 1, 1, "31c"]},
        {"str": "15205 1", "res": [1, 15, 205, None]},
    ]

    @pytest.mark.parametrize("test", tests)
    def test_fromstring(self, test):
        """
        Test the creation of zaids from strings

        Returns
        -------
        None.

        """
        text = test["str"]
        zaid = Zaid.from_string(text)
        res = test["res"]
        assert zaid.fraction == res[0]
        assert zaid.element == res[1]
        assert zaid.isotope == res[2]
        assert zaid.library == res[3]

    def test_to_text(self):
        zaid = Zaid("-2.3", Nuclide.from_int_string("1001.31c"))
        assert (
            zaid.to_text().strip()
            == "1001.31c       -2.300000E+0     $ H1     WEIGHT(%)  AB(%)"
        )

        assert (
            zaid.to_text(
                abundance=0.514343484384, elem_mass_fraction=0.1116316166
            ).strip()
            == "1001.31c       -2.300000E+0     $ H1     WEIGHT(%) 11.163 AB(%) 0.51434"
        )


class TestElement:
    zaid_strings = ["1001.31c   -1", "1002.31c   -3"]

    def _buildElem(self):
        zaids = []
        for zaidstr in self.zaid_strings:
            zaids.append(Zaid.from_string(zaidstr))

        elem = Element(zaids)
        return elem

    def test_abundances(self):
        """
        Test ability to get additional info for the zaids
        """

        elem = self._buildElem()

        # Check for the correct element
        elem.Z = "1"

        # Check the correct update of infos in element
        abundances = elem._get_abundances()
        res = [{"fullname": "H1", "ab": 25}, {"fullname": "H2", "ab": 75}]
        for zaid, checks in zip(elem.zaids, res):
            assert int(abundances[zaid.name]) == checks["ab"]
            assert zaid.fullname == checks["fullname"]

    def test_get_fraction(self):
        """
        Test correct recovery of element fraction
        """

        elem = self._buildElem()
        assert elem.get_fraction() == -4


class TestMaterial:
    def test_natural_expansion(self):
        lm = LibManager()
        material = Material.from_text(["C Header", "M1 1000.31c   -2.3"])
        material.translate("31c", lm)
        assert len(material.zaids) == 2

    def test_switch_fraction(self):
        """test needs to be conducted both for the creation through
        from_input() and from the creation from the input class
        """
        with as_file(resources.joinpath("mat_test.i")) as inp:
            inp_matcard1 = MatCardsList.from_input(inp)

        for material in inp_matcard1:
            # Fake translation in order to normalize the fractions
            original = material.to_text()

            # -- Switch back and forth --
            # this first one should do nothing
            material.switch_fraction("atom", LIBMAN)
            unchanged = material.to_text()
            assert original == unchanged
            # switch to mass
            material.switch_fraction("mass", LIBMAN)
            mass = material.to_text()
            # verify that they are indeed different
            assert original != mass
            # change again, should do nothing
            material.switch_fraction("mass", LIBMAN)
            unchanged = material.to_text()
            assert unchanged == mass
            # go back to atom
            material.switch_fraction("atom", LIBMAN)
            atom = material.to_text()
            # at last check that the inplace option works
            material.switch_fraction("mass", LIBMAN, inplace=False)
            inplace = material.to_text()
            assert inplace == atom
            # go back to mass
            material.switch_fraction("mass", LIBMAN)
            massnorm = material.to_text()
            assert massnorm == mass

    def test_switch_pnnl(self):
        # --- Test the PNNL with Bismuth Germanate (BGO) ---
        # read the material cards
        with as_file(resources.joinpath("BGO_mass.i")) as inp:
            matcard = MatCardsList.from_input(inp)
        mass_material = matcard[0]

        with as_file(resources.joinpath("BGO_atom.i")) as inp:
            matcard = MatCardsList.from_input(inp)
        atom_material = matcard[0]

        # Switch the mass fraction to atomic fraction
        mass_material.switch_fraction("atom", LIBMAN)
        print(mass_material.to_text())

        tolerance = 1e-5  # tolerance for the difference with respect to pnnl
        for zaid1, zaid2 in zip(mass_material.zaids, atom_material.zaids):
            diff = abs(zaid1.fraction - zaid2.fraction)
            assert diff < tolerance

    def test_from_zaids(self):
        zaids = [("1001", -100), ("B-0", -200), ("C-12", -50)]
        mat = Material.from_zaids(zaids, LIBMAN, "31c", "header")
        assert len(mat.zaids) == 4
        zaid = mat.zaids[0]
        assert zaid.element == 1
        assert zaid.isotope == 1
        assert zaid.fraction == -100.0
        assert len(mat.elements) == 3

        zaid = mat.zaids[1]
        assert zaid.element == 5
        assert zaid.isotope == 10

        zaid = mat.zaids[2]
        assert zaid.element == 5
        assert zaid.isotope == 11

        zaids = [
            (1000, -4.7),
            (5000, -30.4),
            (6000, -28.3),
            (11000, -3.2),
            (16000, -33.1),
            (14000, -0.06),
            (26000, -0.08),
            (7000, -0.4),
        ]
        mat = Material.from_zaids(zaids, LIBMAN, "31c", "header")
        txt = """C header
M1
       1001.31c       -4.698638E+0     $ H-1    AB(%) 99.971
       1002.31c       -1.361756E-3     $ H-2    AB(%) 0.028974
       5010.31c       -5.531343E+0     $ B-10   AB(%) 18.195
       5011.31c       -2.486866E+1     $ B-11   AB(%) 81.805
       6012.31c       -2.797523E+1     $ C-12   AB(%) 98.852
       6013.31c       -3.247744E-1     $ C-13   AB(%) 1.1476
      11023.31c       -3.200000E+0     $ Na-23  AB(%) 100.0
      16032.31c       -3.130391E+1     $ S-32   AB(%) 94.574
      16033.31c       -2.596888E-1     $ S-33   AB(%) 0.78456
      16034.31c       -1.530534E+0     $ S-34   AB(%) 4.624
      16036.31c       -5.866145E-3     $ S-36   AB(%) 0.017722
      14028.31c       -5.513970E-2     $ Si-28  AB(%) 91.899
      14029.31c       -2.892181E-3     $ Si-29  AB(%) 4.8203
      14030.31c       -1.968119E-3     $ Si-30  AB(%) 3.2802
      26054.31c       -4.516447E-3     $ Fe-54  AB(%) 5.6456
      26056.31c       -7.352122E-2     $ Fe-56  AB(%) 91.902
      26057.31c       -1.728295E-3     $ Fe-57  AB(%) 2.1604
      26058.31c       -2.340355E-4     $ Fe-58  AB(%) 0.29254
       7014.31c       -3.983744E-1     $ N-14   AB(%) 99.594
       7015.31c       -1.625644E-3     $ N-15   AB(%) 0.40641"""
        compare_without_dollar_comments(txt, mat.to_text())

    def test_get_tad(self):
        with as_file(resources.joinpath("tad_test.i")) as inp:
            mcnp_inp = Input.from_input(inp)
            materials = mcnp_inp.mat_section
        dens_mats = {
            "316L(N)-IG": 7.93,
            "CuCrZr": 8.9,
        }
        mats = {
            "316L(N)-IG": 100,
            "CuCrZr": 302,
        }
        tads = {
            "316L(N)-IG": 8.59386e-002,
            "CuCrZr": 8.46480e-002,
        }
        libman = LibManager()
        for mat, mat_num in mats.items():
            mat_card = materials["M" + str(mat_num)]
            assert (
                pytest.approx(mat_card.get_tad(dens_mats[mat], libman), 1e-4)
                == tads[mat]
            )

    def test_get_info_df(self):
        mat = Material.from_zaids([(1000, 1), (8016, 1)], LIBMAN, "31c")
        df_zaid = mat._get_info_df()
        assert len(df_zaid) > 2
        assert len(df_zaid["Element"].unique()) == 2

    def test_get_density(self):
        with as_file(resources.joinpath("tad_test.i")) as inp:
            mcnp_inp = Input.from_input(inp)
            materials = mcnp_inp.mat_section
        dens_mats = {
            "316L(N)-IG": 7.93,
            "CuCrZr": 8.9,
        }
        mats = {
            "316L(N)-IG": 100,
            "CuCrZr": 302,
        }
        tads = {
            "316L(N)-IG": 8.59386e-002,
            "CuCrZr": 8.46480e-002,
        }
        libman = LibManager()
        for mat, mat_num in mats.items():
            mat_card = materials["M" + str(mat_num)]
            assert (
                pytest.approx(mat_card.get_density(tads[mat], libman), 1e-4)
                == dens_mats[mat]
            )

    def test_get_info(self):
        txt = [
            "C header",
            "m1 8016.31c        1.333870E-2     $ O-16   AB(%) 99.757",
            "8017.31c        5.081060E-6     $ O-17   AB(%) 0.038",
            "8018.31c        2.741100E-5     $ O-18   AB(%) 0.205",
            "1001.31c  1e-2",
            "8016.31c  1e-2",
        ]
        material = Material.from_text(txt)
        df = material.get_info()

        for col in [
            "Atom Fraction",
            "Mass Fraction",
        ]:
            assert df[col].sum() == pytest.approx(1.0, rel=1e-5)

        for col in [
            "Element Mass Fraction",
            "Element Atom Fraction",
        ]:
            assert df.groupby("Element")[col].mean().sum() == pytest.approx(
                1.0, rel=1e-5
            )

        assert len(df) == 4
        for _, isotopes in df.groupby("Element"):
            for kind in ("Atom", "Mass"):
                expected = isotopes[f"{kind} Fraction"].sum()
                for fraction in isotopes[f"Element {kind} Fraction"]:
                    assert fraction == pytest.approx(expected)

    def test_to_text(self):
        libman = LibManager()
        material = Material.from_zaids([(1000, -1), (56000, -1)], libman, "31c")

        text = material.to_text()
        assert "1001.31c       -9.997103E-1" in text
        assert "WEIGHT(%) 50.0" in text
        assert "99.986" not in text

        material.switch_fraction("atom", libman, inplace=True)
        text = material.to_text()
        assert "1001.31c        9.925696E-1" in text
        assert "WEIGHT(%) 50.0" in text
        assert "99.986" in text

    def test_additional_cards(self):
        with as_file(resources.joinpath("mat_test2.i")) as inp:
            mat = MatCardsList.from_input(inp)["M102"]

        assert len(mat.additional_keys) == 1
        assert mat.mx_cards[0].strip("\n").strip("\r") == "MX102 1002.21c 1002.31c"

    def test_normalize_fractions(self):
        libman = LibManager()
        material = Material.from_zaids([(1000, -1), (56000, -1)], libman, "31c")

        material.normalize_fractions()
        tot_fraction = material.get_tot_fraction()
        assert tot_fraction == pytest.approx(-1.0, rel=1e-5)


class TestMatCardList:
    """test needs to be conducted both for the creation through
    from_input() and from the creation from the input class
    """

    # Files
    with as_file(resources.joinpath("mat_test.i")) as inp:
        inp_matcard1 = MatCardsList.from_input(inp)
        inp_matcard2 = Input.from_input(inp).mat_section

    with as_file(resources.joinpath("mat_test2.i")) as inp2:
        inp2_matcard1 = MatCardsList.from_input(inp2)
        inp2_matcard2 = Input.from_input(inp2).mat_section

    with as_file(resources.joinpath("test.i")) as inp3:
        inp3_matcard1 = MatCardsList.from_input(inp3)
        inp3_matcard2 = Input.from_input(inp3).mat_section

    with as_file(resources.joinpath("activation.i")) as inp:
        activation_matcard1 = MatCardsList.from_input(inp)
        activation_matcard2 = Input.from_input(inp).mat_section

    def test_extend_duplicate_names(self):
        original = Material("M1", [])
        first = Material("M2", [])
        cards = MatCardsList([original])
        cards.extend([Material("m1", []), first, Material("m2", [])])
        assert len(cards) == 2
        assert cards["m1"] is original
        assert cards["m2"] is first

    def test_frominput(self):
        """
        Test basic properties

        Returns
        -------
        None.

        """
        matcard1 = deepcopy(self.inp_matcard1)
        matcard2 = deepcopy(self.inp_matcard2)

        for matcard in [matcard1, matcard2]:
            assert len(matcard.materials) == 4
            assert len(matcard.matdic) == 4

    def test_headers(self, tmp_path):
        """
        test correct material headers reading

        Returns
        -------
        None.

        """
        matcard1 = deepcopy(self.inp_matcard1)
        matcard2 = deepcopy(self.inp_matcard2)

        # check also after a rewrite
        with as_file(resources.joinpath("mat_test.i")) as inp:
            Input.from_input(inp).write(tmp_path / "test.i")
            matcard3 = MatCardsList.from_input(tmp_path / "test.i")

        headers = {"m1": "C Header M1", "m2": "C Header M2", "m102": ""}
        for matcard in [matcard1, matcard2, matcard3]:
            for key, header in headers.items():
                assert matcard[key].header.replace("\r", "") == header

            assert (
                matcard1["m103"].header.replace("\r", "")
                == "C --- A\nC --- complex\nC header"
            )

    def test_lowercase_header(self, tmp_path):
        """A header written with lowercase 'c' comment lines is kept."""
        file = tmp_path / "lower.i"
        file.write_text(
            "title\n1 0 -1\n\n1 so 1\n\nc lower header\nC upper line\nm1 1001.31c 1\n"
        )
        matcard = MatCardsList.from_input(file)
        assert matcard["m1"].header == "C lower header\nC upper line"

    def test_translation(self):
        """
        Test that translation works (all possile modes)
        """
        # Dic mode 1
        matcard1 = deepcopy(self.activation_matcard1)
        matcard2 = deepcopy(self.activation_matcard2)

        newlib = {"21c": "31c", "99c": "81c"}
        for matcard in [matcard1, matcard2]:
            matcard.translate(newlib, LIBMAN)
            translation = matcard.to_text()
            assert translation.count("31c") == 3
            assert translation.count("81c") == 3

        # dic mode 2 - test 1
        matcard1 = deepcopy(self.activation_matcard1)
        matcard2 = deepcopy(self.activation_matcard2)
        newlib = {"99c": ["1001"], "21c": ["28061", "28062", "28064", "29063", "5010"]}
        for matcard in [matcard1, matcard2]:
            matcard.translate(newlib, LIBMAN)
            translation = matcard.to_text()
            assert translation.count("99c") == 0
            assert translation.count("21c") == 5
            assert translation.count("81c") == 1

        # dic mode 2 - test 2
        matcard1 = deepcopy(self.activation_matcard1)
        matcard2 = deepcopy(self.activation_matcard2)
        newlib = {"99c": ["1001"], "21c": ["28061", "28062", "28064", "29063"]}
        for matcard in [matcard1, matcard2]:
            try:
                matcard.translate(newlib, LIBMAN)
                assert False
            except ValueError:
                assert True

        # classic mode
        matcard1 = deepcopy(self.inp2_matcard1)
        matcard2 = deepcopy(self.inp2_matcard2)
        for matcard in [matcard1, matcard2]:
            matcard.translate("21c", LIBMAN)
            translation = matcard.to_text()
            assert translation.count("21c") == 9

    def test_get_info(self):
        """
        Barely tests that everything is created
        """
        matcard1 = deepcopy(self.inp_matcard1)
        matcard2 = deepcopy(self.inp_matcard2)
        for matcard in [matcard1, matcard2]:
            df = matcard.get_info()
            assert len(df) == 11

    def test_generate_material(self):
        mat1 = Material.from_zaids([(1000, 1)], LIBMAN, "31c", mat_id=1)
        mat2 = Material.from_zaids([(8000, 1)], LIBMAN, "31c", mat_id=2)

        matcard = MatCardsList([mat1, mat2])
        newmat = matcard.generate_material(
            ["M1", "M2"], [2 / 3, 1 / 3], "31c", LIBMAN, fractiontype="atom"
        )
        assert newmat.elements[0].get_fraction() == pytest.approx(2 / 3)

        newmat = matcard.generate_material(
            ["M1", "M2"], [2 / 3, 1 / 3], "31c", LIBMAN, fractiontype="mass"
        )
        assert newmat.elements[0].get_fraction() == pytest.approx(-2 / 3)

    def test_fractions_to_atom_density(self):
        matcard = deepcopy(self.inp3_matcard2)
        density = 2

        newmat = matcard["m1"].switch_fraction("mass", LIBMAN, inplace=False)
        newmat.switch_fraction("atom", LIBMAN, inplace=True)
        fraction = newmat.zaids[0].fraction

        tad = matcard["m1"].get_tad(density, LIBMAN)

        matcard.fractions_to_atom_densities(LIBMAN, density)

        assert pytest.approx(matcard["m1"].zaids[0].fraction) == fraction * tad
        assert matcard["m1"].zaids[1].fraction > 0

    def test_generate_material_from_created_materials(self):
        materials = MatCardsList([])
        zaids = [("1001", -100), ("B-0", -200), ("C-12", -50)]
        newmat = Material.from_zaids(zaids, LIBMAN, "31c", "B4CH2", 302)
        materials.append(newmat)
        zaids = [("1001", 2), ("O-0", 1)]
        newmat = Material.from_zaids(zaids, LIBMAN, "31c", "Water", 400)
        materials.append(newmat)
        newmat = materials.generate_material(
            ["M302", "M400"],
            [0.2, 0.8],
            "31c",
            LIBMAN,
            fractiontype="atom",
            mat_name="M500",
        )
        assert len(newmat.zaids) == 7


def compare_without_dollar_comments(text_A: str, text_B: str):
    # strip all dollars
    pattern = re.compile(r"\$.*?\n")
    newtextA = pattern.sub("", text_A)
    newtextA = newtextA.split("$")[0]
    newtextB = pattern.sub("", text_B)
    newtextB = newtextB.split("$")[0]
    assert newtextA == newtextB


def compare_without_comments(text_A: str, text_B: str):
    # strip all comments
    pattern = re.compile(
        r"^[cC].*?\n", re.MULTILINE
    )  # every line that starts with c or C
    newtextA = pattern.sub("", text_A)
    newtextB = pattern.sub("", text_B)
    return compare_without_dollar_comments(newtextA, newtextB)
