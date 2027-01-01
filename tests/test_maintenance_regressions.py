"""Regression tests for parser, runner, ORCA validation, and tool-setup fixes."""
from __future__ import annotations

import ast
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from analysis_core import (
    Cube,
    difference_density,
    energy_difference,
    parse_log,
    read_cube,
    solvation_difference,
    write_cube,
)
from gaussian_core import InputError, Settings, generate
from gaussian_workflow import _prepared_input, _run_one, run_jobs
from tool_setup import ToolSettings, read_settings
from vmd_support import vmd_environment


def _gaussian_log(
    *,
    route: str,
    energy: float,
    energy_kind: str = "RB3LYP",
    charge: int = 0,
    mult: int = 1,
    atoms: list[tuple[int, float, float, float]] | None = None,
    second_route: str | None = None,
    frequencies: list[float] | None = None,
    free_energy: float | None = None,
    normal: bool = True,
) -> str:
    atoms = atoms or [(8, 0.0, 0.0, 0.0), (1, 0.0, 0.75, 0.58), (1, 0.0, -0.75, 0.58)]
    lines = [
        " Entering Gaussian System",
        " ----------------------------------------------------------------------",
        f" {route}",
        " ----------------------------------------------------------------------",
        f" Charge =  {charge} Multiplicity = {mult}",
        "                         Standard orientation:",
        " ---------------------------------------------------------------------",
        " Center     Atomic      Atomic             Coordinates (Angstroms)",
        " Number     Number       Type             X           Y           Z",
        " ---------------------------------------------------------------------",
    ]
    for idx, (z, x, y, zc) in enumerate(atoms, 1):
        lines.append(f" {idx:6d} {z:10d}          0    {x:10.6f}  {y:10.6f}  {zc:10.6f}")
    lines.append(" ---------------------------------------------------------------------")
    lines.append(f" SCF Done:  E({energy_kind}) =  {energy:.10f}     A.U. after   10 cycles")
    if second_route:
        lines.extend([
            " Normal termination of Gaussian 16 at Fri Jan  1 12:00:00 2027.",
            " ----------------------------------------------------------------------",
            f" {second_route}",
            " ----------------------------------------------------------------------",
            f" Charge =  {charge} Multiplicity = {mult}",
            f" SCF Done:  E({energy_kind}) =  {energy:.10f}     A.U. after   1 cycles",
        ])
    if frequencies is not None:
        lines.extend([
            " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
            " Frequencies --  " + "  ".join(f"{f:8.4f}" for f in frequencies),
            " Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.",
        ])
    if free_energy is not None:
        lines.append(f" Sum of electronic and thermal Free Energies=       {free_energy:.6f}")
    if normal:
        lines.append(" Normal termination of Gaussian 16 at Fri Jan  1 12:05:00 2027.")
    else:
        lines.append(" Error termination via Lnk1e in C:\\G16W\\l9999.exe.")
    return "\n".join(lines) + "\n"


class MaintenanceRegressionTests(unittest.TestCase):
    def test_gaussian_opt_freq_preserves_user_route_and_solvent(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            gas_path = tmp / "gas.log"
            sol_path = tmp / "sol.log"
            gas_path.write_text(
                _gaussian_log(
                    route="# B3LYP/6-31G(d) Opt Freq",
                    second_route="#P Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq",
                    energy=-76.40895,
                    frequencies=[1600.0, 3650.0, 3750.0],
                    free_energy=-76.40500,
                ),
                encoding="utf-8",
            )
            sol_path.write_text(
                _gaussian_log(
                    route="# B3LYP/6-31G(d) Opt Freq SCRF=(SMD,Solvent=Water)",
                    second_route="#P Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq",
                    energy=-76.42095,
                    frequencies=[1595.0, 3640.0, 3740.0],
                    free_energy=-76.41650,
                ),
                encoding="utf-8",
            )
            gas = parse_log(gas_path)
            sol = parse_log(sol_path)
            self.assertEqual(gas.method_basis, "b3lyp/6-31g(d)")
            self.assertIsNone(gas.solvent)
            self.assertEqual(sol.method_basis, "b3lyp/6-31g(d)")
            self.assertEqual(sol.solvent, "water")
            diff = solvation_difference(gas, sol, free_energy=True)
            self.assertAlmostEqual(diff["hartree"], -0.01150, places=6)
            self.assertEqual(diff["solvent"], "water")

    def test_gaussian_bare_scrf_defaults_to_water(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "scrf.log"
            path.write_text(
                _gaussian_log(route="# B3LYP/6-31G(d) SP SCRF=PCM", energy=-76.41),
                encoding="utf-8",
            )
            parsed = parse_log(path)
            self.assertEqual(parsed.solvent, "water")

    def test_energy_difference_allows_closed_and_open_shell_same_method(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ab_path = tmp / "h2.log"
            h_path = tmp / "h.log"
            ab_path.write_text(
                _gaussian_log(
                    route="# B3LYP/6-31G(d) SP",
                    energy=-1.175,
                    energy_kind="RB3LYP",
                    mult=1,
                    atoms=[(1, 0.0, 0.0, 0.0), (1, 0.0, 0.0, 0.74)],
                ),
                encoding="utf-8",
            )
            h_path.write_text(
                _gaussian_log(
                    route="# B3LYP/6-31G(d) SP",
                    energy=-0.500,
                    energy_kind="UB3LYP",
                    mult=2,
                    atoms=[(1, 0.0, 0.0, 0.0)],
                ),
                encoding="utf-8",
            )
            ab = parse_log(ab_path)
            h1 = parse_log(h_path)
            h2 = parse_log(h_path)
            diff = energy_difference(ab, [h1, h2])
            self.assertAlmostEqual(diff["hartree"], -0.175, places=6)

    def test_orca_open_shell_orbitals_keep_beta_after_truncation_notice(self):
        orca_text = """\
                                 *****************
                                 * O   R   C   A *
                                 *****************
Program Version 6.0.0
FINAL SINGLE POINT ENERGY      -75.500000000000
----------------
ORBITAL ENERGIES
----------------
SPIN UP ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000     -19.000000      -517.0163
   1   1.0000      -0.400000       -10.8846
   2   0.0000       0.100000         2.7211

                  *Only the first 10 virtual orbitals were printed.
                  *Use Print[ P_MOs ] 1 to print more orbitals.

SPIN DOWN ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000     -18.900000      -514.2952
   1   0.0000      -0.050000        -1.3606
   2   0.0000       0.150000         4.0817

****ORCA TERMINATED NORMALLY****
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "radical.out"
            path.write_text(orca_text, encoding="utf-8")
            parsed = parse_log(path)
            self.assertIn("alpha", parsed.orbitals)
            self.assertIn("beta", parsed.orbitals)
            self.assertEqual(parsed.orbitals["alpha"]["homo_index"], 2)
            self.assertEqual(parsed.orbitals["alpha"]["lumo_index"], 3)
            self.assertEqual(parsed.orbitals["beta"]["homo_index"], 1)
            self.assertEqual(parsed.orbitals["beta"]["lumo_index"], 2)
            self.assertAlmostEqual(parsed.orbitals["alpha"]["energies_hartree"][1], -0.4, places=5)
            self.assertAlmostEqual(parsed.orbitals["beta"]["energies_hartree"][1], -0.05, places=5)

    def test_orca_frequencies_use_last_block_and_ignore_trans_rot_noise(self):
        orca_text = """\
Program Version 6.0.0
FINAL SINGLE POINT ENERGY      -76.300000000000
-----------------------
VIBRATIONAL FREQUENCIES
-----------------------
The first frequency considered to be a vibration is 6
   0:       0.00 cm**-1
   6:     999.00 cm**-1

-----------------------
VIBRATIONAL FREQUENCIES
-----------------------
The first frequency considered to be a vibration is 6
   0:      -0.05 cm**-1
   1:       0.00 cm**-1
   2:       0.00 cm**-1
   3:       0.00 cm**-1
   4:       0.00 cm**-1
   5:       0.00 cm**-1
   6:    1600.00 cm**-1
   7:    3650.00 cm**-1
   8:    3750.00 cm**-1

-----------
IR SPECTRUM
-----------
   6:  1600.00   0.000100     50.00  0.000100  ( 0.0 0.0 0.1)
   7:  3650.00   0.000100     10.00  0.000100  ( 0.0 0.0 0.1)
   8:  3750.00   0.000100     40.00  0.000100  ( 0.0 0.0 0.1)

****ORCA TERMINATED NORMALLY****
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "freq.out"
            path.write_text(orca_text, encoding="utf-8")
            parsed = parse_log(path)
            self.assertEqual(parsed.frequencies_cm1, [1600.0, 3650.0, 3750.0])
            self.assertEqual(parsed.ir_intensities, [50.0, 10.0, 40.0])
            self.assertFalse(any("虚频" in w for w in parsed.warnings))

    def test_orca_validation_allows_auxiliary_basis_and_composite_methods(self):
        res1 = generate(
            "O",
            "smiles",
            Settings(
                engine="orca",
                method="B3LYP",
                basis="def2-TZVP",
                job="sp",
                processors=1,
                extra_keywords="RIJCOSX def2/J TightSCF",
            ),
        )
        self.assertIn("! B3LYP def2-TZVP SP RIJCOSX def2/J TightSCF", res1.text)

        res2 = generate(
            "O",
            "smiles",
            Settings(
                engine="orca",
                method="r2SCAN-3c",
                basis="",
                job="optfreq",
                processors=1,
                extra_keywords="TightSCF",
            ),
        )
        self.assertIn("! r2SCAN-3c Opt Freq TightSCF", res2.text)

    def test_tool_settings_clear_restores_inherited_env(self):
        with tempfile.TemporaryDirectory() as tmp:
            env_patch = {"CHEMWORKBENCH_HOME": tmp, "ORCA_EXE": r"C:\FakeORCA\orca.exe"}
            with mock.patch.dict(os.environ, env_patch, clear=False):
                ts = ToolSettings()
                self.assertEqual(os.environ.get("ORCA_EXE"), r"C:\FakeORCA\orca.exe")
                ts.save("ORCA_EXE", r"D:\CustomORCA\orca.exe")
                self.assertEqual(os.environ.get("ORCA_EXE"), r"D:\CustomORCA\orca.exe")
                ts.save("ORCA_EXE", "")
                self.assertNotIn("ORCA_EXE", read_settings())
                self.assertEqual(os.environ.get("ORCA_EXE"), r"C:\FakeORCA\orca.exe")

    def test_vmd_environment_detects_tcl85_and_strips_python_tcl(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "VMD193"
            (root / "scripts" / "vmd").mkdir(parents=True)
            (root / "scripts" / "vmd" / "vmdinit.tcl").write_text("", encoding="utf-8")
            (root / "scripts" / "tcl8.5").mkdir()
            (root / "scripts" / "tk8.5").mkdir()
            vmd_exe = root / "vmd.exe"
            vmd_exe.write_text("", encoding="utf-8")
            with mock.patch.dict(
                os.environ,
                {"TCL_LIBRARY": r"C:\Python313\tcl\tcl8.6", "TK_LIBRARY": r"C:\Python313\tcl\tk8.6"},
                clear=False,
            ):
                env = vmd_environment(vmd_exe)
                self.assertEqual(env["VMDDIR"], str(root))
                self.assertEqual(env["TCL_LIBRARY"], str(root / "scripts" / "tcl8.5"))
                self.assertEqual(env["TK_LIBRARY"], str(root / "scripts" / "tk8.5"))

            # When vmdinit.tcl is missing, Python's TCL/TK env vars must not leak.
            other_exe = Path(tmp) / "other" / "vmd.exe"
            other_exe.parent.mkdir()
            other_exe.write_text("", encoding="utf-8")
            with mock.patch.dict(
                os.environ,
                {"TCL_LIBRARY": r"C:\Python313\tcl\tcl8.6", "TK_LIBRARY": r"C:\Python313\tcl\tk8.6"},
                clear=False,
            ):
                env2 = vmd_environment(other_exe)
                self.assertNotIn("TCL_LIBRARY", env2)
                self.assertNotIn("TK_LIBRARY", env2)

    def test_gaussian_run_one_isolates_stems_and_detects_link2_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            a_dir = tmp / "a"
            b_dir = tmp / "b"
            out_dir = tmp / "out"
            a_dir.mkdir()
            b_dir.mkdir()
            out_dir.mkdir()
            gjf_a = a_dir / "mol.gjf"
            gjf_b = b_dir / "mol.gjf"
            gjf_a.write_text("# B3LYP/6-31G(d) SP\n\nTitle\n\n0 1\nH 0 0 0\n\n", encoding="utf-8-sig")
            gjf_b.write_text("# B3LYP/6-31G(d) Opt Freq\n\nTitle\n\n0 1\nH 0 0 0\n\n", encoding="ascii")

            def fake_run(cmd, cwd, env, stdout, stderr, check, creationflags=0):
                log_path = Path(cwd) / cmd[2]
                if "a" in str(Path(cwd)):
                    pass
                # Simulate Link 1 normal, Link 2 error termination
                log_path.write_text(
                    " Normal termination of Gaussian 16.\n Error termination via Lnk1e.\n",
                    encoding="ascii",
                )
                return mock.Mock(returncode=1)

            with mock.patch("gaussian_workflow.subprocess.run", side_effect=fake_run):
                r1 = _run_one(r"C:\Fake\g16.exe", gjf_a, out_dir, 1, 1)
                r2 = _run_one(r"C:\Fake\g16.exe", gjf_b, out_dir, 1, 1)
            self.assertNotEqual(Path(r1["log"]).parent, Path(r2["log"]).parent)
            self.assertFalse(r1["normal_termination"])
            self.assertEqual(r1["status"], "incomplete")

    def test_run_jobs_continues_and_writes_report_when_one_job_fails_prep(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            good = tmp / "good.gjf"
            bad = tmp / "bad.gjf"
            out = tmp / "out"
            good.write_text("# HF/STO-3G SP\n\nGood\n\n0 1\nH 0 0 0\n\n", encoding="ascii")
            bad.write_text("# HF/STO-3G SP\n\n中文标题\n\n0 1\nH 0 0 0\n\n", encoding="utf-8")
            fake_exe = tmp / "g16.exe"
            fake_exe.write_text("", encoding="ascii")

            def fake_run(cmd, cwd, env, stdout, stderr, check, creationflags=0):
                (Path(cwd) / cmd[2]).write_text(" Normal termination of Gaussian 16.\n", encoding="ascii")
                return mock.Mock(returncode=0)

            with mock.patch("gaussian_workflow.subprocess.run", side_effect=fake_run):
                results = run_jobs([good, bad], out, gaussian=str(fake_exe), cores=1, memory=1, slots=1)
            self.assertEqual(len(results), 2)
            statuses = {Path(r["input"]).name: r["status"] for r in results}
            self.assertEqual(statuses["good.gjf"], "normal")
            self.assertEqual(statuses["bad.gjf"], "error")
            self.assertTrue((out / "run_report.json").is_file())
            report = json.loads((out / "run_report.json").read_text(encoding="utf-8"))
            self.assertEqual(len(report), 2)

    def test_read_cube_utf8_comments_and_difference_density_tolerance(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            atoms_ab = [[8, 0, 0.0000049, 0, 0], [1, 0, 0, 0, 1.0]]
            atoms_a = [[8, 0, 0.0000051, 0, 0]]
            atoms_b = [[1, 0, 0, 0, 1.0]]
            write_cube(Cube([0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], atoms_ab, np.array([[[4.0]]])), tmp / "ab.cub")
            write_cube(Cube([0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], atoms_a, np.array([[[1.5]]])), tmp / "a.cub")
            write_cube(Cube([0, 0, 0], [[1, 0, 0], [0, 1, 0], [0, 0, 1]], atoms_b, np.array([[[1.0]]])), tmp / "b.cub")
            # Inject UTF-8 Chinese comment into ab.cub header
            raw = (tmp / "ab.cub").read_text(encoding="ascii")
            (tmp / "ab.cub").write_text("电子密度注释\n" + raw.split("\n", 1)[1], encoding="utf-8")
            parsed = read_cube(tmp / "ab.cub")
            self.assertEqual(parsed.comments[0], "电子密度注释")
            res = difference_density(tmp / "ab.cub", tmp / "a.cub", tmp / "b.cub", tmp / "delta.cub")
            self.assertAlmostEqual(res["integrated_delta_electrons"], 1.5, places=6)

    def test_run_gui_does_not_shadow_parent_parameter(self):
        tree = ast.parse((ROOT / "gaussian_input.py").read_text(encoding="utf-8"))
        run_gui_fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_gui")
        for node in ast.walk(run_gui_fn):
            if isinstance(node, ast.For) and isinstance(node.target, ast.Name):
                self.assertNotEqual(node.target.id, "parent", "Loop variable must not shadow parent parameter")


if __name__ == "__main__":
    unittest.main()
