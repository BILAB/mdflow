"""Membrane systems: the settings, the lipids of a topology, and what each stage writes for them."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

LIPID = [("PA", 46), ("PC", 38), ("OL", 50)]


def _config(tmp_path: Path, text: str):
    from mdflow import config
    (tmp_path / "system.yaml").write_text(text)
    return config.load_config(tmp_path / "system.yaml")


PDB = "input: {pdb: complex.pdb}\n"
POPC = PDB + "membrane: {lipids: {POPC: 1}}\n"


def test_a_membrane_takes_the_settings_of_lipid21(tmp_path: Path) -> None:
    cfg = _config(tmp_path, POPC)
    assert {k: cfg["forcefield"][k] for k in ("protein", "water", "water_box", "water_frcmod", "ions_frcmod")} == {
        "protein": "ff14SB", "water": "tip3p", "water_box": "TIP3PBOX", "water_frcmod": "frcmod.tip3p",
        "ions_frcmod": "frcmod.ionsjc_tip3p"}
    for stage in ("equilibrate", "rest_pr", "pre_pr", "production"):
        assert (cfg["md"][stage]["barostat"], cfg["md"][stage]["gamma_ln"], cfg["md"][stage]["cut"]) == (1, 1.0, 10.0)
    water = _config(tmp_path, PDB)
    assert water["forcefield"]["water"] == "opc" and water["md"]["production"]["barostat"] == 2


def test_written_settings_are_kept_and_reported(tmp_path: Path, capsys) -> None:
    cfg = _config(tmp_path, POPC + "forcefield: {protein: ff19SB}\nmd: {production: {barostat: 2, gamma_ln: 5.0}}\n")
    assert cfg["forcefield"]["protein"] == "ff19SB" and cfg["forcefield"]["water"] == "tip3p"
    assert cfg["md"]["production"]["barostat"] == 2 and cfg["md"]["production"]["gamma_ln"] == 5.0
    # steepest descent alone in the first minimisation, unless system.yaml says otherwise
    for given, ncyc in (("", 500), ("md: {minimize: {stage1: {maxcyc: 800}}}\n", 800),
                        ("md: {minimize: {stage1: {ncyc: 50}}}\n", 50)):
        steps = _config(tmp_path, POPC + given)["md"]["minimize"]
        assert (steps["stage1"]["ncyc"], steps["stage2"]["ncyc"]) == (ncyc, 100)
    assert cfg["md"]["equilibrate"]["barostat"] == 1
    said = capsys.readouterr().err
    assert "lowers the area per lipid" in said and "ff19SB was developed with OPC" in said


@pytest.mark.parametrize("text, message", [
    (PDB + "membrane: {}\n", "membrane.lipids is required"),
    (PDB + "membrane: {water_A: 20}\n", "bacterial inner membrane"),
    (PDB + "membrane: {lipids: {POPE: 3, POPG: 0}}\n", "positive number"),
    (PDB + "membrane: {lipids: {POPC: .inf}}\n", "positive number"),
    (PDB + "membrane: {lipids: {upper: {POPC: 1}}}\n", "both upper and lower"),
    (PDB + "membrane: {lipids: {POPC: 1}, orientation: opm}\n", "input or memembed"),
    (PDB + "membrane: {lipids: {POPC: 1}, water_A: 0}\n", "water_A must be positive"),
    (PDB + "membrane: {lipids: {POPC: 1}, margin_A: .inf}\n", "margin_A must be positive"),
    (PDB + "membrane: {lipids: {upper: {POPC: 1}, lower: {POPS: 1}}, orientation: memembed}\n", "N-terminus"),
    (POPC + "solvent: {buffer_A: 12}\n", "membrane.margin_A"),
    (POPC + "md: {engine: openmm}\n", "Berendsen"),
    (PDB + "membrane: {lipid: {POPC: 1}}\n", "did you mean 'lipids'"),
    ("input: {parm7: a.parm7, rst7: a.rst7}\nmembrane: {lipids: {POPC: 1}}\n", "used as it is"),
])
def test_settings_that_cannot_work_are_refused(tmp_path: Path, text: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        _config(tmp_path, text)


def test_the_two_leaflets() -> None:
    from mdflow.membrane import leaflets
    assert leaflets({"POPE": 3, "POPG": 1}) == ({"POPE": 3, "POPG": 1},) * 2
    assert leaflets({"upper": {"POPC": 1}, "lower": {"POPS": 1}}) == ({"POPS": 1}, {"POPC": 1})    # lower first


def test_lipids_are_told_from_ligands_of_the_same_name() -> None:
    from mdflow.membrane import lipid_molecules, lipid_residues
    protein = [("ALA", 10), ("PC", 21), ("OL", 50)]                 # a ligand called PC, a lone oleate
    bilayer = protein + LIPID * 40 + [("CHL", 74)] * 3 + [("WAT", 3)] * 5
    found = lipid_molecules(bilayer)
    assert len(found) == 43 and found[0] == range(3, 6) and found[-1] == range(125, 126)
    assert sum(lipid_residues(bilayer)) == 123 and not any(lipid_residues(bilayer)[:3])
    assert lipid_molecules(protein + LIPID * 4 + [("CHL", 74)]) == []       # bound lipids, no bilayer


def test_the_pressure_coupling_of_each_stage(tmp_path: Path) -> None:
    from mdflow import render
    from mdflow.amber_input import parse_mdin
    from mdflow.membrane import coupling
    common = dict(dt=0.002, cut=10.0, gamma_ln=1.0, barostat=1, ntpr=1, ntwx=1, ntwr=1, nstlim=10, nmropt=0, ig=1,
                  temp=300.0, restraint_wt=1.0, restraint_mask=":1", irest=1, ntx=5, tol=1e-6, dsum_tol=1e-6)
    membrane, water = coupling(_config(tmp_path, POPC)), coupling(_config(tmp_path, PDB))
    assert water == {}
    for name in ("eq_npt.in.j2", "pr.in.j2"):
        text = render.render(name, {**common, **membrane})
        for setting in ("ntp=3", "csurften=3", "gamma_ten=0.0", "ninterface=2", "taup=1.0", "barostat=1", "ntb=2"):
            assert setting in text, (name, setting)
        with pytest.raises(ValueError):                             # the OpenMM engine must not ignore them
            parse_mdin(text)
        assert "ntp=1, barostat=1" in render.render(name, common)


def test_restrained_stages_of_a_membrane_run_with_pmemd(tmp_path: Path, monkeypatch) -> None:
    """Before each restrained stage the pipeline reads the restraints from the input of pmemd, which
    has the settings of the bilayer in it as well."""
    pytest.importorskip("openmm")
    from test_imaging import _two_chains

    from mdflow import mdstage, render
    from mdflow.membrane import coupling
    from mdflow.openmm_engine import write_rst7
    parm, true, split = _two_chains(tmp_path)
    write_rst7(str(tmp_path / "start.rst7"), split, None, [40.0] * 3 + [90.0] * 3, 0.0, "t")
    text = render.render("eq_npt.in.j2", dict(
        dt=0.002, cut=10.0, gamma_ln=1.0, barostat=1, ntpr=1, ntwx=1, ntwr=1, nstlim=10, nmropt=0, ig=1, temp=300.0,
        restraint_wt=10.0, restraint_mask=":1-2", irest=1, ntx=5, **coupling(_config(tmp_path, POPC))))
    calls = []
    monkeypatch.setattr(mdstage, "record_run", lambda *args, **kwargs: None)
    mdstage.run_segments(tmp_path, ["md2"], {"md2": text}, parm, tmp_path / "start.rst7", ["pmemd.cuda"],
                         lambda cmd, cwd: calls.append(cmd), ref=True, validate=lambda d, stem: bool(calls))
    assert len(calls) == 1 and (tmp_path / "md2.in").read_text() == text


def _parm(path: Path, residues) -> Path:
    """The sections of a parm7 that give residue names and sizes."""
    first, names, pointers = 1, [], []
    for name, n in residues:
        names.append(f"{name:<4s}")
        pointers.append(f"{first:8d}")
        first += n

    def rows(items, per):
        return "".join("".join(items[i:i + per]) + "\n" for i in range(0, len(items), per))
    path.write_text("%FLAG POINTERS\n%FORMAT(10I8)\n" + rows([f"{first - 1:8d}"] + ["       0"] * 30, 10)
                    + "%FLAG RESIDUE_LABEL\n%FORMAT(20a4)\n" + rows(names, 20)
                    + "%FLAG RESIDUE_POINTER\n%FORMAT(10I8)\n" + rows(pointers, 10) + "%FLAG END\n")
    return path


def test_lipids_move_with_the_solvent_and_are_not_restrained(tmp_path: Path) -> None:
    from mdflow import pdb
    parm = _parm(tmp_path / "m.parm7", [("ALA", 10), ("PC", 21)] + LIPID * 40 + [("Na+", 1)] + [("WAT", 3)] * 4)
    assert pdb.parm_solute_residue_count(parm) == 2
    pdb.check_solute_prefix(parm, 2)
    assert pdb.solvent_mask(parm, ":WAT,Na+,Cl-") == ":WAT,Na+,Cl-,OL,PA,PC&!:2"


def test_a_bilayer_needs_its_section_and_the_section_a_bilayer(tmp_path: Path) -> None:
    from mdflow.membrane import check_presence
    given = "input: {parm7: a.parm7, rst7: a.rst7}\n"
    lipids = _parm(tmp_path / "m.parm7", [("ALA", 10)] + LIPID * 40)
    water = _parm(tmp_path / "w.parm7", [("ALA", 10)] + [("WAT", 3)] * 4)
    check_presence(_config(tmp_path, given + "membrane: {}\n"), lipids)
    check_presence(_config(tmp_path, given), water)
    with pytest.raises(ValueError, match="membrane: {}"):
        check_presence(_config(tmp_path, given), lipids)
    with pytest.raises(ValueError, match="holds no bilayer"):
        check_presence(_config(tmp_path, given + "membrane: {}\n"), water)


@pytest.mark.parametrize("shift", [0.0, 37.0, -50.0])
def test_the_bilayer_is_measured_also_across_the_face_of_the_box(shift: float) -> None:
    from mdflow.membrane import Bilayer
    box, residues, xyz, phosphorus = [60.0, 50.0, 80.0], [], [], []
    for i in range(40):
        side = 1 if i % 2 else -1
        for name, n in LIPID:
            z = np.full(n, side * 9.0)
            if name == "PC":
                phosphorus.append(sum(r[1] for r in residues))
                z[:] = side * 19.0
            residues.append((name, n))
            xyz += [[i, i, v] for v in z]
    for z in (0.0, 5.0, 30.0, -30.0):
        residues.append(("WAT", 3))
        xyz += [[0, 0, z]] * 3
    xyz = np.array(xyz, dtype=float)
    xyz[:, 2] = np.mod(xyz[:, 2] + shift, box[2])
    found = Bilayer(residues, phosphorus).measure(xyz, box)
    assert (found["area_A2"], found["upper"], found["lower"], found["core_water"]) == (3000.0, 20, 20, 2)
    assert found["thickness_A"] == pytest.approx(38.0, abs=0.01)


def _line(i: int, name: str, residue: str, number: int, x) -> str:
    return f"ATOM  {i:5d} {name:<4s} {residue:<3s}  {number:4d}    {x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00\n"


def test_every_lipid_gets_its_own_ter(tmp_path: Path) -> None:
    from mdflow.membrane import separate_lipids
    lines, k = [], 0
    for number, (name, n) in enumerate([("ALA", 5)] + LIPID * 33 + [("WAT", 3)] * 2, start=1):
        for _ in range(n):
            k += 1
            lines.append(_line(k % 100000, "C1", name, number, (0, 0, 0)))
    path = tmp_path / "x.pdb"
    path.write_text("".join(lines))
    separate_lipids(path)
    out = path.read_text().splitlines()
    ters = [i for i, line in enumerate(out) if line.startswith("TER")]
    assert len(ters) == 34                                          # after the protein and after each lipid
    assert [out[i + 1][17:20].strip() for i in ters] == ["PA"] * 33 + ["WAT"]
    assert [out[i - 1][17:20].strip() for i in ters] == ["ALA"] + ["OL"] * 33
    assert [line for line in out if not line.startswith("TER")] == [line.rstrip("\n") for line in lines]


FAKE = '''#!{python}
import sys
args = sys.argv[1:]
open("args.txt", "w").write(" ".join(args))
own = [l for l in open("solute.pdb") if l.startswith("ATOM")]
moved = [l[:17] + "XXX" + l[20:30] + "%8.3f" % (float(l[30:38]) + 2.0) + l[38:46] + "%8.3f" % (float(l[46:54]) + {dz}) + l[54:] for l in own]
rest = ["ATOM      1  C1  {lipid:<3s}   1    %8.3f%8.3f%8.3f  1.00  0.00\\n" % (12, 0, 0), "ATOM      2  O   WAT   2      20.000  20.000  20.000\\n"]
open("packed.pdb", "w").writelines(moved + rest)
open("packmol.inp", "w").write("tolerance 2.0\\npbc -30.0 -31.0 -40.0 30.0 31.0 42.0\\n")
'''


def _pack(tmp_path: Path, monkeypatch, dz=0.0, lipid="PA", text="{POPE: 3, POPG: 1}"):
    import os
    import sys
    from mdflow.membrane import pack
    tool = tmp_path / "bin" / "packmol-memgen"
    tool.parent.mkdir()
    tool.write_text(FAKE.format(python=sys.executable, dz=dz, lipid=lipid))
    tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tool.parent}{os.pathsep}{os.environ['PATH']}")
    solute = tmp_path / "dry.pdb"
    solute.write_text("".join(_line(i, n, "GPP", 7, v) for i, (n, v) in enumerate(
        [("C1", (0, 0, 0)), ("C2", (1.5, 0, 0)), ("H1", (0, 1, 0)), ("O1", (0, 0, 1.4))], start=1)) + "END\n")
    return pack(_config(tmp_path, PDB + f"membrane: {{lipids: {text}}}\n"), solute, tmp_path / "packing")


def test_the_solute_keeps_its_names_and_moves_with_the_packing(tmp_path: Path, monkeypatch) -> None:
    out, box = _pack(tmp_path, monkeypatch)
    lines = out.read_text().splitlines()
    assert box == [60.0, 62.0, 82.0]
    assert [line[17:20] for line in lines] == ["GPP"] * 4 + ["PA ", "WAT"]
    assert [float(line[30:38]) for line in lines[:4]] == [2.0, 3.5, 2.0, 2.0]
    args = (tmp_path / "packing" / "args.txt").read_text()
    assert "--lipids POPE:POPG --ratio 3:1" in args and "--preoriented" in args and "--pbc" in args


def test_the_leaflets_go_to_the_builder_lower_first(tmp_path: Path, monkeypatch) -> None:
    _pack(tmp_path, monkeypatch, text="{upper: {POPC: 1}, lower: {POPE: 2, POPS: 1}}")
    assert "--lipids POPE:POPS//POPC --ratio 2:1//1" in (tmp_path / "packing" / "args.txt").read_text()


@pytest.mark.parametrize("change, message", [
    ({"dz": 1.0}, "along the normal"),
    ({"lipid": "WAT"}, "holds no lipid"),
])
def test_a_packing_that_went_wrong_is_refused(tmp_path: Path, monkeypatch, change, message) -> None:
    with pytest.raises(RuntimeError, match=message):
        _pack(tmp_path, monkeypatch, **change)


def _ring_system(chain, ring_residue=("PHE", 6), shift=0.0):
    """32 lipids far from a flat ring of six atoms at the origin, and two bonded atoms of the first tail
    at the positions `chain`."""
    import parmed as pmd
    top, xyz = pmd.Structure(), []

    def add(name, n, number, where):
        atoms = [pmd.Atom(name=f"C{k}", atomic_number=6) for k in range(n)]
        for atom, x in zip(atoms, where):
            top.add_atom(atom, name, number)
            xyz.append(x)
        return atoms

    def bond(atoms):
        top.bonds.extend(pmd.Bond(a, b) for a, b in atoms)
    turn = np.arange(6) * np.pi / 3
    corners = np.stack([1.39 * np.cos(turn), 1.39 * np.sin(turn), 0 * turn], axis=1)
    name, n = ring_residue
    far = [[40 + 3 * k, 40, 0] for k in range(n - 6)]
    ring = add(name, n, 1, [*corners, *far]) if name == "PHE" else None
    number = 2
    for i in range(32):
        for k, (lipid, size) in enumerate(LIPID):
            where = [[20 + i, 20 + 3 * k, 20 + j] for j in range(size)]
            if i == k == 0:
                where[:2] = chain
            atoms = add(lipid, size, number, where)
            if i == k == 0:
                bond([atoms[:2]])
            number += 1
    if ring is None:
        ring = add(name, n, number, [*corners, *far])
    bond((ring[k], ring[(k + 1) % 6]) for k in range(6))
    top.coordinates = np.array(xyz, dtype=float) + shift
    top.box = [100.0, 100.0, 100.0, 90.0, 90.0, 90.0]
    return top


@pytest.mark.parametrize("shift", [0.0, 99.5])
@pytest.mark.parametrize("chain, pierced", [
    ([[0.2, 0.1, -0.7], [0.0, 0.3, 0.8]], True),         # through the ring
    ([[2.0, 0.0, -0.7], [2.0, 0.0, 0.8]], False),        # beside it, 0.9 A from an atom
    ([[0.0, 0.0, 0.8], [0.0, 0.0, 2.3]], False),         # above it
])
def test_a_lipid_through_a_ring_is_found(chain, pierced, shift) -> None:
    from mdflow.membrane import pierced_rings
    assert pierced_rings(_ring_system(chain, shift=shift)) == (["PHE 1 by PA 2"] if pierced else [])
    assert pierced_rings(_ring_system(chain, ("CHL", 74), shift)) == (["CHL 97 by PA 1"] if pierced else [])


def _lipid_with_marks():
    """32 lipids of dummy atoms. The first OL has a double bond, C2=C3 between C1 and C4, and a
    stereocentre C10 with the partners C11, C12, C13 and a hydrogen."""
    import parmed as pmd
    top, number = pmd.Structure(), 1
    for i in range(32):
        for name, n in LIPID:
            for k in range(1, n + 1):
                top.add_atom(pmd.Atom(name=f"C{k}", atomic_number=6), name, number)
            number += 1
    first = {a.name: a for a in top.residues[2].atoms}
    for name in ("C5", "C6", "C14"):
        first[name].atomic_number = 1
    for a, b in (pair.split() for pair in ("C1 C2", "C2 C3", "C3 C4", "C2 C5", "C3 C6", "C10 C11", "C10 C12", "C10 C13", "C10 C14")):
        top.bonds.append(pmd.Bond(first[a], first[b]))
    return top, {name: a.idx for name, a in first.items()}


@pytest.mark.parametrize("shift", [0.0, 59.5])
def test_the_minimisation_holds_the_configuration_of_the_lipids(shift, monkeypatch) -> None:
    from types import SimpleNamespace

    from mdflow import minimize, topology
    from mdflow.amber_input import parse_disang
    from mdflow.membrane import hold_configurations, lipid_configurations, torsions
    top, at = _lipid_with_marks()
    quads = lipid_configurations(top)
    assert quads == [tuple(at[n] for n in names) for names in (
        ("C1", "C2", "C3", "C4"), ("C11", "C10", "C12", "C13"), ("C11", "C10", "C12", "C14"))]
    xyz, box = np.zeros((len(top.atoms), 3)), [60.0, 60.0, 60.0]
    for name, x in {"C1": (-0.7, 1.2, 0), "C2": (0, 0, 0), "C3": (1.3, 0, 0), "C4": (2.0, 1.2, 0), "C10": (0, 0, 9),
                    "C11": (0, 0, 10.5), "C12": (1.4, 0, 8.5), "C13": (-0.7, 1.2, 8.5), "C14": (-0.5, -0.9, 8.6)}.items():
        xyz[at[name]] = x
    trans, mirror, slipped = xyz.copy(), xyz.copy(), xyz.copy()
    trans[at["C4"]] = (2.0, -1.2, 0)
    mirror[at["C13"]], mirror[at["C14"]] = (-0.7, -1.2, 8.5), (-0.5, 0.9, 8.6)
    slipped[at["C14"]] = (-0.2, 0.9, 8.0)        # only the hydrogen went to the other side
    xyz, trans, mirror, slipped = (np.mod(x + shift, 60.0) for x in (xyz, trans, mirror, slipped))      # atoms on both sides of a face
    before = torsions(xyz, quads, box)
    assert before[0] == pytest.approx(0.0, abs=1e-6) and abs(before[1]) == pytest.approx(120, abs=5)

    held = parse_disang(hold_configurations(quads, before), for_openmm=False)
    assert [r.iat for r in held] == [[i + 1 for i in quad] for quad in quads]
    assert (held[0].r2, held[0].r3, held[0].rk2) == (-20.0, 20.0, 100.0)
    with pytest.raises(ValueError, match="only distances"):
        parse_disang(hold_configurations(quads, before))

    for after, message in ((xyz, None), (trans, "1 double.* OL 3 C2"), (mirror, "1 double.* OL 3 C10"),
                           (slipped, "1 double.* OL 3 C10")):
        monkeypatch.setattr(topology, "_read_restart", lambda _: SimpleNamespace(coordinates=after, box=box))
        if message is None:
            minimize._check_lipids(top, quads, before, Path("min2.rst7"))
        else:
            with pytest.raises(RuntimeError, match=message):
                minimize._check_lipids(top, quads, before, Path("min2.rst7"))


def test_mmpbsa_is_skipped(tmp_path: Path) -> None:
    from mdflow import pipeline
    assert "bilayer" in pipeline.skip_reason(_config(tmp_path, POPC), "mmpbsa")
    assert pipeline.skip_reason(_config(tmp_path, PDB), "mmpbsa") is None
    assert "mmpbsa" in pipeline.script_options(_config(tmp_path, POPC))["skip"]
    from mdflow.sites.runner import render_submit_script
    for text, needed in ((POPC, True), (PDB, False)):
        script = render_submit_script({"scheduler": "local"}, tmp_path, tmp_path / "system.yaml",
                                      **pipeline.script_options(_config(tmp_path, text)))
        assert ("packmol-memgen" in script) is needed
    assert pipeline.status(tmp_path, _config(tmp_path, POPC))["mmpbsa"].startswith("skipped")


def test_the_series_holds_every_frame_of_every_stage(tmp_path: Path, monkeypatch) -> None:
    from types import SimpleNamespace

    from parmed.amber import NetCDFTraj

    from mdflow import analysis
    from mdflow.membrane import write_series
    residues = [(name, n) for i in range(40) for name, n in LIPID] + [("WAT", 3)]
    atoms = [SimpleNamespace(idx=k, atomic_number=15 if name == "PC" and i == 0 else 6)
             for k, (name, i) in enumerate((name, i) for name, n in residues for i in range(n))]
    top = SimpleNamespace(atoms=atoms, residues=[SimpleNamespace(name=n, atoms=[None] * k) for n, k in residues])
    monkeypatch.setattr(analysis, "load_topology", lambda path: top)
    side = np.concatenate([np.full(134, 1 if i % 2 else -1) for i in range(40)] + [np.full(3, 0)])
    head = np.concatenate([np.repeat([9.0, 19.0, 9.0], [46, 38, 50])] * 40 + [np.zeros(3)])
    for stage, name, times in (("c_eq", "md2", [10.0, 20.0]), ("c_eq", "md10", [30.0]), ("f_pr", "md", [40.0])):
        (tmp_path / stage).mkdir(exist_ok=True)
        out = NetCDFTraj.open_new(str(tmp_path / stage / f"{name}.nc"), len(atoms), box=True)
        for time in times:
            out.add_coordinates(np.stack([np.zeros(len(atoms)), np.zeros(len(atoms)), side * head], axis=1))
            out.add_box([50.0 + time / 10, 50.0, 80.0, 90.0, 90.0, 90.0])
            out.add_time(time)
        out.close()
    lines = write_series(tmp_path / "a.parm7", tmp_path).read_text().splitlines()
    assert [line.split("\t")[:4] for line in lines[1:]] == [
        ["c_eq", "10.0", "2550.0", "38.0"], ["c_eq", "20.0", "2600.0", "38.0"],
        ["c_eq", "30.0", "2650.0", "38.0"], ["f_pr", "40.0", "2700.0", "38.0"]]
    with pytest.raises(FileNotFoundError):
        (tmp_path / "empty").mkdir()
        write_series(tmp_path / "a.parm7", tmp_path / "empty")


def test_review_regressions(tmp_path: Path, monkeypatch) -> None:
    """Regressions found in the pre-release review of membrane support."""
    from types import SimpleNamespace
    import json
    from mdflow import minimize, pdb, pipeline, topology
    from mdflow.membrane import Bilayer, check_orthogonal_box, pack, pierced_rings, torsions

    # 1. Input inside a_top/packing is refused before prepare removes that directory
    pack_dir = tmp_path / "a_top" / "packing"
    pack_dir.mkdir(parents=True)
    inp = pack_dir / "complex.pdb"
    inp.write_text(_line(1, "CA", "ALA", 1, (0, 0, 0)) + "END\n")
    cfg = _config(tmp_path, "input: {pdb: a_top/packing/complex.pdb}\nmembrane: {lipids: {POPC: 1}}\n")
    with pytest.raises(ValueError, match="a_top/packing"):
        topology.prepare_topology(cfg, tmp_path)
    assert inp.is_file()

    # 2. topology_residue_sources skips Lipid21 bilayer residues (mmCIF prepare & chain-ID restraints)
    sol_pdb = tmp_path / "sol.pdb"
    sol_pdb.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    fake_top = SimpleNamespace(
        name=str(tmp_path / "complex.parm7"),
        residues=[SimpleNamespace(idx=0, name="ALA", atoms=[SimpleNamespace(name="CA")])]
        + [SimpleNamespace(idx=1 + 3 * i + k, name=n, atoms=[SimpleNamespace(name="C")] * sz)
           for i in range(32) for k, (n, sz) in enumerate(LIPID)],
    )
    assert pdb.topology_residue_chains(fake_top, sol_pdb) == {1: "A"}

    # 3. pack keeps solute TER boundaries
    tool = tmp_path / "bin" / "packmol-memgen"
    tool.parent.mkdir()
    import os
    import sys
    tool.write_text(FAKE.format(python=sys.executable, dz=0.0, lipid="PA"))
    tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tool.parent}{os.pathsep}{os.environ['PATH']}")
    two_chain = tmp_path / "dry_two.pdb"
    two_chain.write_text(
        _line(1, "C1", "ALA", 1, (0, 0, 0)) + _line(2, "C2", "ALA", 1, (1.5, 0, 0)) + "TER\n"
        + _line(3, "C1", "GLY", 2, (0, 1, 0)) + _line(4, "C2", "GLY", 2, (0, 0, 1.4)) + "TER\n" + "END\n"
    )
    packed_out, _ = pack(_config(tmp_path, POPC), two_chain, tmp_path / "p_ter")
    packed_lines = packed_out.read_text().splitlines()
    assert [i for i, l in enumerate(packed_lines) if l.startswith("TER")] == [2, 5]

    # 4. Failed lipid configuration check in minimize blocks final_restart and status
    b_min = tmp_path / "rep01" / "b_min"
    b_min.mkdir(parents=True)
    (b_min / "min2.out").write_text("Total wall time: 1.0 s\n")
    (b_min / "min2.rst7").write_text("nonempty\n")
    (b_min / "min_summary.json").write_text(json.dumps({"lipids_ok": False}))
    mcfg = _config(tmp_path, POPC)
    assert pipeline.final_restart(mcfg, tmp_path / "rep01", "minimize") is None
    assert pipeline.status(tmp_path, mcfg, tmp_path / "rep01")["minimize"] is False
    (b_min / "min_summary.json").write_text(json.dumps({"lipids_ok": True}))
    assert pipeline.final_restart(mcfg, tmp_path / "rep01", "minimize") == b_min / "min2.rst7"

    # 5. Removing membrane from system.yaml is caught by check_prepare_reuse
    a_top = tmp_path / "reuse" / "a_top"
    a_top.mkdir(parents=True)
    (tmp_path / "complex.pdb").write_text(_line(1, "CA", "ALA", 1, (0, 0, 0)) + "END\n")
    m_fp = topology.prepare_fingerprint(_config(tmp_path, POPC))
    (a_top / "prepare_summary.json").write_text(json.dumps({"built_from": m_fp}))
    with pytest.raises(RuntimeError, match="membrane"):
        topology.check_prepare_reuse(_config(tmp_path, PDB), a_top)

    # 6. pierced_rings catches rings wrapped atom by atom across periodic boundaries
    sys_wrapped = _ring_system([[0.2, 0.1, -0.7], [0.0, 0.3, 0.8]], shift=0.0)
    sys_wrapped.coordinates = np.mod(np.asarray(sys_wrapped.coordinates), 100.0)
    assert pierced_rings(sys_wrapped) == ["PHE 1 by PA 2"]

    # 7. Non-orthogonal and non-finite boxes are refused
    with pytest.raises(ValueError, match="orthogonal"):
        check_orthogonal_box([60.0, 50.0, 80.0, 90.0, 90.0, 60.0])
    with pytest.raises(ValueError, match="finite and positive"):
        check_orthogonal_box([60.0, float("inf"), 80.0])

    # 8. Degenerate lipid torsion (coincident atoms) yields NaN and fails _check_lipids
    top_deg, at = _lipid_with_marks()
    quads = [(at["C1"], at["C2"], at["C3"], at["C4"])]
    xyz_deg = np.zeros((len(top_deg.atoms), 3))
    vals_deg = torsions(xyz_deg, quads, [60.0, 60.0, 60.0])
    assert np.isnan(vals_deg[0])
    monkeypatch.setattr(topology, "_read_restart", lambda _: SimpleNamespace(coordinates=xyz_deg, box=[60.0, 60.0, 60.0]))
    with pytest.raises(RuntimeError, match="changed the configuration"):
        minimize._check_lipids(top_deg, quads, np.array([0.0]), Path("min2.rst7"))

    # 9. Bilayer recognizes SOL water and refuses fewer than MIN_BILAYER_LIPIDS
    with pytest.raises(ValueError, match="no Lipid21 bilayer"):
        Bilayer([("ALA", 10)] + LIPID * 2, [])
    residues = LIPID * 32 + [("SOL", 3)]
    p_idx = [sum(r[1] for r in residues[:3 * i + 1]) for i in range(32)]
    xyz_sol = np.zeros((sum(r[1] for r in residues), 3))
    for i in range(32):
        side = 1 if i % 2 else -1
        s0 = sum(r[1] for r in residues[:3 * i])
        xyz_sol[s0:s0 + 134, 2] = side * 12.0
        xyz_sol[p_idx[i], 2] = side * 19.0
    assert Bilayer(residues, p_idx).measure(xyz_sol, [60.0, 60.0, 80.0])["core_water"] == 1
