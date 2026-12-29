"""Systems with a planar lipid bilayer (section `membrane` of system.yaml).

The bilayer lies in the xy plane. Its lipids are Lipid21 residues and count as solvent: they move in
the first minimisation, carry no positional restraint and stand after the solute in the topology.
`pack` builds the bilayer and its water around the solute with packmol-memgen, which comes with
AmberTools. x and y are coupled to the pressure together and z on its own (Berendsen, no surface
tension), the settings with which Lipid21 was validated (doi 10.1021/acs.jctc.1c01217).
"""
from __future__ import annotations

import math
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

from . import defaults
from .defaults import LIPID21_HEADS, LIPID21_STEROLS, LIPID21_TAILS

EXAMPLES = ("bacterial inner membrane {POPE: 3, POPG: 1}; endoplasmic reticulum {POPC: 2, POPE: 1}; "
            "a plain test bilayer {POPC: 1}")


def has_membrane(cfg: Dict[str, Any]) -> bool:
    """Whether system.yaml has a `membrane` section."""
    return "membrane" in (cfg.get("_user") or {})


# -----------------------------------------------------------------------------
# settings
# -----------------------------------------------------------------------------

def _leaflet(value: Any, where: str) -> Dict[str, float]:
    if not isinstance(value, dict) or not value:
        raise ValueError(f"{where} must map lipid names to their proportions, e.g. {{POPE: 3, POPG: 1}}")
    for name, share in value.items():
        if not isinstance(name, str) or type(share) not in (int, float) or not (math.isfinite(share) and share > 0):
            raise ValueError(f"{where}: {name!r}: {share!r} is not a lipid name with a positive number")
    return dict(value)


def leaflets(lipids: Any, where: str = "membrane.lipids") -> Tuple[Dict[str, float], Dict[str, float]]:
    """The proportions of the lipids in the lower and in the upper leaflet."""
    if isinstance(lipids, dict) and set(lipids) & {"upper", "lower"}:
        if set(lipids) != {"upper", "lower"}:
            raise ValueError(f"{where}: give both upper and lower, or one composition for both leaflets")
        return _leaflet(lipids["lower"], f"{where}.lower"), _leaflet(lipids["upper"], f"{where}.upper")
    both = _leaflet(lipids, where)
    return both, both


def apply_settings(cfg: Dict[str, Any], user_cfg: Dict[str, Any], path: Path) -> None:
    """Check the `membrane` section, and give the keys that system.yaml leaves out the values that
    belong to a bilayer in place of those for a system in water."""
    if "membrane" not in user_cfg:
        return
    written = user_cfg["membrane"]
    if cfg["md"]["engine"] == "openmm":
        raise ValueError(f"{path}: md.engine: openmm does not run membrane systems. Lipid21 was validated with "
                         f"Berendsen pressure coupling, which OpenMM does not have. Use pmemd or sander")
    if cfg["input"]["parm7"]:
        if written:
            raise ValueError(f"{path}: membrane.{next(iter(written))} would have no effect: input.parm7 is used as "
                             f"it is. Write 'membrane: {{}}' for a topology that holds a bilayer")
    else:
        if not written.get("lipids"):
            raise ValueError(f"{path}: membrane.lipids is required. The composition depends on the organism and on "
                             f"the membrane, so mdflow has no default. Starting points: {EXAMPLES}")
        lower, upper = leaflets(written["lipids"], f"{path}: membrane.lipids")
        mem = cfg["membrane"]
        if mem["orientation"] not in ("input", "memembed"):
            raise ValueError(f"{path}: membrane.orientation must be input or memembed, got {mem['orientation']!r}")
        if mem["orientation"] == "memembed" and lower != upper:
            raise ValueError(f"{path}: membrane.orientation: memembed always puts the N-terminus on the lower side, so "
                             f"the leaflets could be exchanged. Orient the protein first, and use orientation: input")
        for key in ("margin_A", "water_A"):
            if not (math.isfinite(mem[key]) and mem[key] > 0):
                raise ValueError(f"{path}: membrane.{key} must be positive")
        if (user_cfg.get("solvent") or {}).get("buffer_A") is not None:
            raise ValueError(f"{path}: solvent.buffer_A has no effect with a membrane. Set membrane.margin_A "
                             f"(beside the protein) and membrane.water_A (above and below)")
        given = user_cfg.get("forcefield") or {}
        if given.get("water") in (None, defaults.MEMBRANE_FORCEFIELD["water"]):
            for key, value in defaults.MEMBRANE_FORCEFIELD.items():
                if given.get(key) is None:
                    cfg["forcefield"][key] = value
        else:
            print(f"[mdflow] Warning: Lipid21 was validated with TIP3P water, not {given['water']}", file=sys.stderr)
    # pmemd.MPI with nmropt=1 can crash when conjugate gradients start while lipids still overlap
    first = cfg["md"]["minimize"]["stage1"]
    if (((user_cfg.get("md") or {}).get("minimize") or {}).get("stage1") or {}).get("ncyc") is None:
        first["ncyc"] = first["maxcyc"]
    for stage in ("equilibrate", "rest_pr", "pre_pr", "production"):
        given = (user_cfg.get("md") or {}).get(stage) or {}
        for key, value in defaults.MEMBRANE_MD.items():
            if given.get(key) is None:
                cfg["md"][stage][key] = value
        if cfg["md"][stage]["barostat"] != 1:
            print(f"[mdflow] Warning: md.{stage}.barostat: {cfg['md'][stage]['barostat']} lowers the area per lipid "
                  f"of Lipid21 by about 4 A^2; it was validated with barostat: 1", file=sys.stderr)


def coupling(cfg: Dict[str, Any]) -> Dict[str, str]:
    """What the templates of the NPT stages write for `ntp`: with a membrane, x and y are scaled together
    and z on its own, for the two interfaces of one bilayer without surface tension."""
    if not has_membrane(cfg):
        return {}
    return {"ntp": f"3, csurften=3, gamma_ten=0.0, ninterface=2, taup={defaults.MEMBRANE_TAUP_PS}"}


# -----------------------------------------------------------------------------
# lipids of a topology
# -----------------------------------------------------------------------------

def lipid_molecules(residues: Sequence[Tuple[str, int]]) -> List[range]:
    """The residue ranges of the Lipid21 molecules among (name, number of atoms), or none if there
    are too few for a bilayer: a phospholipid is a tail, a head and a tail."""
    found, phospholipids, i = [], 0, 0

    def is_in(table, k):
        return k < len(residues) and table.get(residues[k][0]) == residues[k][1]
    while i < len(residues):
        if is_in(LIPID21_TAILS, i) and is_in(LIPID21_HEADS, i + 1) and is_in(LIPID21_TAILS, i + 2):
            found.append(range(i, i + 3))
            phospholipids += 1
        elif is_in(LIPID21_STEROLS, i):
            found.append(range(i, i + 1))
        i = found[-1].stop if found and found[-1].stop > i else i + 1
    return found if phospholipids >= defaults.MIN_BILAYER_LIPIDS else []


def lipid_residues(residues: Sequence[Tuple[str, int]]) -> List[bool]:
    """For each residue, whether it belongs to a lipid of the bilayer."""
    out = [False] * len(residues)
    for molecule in lipid_molecules(residues):
        for i in molecule:
            out[i] = True
    return out


def check_presence(cfg: Dict[str, Any], parm: Path) -> None:
    """A topology with a bilayer needs the section `membrane`, and the other way round: without it the
    box would be coupled to the pressure as a system in water."""
    from .pdb import parm_residues
    n = len(lipid_molecules(parm_residues(parm)))
    if n and not has_membrane(cfg):
        raise ValueError(f"{parm} holds {n} Lipid21 molecules. Write 'membrane: {{}}' in system.yaml, so that the "
                         f"stages couple the plane of the bilayer and its normal to the pressure separately")
    if not n and has_membrane(cfg):
        raise ValueError(f"{parm} holds no bilayer of Lipid21 residues (a tail, a head and a tail residue per "
                         f"lipid), so the section membrane cannot apply")


def lipid_configurations(top) -> List[Tuple[int, int, int, int]]:
    """Four atom indices, whose torsion tells cis from trans and one enantiomer from the other: one set
    for every double bond of the bilayer, and two for every stereocentre. The second holds the fourth
    partner, which can pass between the other three while those keep their places."""
    out = []
    for molecule in lipid_molecules([(r.name, len(r.atoms)) for r in top.residues]):
        for atom in (a for k in molecule for a in top.residues[k].atoms if a.atomic_number == 6):
            heavy = sorted((b for b in atom.bond_partners if b.atomic_number > 1), key=lambda b: b.idx)
            methyls = [b for b in heavy if sum(x.atomic_number == 1 for x in b.bond_partners) == 3]
            if len(atom.bond_partners) == 4 and len(heavy) > 2 and len(methyls) < 2:
                fourth = next(b for b in atom.bond_partners if b not in heavy[:3])
                out += [(heavy[0].idx, atom.idx, heavy[1].idx, b.idx) for b in (heavy[2], fourth)]
            if len(atom.bond_partners) == 3:
                for other in heavy:
                    if other.idx > atom.idx and other.atomic_number == 6 and len(other.bond_partners) == 3:
                        ends = [min(b.idx for b in x.bond_partners if b.atomic_number > 1 and b is not y)
                                for x, y in ((atom, other), (other, atom))]
                        out.append((ends[0], atom.idx, other.idx, ends[1]))
    return out


def check_orthogonal_box(box: Sequence[float] | None, where: str = "membrane") -> None:
    """Membrane area, thickness and nearest-image geometry require an orthogonal periodic box."""
    if box is None or len(box) < 3:
        raise ValueError(f"{where}: a periodic box is required for a membrane system")
    lengths = [float(v) for v in box[:3]]
    if not all(math.isfinite(v) and v > 0 for v in lengths):
        raise ValueError(f"{where}: box lengths must be finite and positive, got {lengths}")
    if len(box) >= 6:
        angles = [float(a) for a in box[3:6]]
        if not all(math.isfinite(a) and abs(a - 90.0) <= 0.1 for a in angles):
            raise ValueError(f"{where}: membrane systems require an orthogonal box (90 deg angles), got {angles}")


def torsions(xyz, quads: Sequence[Tuple[int, int, int, int]], box: Sequence[float]):
    """The torsions in degrees, between the nearest images of the atoms. Degenerate quadruples give NaN."""
    import numpy as np
    check_orthogonal_box(box, "torsions")
    x, size = np.asarray(xyz, dtype=float).reshape(-1, 3)[np.array(quads)], np.asarray(box[:3], dtype=float)
    a, b, c = (d - size * np.round(d / size) for d in (x[:, k + 1] - x[:, k] for k in range(3)))
    n, m = np.cross(a, b), np.cross(b, c)
    norm_b = np.linalg.norm(b, axis=1)
    bad = (norm_b < 1e-8) | (np.linalg.norm(n, axis=1) < 1e-8) | (np.linalg.norm(m, axis=1) < 1e-8)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.degrees(np.arctan2((np.cross(n, m) * b).sum(1) / norm_b, (n * m).sum(1)))
    out = np.asarray(out, dtype=float)
    out[bad] = np.nan
    return out


def hold_configurations(quads: Sequence[Tuple[int, int, int, int]], values) -> str:
    """Torsion restraints (disang) that keep `values` within 20 degrees. The first steps of the
    minimisation, which part the overlapping lipids of a packed bilayer, can turn a cis double bond."""
    return "".join(f"&rst iat={','.join(str(i + 1) for i in quad)}, r1={v - 180:.1f}, r2={v - 20:.1f}, "
                   f"r3={v + 20:.1f}, r4={v + 180:.1f}, rk2={defaults.LIPID_TORSION_K}, "
                   f"rk3={defaults.LIPID_TORSION_K}, /\n" for quad, v in zip(quads, values))


class Bilayer:
    """The atoms of a topology that show the state of its bilayer. `phosphorus`: the indices of P."""

    def __init__(self, residues: Sequence[Tuple[str, int]], phosphorus):
        import numpy as np
        from .pdb import WATER_NAMES
        ends = np.cumsum([n for _, n in residues])
        starts = ends - np.array([n for _, n in residues])
        inside = [k for molecule in lipid_molecules(residues) for k in molecule]
        if not inside:
            raise ValueError(f"no Lipid21 bilayer found (need at least {defaults.MIN_BILAYER_LIPIDS} phospholipids)")
        heads = {k for k in inside if residues[k][0] in LIPID21_HEADS}
        p = np.asarray(phosphorus, dtype=int)
        self.phosphorus = p[[k in heads for k in np.searchsorted(ends, p, side="right")]]
        self.tails = np.concatenate([np.arange(starts[k], ends[k]) for k in inside if residues[k][0] in LIPID21_TAILS])
        self.water = np.array([s for (name, _), s in zip(residues, starts) if name in WATER_NAMES], dtype=int)

    @classmethod
    def of(cls, top) -> "Bilayer":
        return cls([(r.name, len(r.atoms)) for r in top.residues], [a.idx for a in top.atoms if a.atomic_number == 15])

    def measure(self, xyz, box: Sequence[float]) -> Dict[str, Any]:
        """Area of the box, phospholipids per leaflet, distance of their phosphorus planes, and water
        molecules in the middle 20 A of the bilayer (pores of the protein included)."""
        import numpy as np
        check_orthogonal_box(box, "Bilayer.measure")
        z, edge = np.asarray(xyz, dtype=float).reshape(-1, 3)[:, 2], float(box[2])
        # the middle of the tails, also if the bilayer lies across the face of the box
        angle = 2 * np.pi * z[self.tails] / edge
        middle = np.arctan2(np.sin(angle).mean(), np.cos(angle).mean()) * edge / (2 * np.pi)

        def height(atoms):
            d = z[atoms] - middle
            return d - edge * np.round(d / edge)
        p = height(self.phosphorus)
        above, below = p[p > 0], p[p <= 0]
        return {"area_A2": round(float(box[0]) * float(box[1]), 1), "upper": len(above), "lower": len(below),
                "thickness_A": round(float(above.mean() - below.mean()), 2) if len(above) and len(below) else None,
                "core_water": int((np.abs(height(self.water)) < 10.0).sum())}


def write_series(parm: Path, rundir: Path) -> Path:
    """rundir/membrane.tsv: the state of the bilayer in every saved frame of the MD stages."""
    from .analysis import _nc, load_topology
    bilayer = Bilayer.of(load_topology(parm))
    rows = ["stage\ttime_ps\tarea_A2\tthickness_A\tupper\tlower\tcore_water\n"]
    for stage in ("c_eq", "d_rest_pr", "e_pre_pr", "f_pr"):
        # md.nc of f_pr joins the segments when there are several
        files = sorted((rundir / stage).glob("md[0-9]*.nc"), key=lambda p: int(p.stem[2:])) or \
            [p for p in [rundir / stage / "md.nc"] if p.is_file()]
        for path in files:
            with _nc(path) as saved:
                angles = saved["cell_angles"] if "cell_angles" in saved else None
                for k, time in enumerate(saved["time"][:]):
                    box = ([*saved["cell_lengths"][k], *angles[k]] if angles is not None
                           else saved["cell_lengths"][k])
                    found = bilayer.measure(saved["coordinates"][k], box)
                    rows.append(f"{stage}\t{float(time):.1f}\t{found['area_A2']}\t{found['thickness_A']}\t"
                                f"{found['upper']}\t{found['lower']}\t{found['core_water']}\n")
    if len(rows) == 1:
        raise FileNotFoundError(f"{rundir} has no trajectory of an MD stage yet")
    out = rundir / "membrane.tsv"
    out.write_text("".join(rows))
    return out


# -----------------------------------------------------------------------------
# building
# -----------------------------------------------------------------------------

def _atoms(path: Path) -> List[str]:
    return [line for line in path.read_text().splitlines(keepends=True) if line.startswith(("ATOM  ", "HETATM"))]


def _positions(lines: Sequence[str]):
    import numpy as np
    return np.array([[float(line[30 + 8 * k:38 + 8 * k]) for k in range(3)] for line in lines])


def pack(cfg: Dict[str, Any], solute: Path, directory: Path) -> Tuple[Path, List[float]]:
    """Surround `solute`, a PDB file with all hydrogens, with the bilayer and water of system.yaml.
    Returns a PDB file with the solute first, and the lengths of the periodic box."""
    import numpy as np
    mem = cfg["membrane"]
    lower, upper = leaflets(mem["lipids"])
    if shutil.which("packmol-memgen") is None:
        raise RuntimeError("packmol-memgen is not on PATH. It is part of AmberTools; or build the system elsewhere "
                           "and give it as input.parm7 with 'membrane: {}'")
    if directory.exists():
        shutil.rmtree(directory)
    directory.mkdir(parents=True)
    shutil.copy2(solute, directory / "solute.pdb")

    def both(text):
        # packmol-memgen reads LOWER//UPPER
        return text(lower) if lower == upper else f"{text(lower)}//{text(upper)}"
    cmd = ["packmol-memgen", "--pdb", "solute.pdb", "--notprotonate", "--nottrim", "--keepligs",
           "--lipids", both(":".join), "--ratio", both(lambda leaf: ":".join(f"{v:g}" for v in leaf.values())),
           "--dist", f"{mem['margin_A']:g}", "--dist_wat", f"{mem['water_A']:g}", "--pbc", "--nocounter",
           "--ffwat", "tip3p", "--fflip", "lipid21", "--noprogress", "--overwrite", "-o", "packed.pdb"]
    if mem["orientation"] == "input":
        cmd.append("--preoriented")
    print(f"[mdflow] $ {' '.join(cmd)}", flush=True, file=sys.stderr)
    with open(directory / "build.log", "w") as log:
        code = subprocess.run(cmd, cwd=str(directory), stdout=log, stderr=subprocess.STDOUT).returncode
    packed, script = directory / "packed.pdb", directory / "packmol.inp"
    if code or not packed.is_file() or not script.is_file():
        tail = "\n".join((directory / "build.log").read_text(errors="replace").splitlines()[-12:])
        raise RuntimeError(f"packmol-memgen failed in {directory} (exit {code}):\n{tail}")
    limits = re.search(r"^pbc\s+(.+)$", script.read_text(), re.M)
    if not limits:
        raise RuntimeError(f"{script} has no periodic box")
    values = [float(v) for v in limits.group(1).split()]
    box = [round(b - a, 3) for a, b in zip(values[:3], values[3:])]

    # packmol-memgen renames the solute, so its own lines (and TER boundaries) are kept and moved along
    own_all = [line for line in solute.read_text().splitlines(keepends=True)
               if line.startswith(("ATOM  ", "HETATM", "TER"))]
    own, lines = [line for line in own_all if line.startswith(("ATOM  ", "HETATM"))], _atoms(packed)
    a, b = _positions(own), _positions(lines[:len(own)])
    if len(b) != len(a):
        raise RuntimeError(f"{packed} has fewer atoms than the solute")
    u, _, v = np.linalg.svd((a - a.mean(0)).T @ (b - b.mean(0)))
    rotation = v.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(v.T @ u.T))]) @ u.T
    moved = (a - a.mean(0)) @ rotation.T + b.mean(0)
    if np.abs(moved - b).max() > 0.05:
        raise RuntimeError(f"{packed}: the first {len(own)} atoms are not the solute as it was given")
    if mem["orientation"] == "input" and np.abs(moved[:, 2] - a[:, 2]).max() > 0.05:
        raise RuntimeError(f"{packed}: packmol-memgen moved the solute along the normal of the membrane")

    known = {**LIPID21_TAILS, **LIPID21_HEADS, **LIPID21_STEROLS}
    rest = lines[len(own):]
    names = {line[17:21].strip() for line in rest}
    unknown = sorted(names - set(known) - {"WAT"})
    if unknown:
        raise ValueError(f"membrane.lipids: residue(s) {', '.join(unknown)} are not part of Lipid21. It has the tails "
                         f"{', '.join(LIPID21_TAILS)}, the heads {', '.join(LIPID21_HEADS)}, and cholesterol")
    if names <= {"WAT"}:
        raise RuntimeError(f"{packed} holds no lipid")
    out = directory.parent / "membrane.pdb"
    with open(out, "w") as fh:
        coords = iter(moved)
        for line in own_all:
            if line.startswith("TER"):
                fh.write(line)
            else:
                x = next(coords)
                fh.write(f"{line[:30]}{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}{line[54:]}")
        fh.writelines(rest)
    return out, box


def pierced_rings(top) -> List[str]:
    """Rings of five or six atoms with a bond through them: a ring of the solute with a bond of a lipid,
    or a ring of a sterol with any bond. The MD cannot undo this, while the minimisation separates
    atoms that are only too close."""
    import numpy as np
    from scipy.spatial import cKDTree
    from .pdb import solvent_flags
    table = [(r.name, len(r.atoms)) for r in top.residues]
    lipid = lipid_residues(table)
    part = [None if s and not lip else ("sterol" if r[0] in LIPID21_STEROLS else "lipid") if lip else "solute"
            for r, s, lip in zip(table, solvent_flags(table), lipid)]
    bonds = [(b.atom1.idx, b.atom2.idx) for b in top.bonds
             if min(b.atom1.atomic_number, b.atom2.atomic_number) > 1 and part[b.atom1.residue.idx]]
    of = {i: part[top.atoms[i].residue.idx] for bond in bonds for i in bond}
    near: Dict[int, List[int]] = {}
    for a, b in bonds:
        if of[a] != "lipid":
            near.setdefault(a, []).append(b)
            near.setdefault(b, []).append(a)
    rings: Dict[frozenset, List[int]] = {}

    def extend(path):
        for k in near[path[-1]]:
            if k == path[0] and len(path) > 4:
                rings.setdefault(frozenset(path), path)
            elif k > path[0] and k not in path and len(path) < 6:
                extend(path + [k])
    for start in near:
        extend([start])
    check_orthogonal_box(top.box, "pierced_rings")
    xyz, box = np.asarray(top.coordinates, dtype=float).reshape(-1, 3), np.asarray(top.box[:3], dtype=float)
    ends = np.array(bonds)
    diff = xyz[ends[:, 1]] - xyz[ends[:, 0]]
    diff -= box * np.round(diff / box)
    wrapped = np.minimum(np.mod(xyz[ends[:, 0]] + 0.5 * diff, box), np.nextafter(box, 0))
    middles, found = cKDTree(wrapped, boxsize=box), []
    for members, ring in rings.items():
        origin = xyz[ring[0]]
        rel = xyz[ring] - origin
        rel -= box * np.round(rel / box)
        corner = origin + rel
        centre = corner.mean(0)
        normal = np.linalg.svd(corner - centre)[2][2]
        query = np.minimum(np.mod(centre, box), np.nextafter(box, 0))
        for k in middles.query_ball_point(query, 2.5):
            a, b = bonds[k]
            if members & {a, b} or of[ring[0]] == of[a] == "solute":
                continue
            start = xyz[a] - centre
            start -= box * np.round(start / box)
            step = diff[k]
            u, v = start @ normal, (start + step) @ normal
            if u * v >= 0:
                continue
            point = centre + start + step * u / (u - v)
            turns = np.cross(np.roll(corner, -1, axis=0) - corner, point - corner) @ normal
            if (turns > 0).all() or (turns < 0).all():
                held, through = top.atoms[ring[0]].residue, top.atoms[a].residue
                found.append(f"{held.name} {held.idx + 1} by {through.name} {through.idx + 1}")
    return sorted(set(found))


def separate_lipids(path: Path) -> None:
    """Write TER around every lipid of a PDB file for LEaP, which otherwise joins neighbours."""
    lines = path.read_text().splitlines(keepends=True)
    residues: List[List[int]] = []                       # line numbers of each residue
    previous = None
    for i, line in enumerate(lines):
        if line.startswith(("ATOM  ", "HETATM")):
            if line[17:27] != previous:
                previous = line[17:27]
                residues.append([])
            residues[-1].append(i)
        elif line.startswith("TER"):
            previous = None
    table = [(lines[r[0]][17:21].strip(), len(r)) for r in residues]
    before = set()
    for molecule in lipid_molecules(table):
        before.add(residues[molecule.start][0])
        before.add(residues[molecule.stop - 1][-1] + 1)
    out = []
    for i, line in enumerate(lines):
        if i in before and out and not out[-1].startswith("TER"):
            out.append("TER\n")
        out.append(line)
    path.write_text("".join(out))
