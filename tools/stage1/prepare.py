"""Assemble the matched Stage 1 starts offline. See cases/stage1/README.md."""

import gzip
import hashlib
from pathlib import Path


# Pin the source, including the molecule order, before extracting any sections.
# A new parameterization requires a coordinated review of the starts and masks.
SOURCE = {
    "topol.top": "5ffa62fec703ccbaf95036d31ee7ac54c234ab126b0dc5b1d5339b3d08427d43",
    "posre_sema.itp": "487af30013c1f6214e69dbd0ad4982c2a9ec0bade977f42ce4229374b82e8d91",
}
STARTS = {
    "aa": ("77d0bdd40dfe02749871dee3f2960f85a1269fb942b8e266de1092617447e407",
           {"system1": 1, "Na+": 20, "Cl-": 16, "SOL": 5795}),
    "hybrid": ("4f67ad2952eb6974a715a6349566fd23e6884faacfd2f6e2c562f98c0dad2acb",
               {"system1": 1, "Na+": 8, "Cl-": 4, "SOL": 1584,
                "WT4": 377, "NaW": 12, "ClW": 12}),
}
N_SOLUTE = 578

# AMBER TIP3P and Joung-Cheatham, JPCB 2008, doi:10.1021/jp8001614.
# sigma[nm] = 0.2 * (Rmin/2)[A] / 2**(1/6), epsilon[kJ/mol] = 4.184 * eps[kcal/mol].
AA_TYPES = """
; AMBER TIP3P and JC/TIP3P ion LJ parameters (sigma, epsilon)
OW    8 16.000  0 A 0.315061     0.636386
HW    1  1.008  0 A 0            0
Na+  11 22.990  0 A 0.2439280690 0.3658460312
Cl-  17 35.450  0 A 0.4477656957 0.1489127440
"""
TIP3P = """
[ moleculetype ]
SOL 2
[ atoms ]
1 OW 1 SOL OW  1 -0.834 16.000
2 HW 1 SOL HW1 1  0.417  1.008
3 HW 1 SOL HW2 1  0.417  1.008
[ settles ]
1 1 0.09572 0.15139
[ exclusions ]
1 2 3
2 3
"""

# SIRAH GROMACS, July 2020, rule 2 (Gonzalez et al., doi:10.1021/jp4079579).
# Only the NaW/ClW to atomistic water O pairs override Lorentz-Berthelot.
CG_TYPES = """
; SIRAH hybrid solvent bead types
WT  50 0 A 0.42 0.55
NaW 50 0 A 0.58 0.55
ClW 50 0 A 0.68 0.55
[ nonbond_params ]
NaW OW 1 0.473744 0.598051
ClW OW 1 0.510722 0.598051
"""
CG_SOLVENT = """
[ moleculetype ]
WT4 3
[ atoms ]
1 WT 1 WT4 WN1 1 -0.41 50
2 WT 1 WT4 WN2 2 -0.41 50
3 WT 1 WT4 WP1 3  0.41 50
4 WT 1 WT4 WP2 4  0.41 50
[ bonds ]
1 2 1 0.45 4184
1 3 1 0.45 4184
1 4 1 0.45 4184
2 3 1 0.45 4184
2 4 1 0.45 4184
3 4 1 0.45 4184
[ exclusions ]
1 2 3 4
2 3 4
3 4

[ moleculetype ]
NaW 1
[ atoms ]
1 NaW 1 NaW NaW 1 1 50

[ moleculetype ]
ClW 1
[ atoms ]
1 ClW 1 ClW ClW 1 -1 50
"""


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _topology(source, counts):
    # The pinned ParmEd topology has system1, Na+, Cl-, then OPC (WAT).
    # Preserve all peptide parameters and the optional SEMA_POSRES block.
    marker = "[ moleculetype ]"
    types, peptide, sodium, chloride, _opc = source.split(marker)
    types = types[types.index("[ defaults ]"):types.index("Na+           11")]
    top = types + AA_TYPES
    if "WT4" in counts:
        top += CG_TYPES
    top += marker + marker.join((peptide, sodium, chloride)) + TIP3P
    if "WT4" in counts:
        top += CG_SOLVENT
    top += "\n[ system ]\nStage 1 semaglutide\n\n[ molecules ]\n"
    return top + "".join(f"{name} {n}\n" for name, n in counts.items())


def prepare(model: str, assets: Path, output: Path):
    """Write model inputs and return JSON-ready provenance and composition."""
    if model not in STARTS:
        raise ValueError("Stage 1 model must be aa or hybrid")
    expected, counts = STARTS[model]
    gro = gzip.decompress((assets.parent / "stage1" / f"{model}.gro.gz").read_bytes())
    if _digest(gro) != expected:
        raise ValueError(f"Unexpected Stage 1 starting coordinates for {model}")
    files = {}
    for name, digest in SOURCE.items():
        data = (assets / name).read_bytes().replace(b"\r\n", b"\n")
        if _digest(data) != digest:
            raise ValueError(f"Stage 1 parameter source changed. Review {assets / name}")
        files[name] = data

    lines = gro.splitlines(keepends=True)
    solute = b"".join(lines[2:2 + N_SOLUTE])
    box = list(map(float, lines[-1].split()))
    # Truncated octahedron in GROMACS lower-triangular representation.
    volume = box[0] * box[1] * box[2]
    sizes = {"system1": N_SOLUTE, "SOL": 3, "WT4": 4}
    sites = sum(n * sizes.get(name, 1) for name, n in counts.items())
    if int(lines[1]) != sites or len(lines) != sites + 3:
        raise ValueError("Coordinate count disagrees with Stage 1 molecule counts")

    top = _topology(files["topol.top"].decode(), counts).encode()
    output.mkdir(parents=True, exist_ok=True)
    (output / "topol.top").write_bytes(top)
    (output / "posre_sema.itp").write_bytes(files["posre_sema.itp"])
    (output / "begin.gro").write_bytes(gro)
    return {
        "model": model, "sites": sites, "molecules": counts.copy(),
        "solute_atoms": N_SOLUTE, "solute_sha256": _digest(solute),
        "volume_nm3": volume, "box_nm": box, "initial_gro_sha256": expected,
        "topology_sha256": _digest(top), "source_sha256": SOURCE.copy(),
        "solute_charge_e": -4, "aa_ions": "Joung-Cheatham TIP3P (2008)",
        "salt_pairs": 16, "neutralizing_na": 4,
        "initial_added_nacl_mM": 16 / (volume * 0.000602214076),
    }
