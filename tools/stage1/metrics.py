"""Stage 1 structural observables on whole semaglutide molecules, production only."""

import csv
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np


FIELDS = ("time_ps", "rg_nm", "alpha_helix_fraction", "c18_sasa_nm2",
          "c18_end_to_end_nm", "c18_peptide_contacts")


def _groups(topology):
    """One-based masks for the pinned AMBER solute. SLY includes Lys, linker and C18."""
    sections = re.split(r"\[\s*\w+\s*\]", topology.split("[ atoms ]", 1)[1], maxsplit=1)
    atoms = []
    for line in sections[0].splitlines():
        cols = line.partition(";")[0].split()
        if cols:
            atoms.append((int(cols[0]), int(cols[2]), cols[3], cols[4]))
    ids = [i for i, _, _, _ in atoms]
    if ids != list(range(1, 579)) or {res for _, res, _, _ in atoms} != set(range(1, 32)):
        raise ValueError("Expected the complete 31-residue semaglutide as molecule 1")
    if any(name[0] not in "CHNO" for _, _, _, name in atoms):
        raise ValueError("Check Bondi radii and hydrogen names for this solute")
    backbone = [i for i, _, _, name in atoms if name in {"N", "CA", "C", "O"}]
    sly = {name: i for i, res, aa, name in atoms if res == 20 and aa == "SLY"}
    # The C18 acyl group includes both endpoint carbons, its three oxygen atoms
    # and the hydrogens of the 16 internal methylenes. N5 belongs to the linker.
    tail = [sly[f"C{n}"] for n in range(24, 42)] + [sly[k] for k in ("O5", "O6", "O7")]
    tail_all = sorted(tail + [sly[f"H{n:03d}"] for n in range(40, 72)])
    lys = {"N", "CA", "C", "O", "C4", "C5", "C6", "C7", "N2"}
    peptide = [i for i, res, _, name in atoms if not name.startswith("H")
               and (res != 20 or name in lys)]
    if (len(backbone) != 124 or len(sly) != 130 or len(peptide) != 241
            or not any(res == 2 and aa == "AIB" for _, res, aa, _ in atoms)):
        raise ValueError("Unexpected Lys20, Aib2 or backbone atom names")
    return {"Semaglutide": ids, "Backbone31": backbone, "C18": tail_all,
            "C18_heavy": tail, "Peptide_heavy": peptide, "Ends": [sly["C24"], sly["C41"]]}


def _write_index(path, groups):
    with path.open("w") as fp:
        for name, ids in groups.items():
            print(f"[ {name} ]", file=fp)
            for i in range(0, len(ids), 15):
                print(*ids[i:i + 15], file=fp)


def analyze(gmx: str, run: Path) -> Path:
    """Write the time series and retain the masks, raw outputs and GROMACS log."""
    run = Path(run).resolve()
    out = run / "analysis"
    out.mkdir(exist_ok=True)
    groups = _groups((run / "input/topol.top").read_text())
    _write_index(out / "groups.ndx", groups)
    result = out / "timeseries.csv"
    with (out / "gromacs.log").open("w") as log:
        def invoke(command, *args, choice=""):
            proc = subprocess.run([gmx, command, *args], cwd=out, text=True, input=choice,
                                  stdout=log, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, GMX_MAXBACKUP="-1"))
            if proc.returncode:
                raise RuntimeError(f"gmx {command} failed. See {log.name}")

        # The compact TPR is for analysis only. The full TPR supplies the bond
        # graph for trjconv before any intramolecular distance is evaluated.
        source = ("-s", "../production.tpr", "-n", "groups.ndx")
        invoke("convert-tpr", *source, "-o", "solute.tpr", choice="Semaglutide\n")
        invoke("trjconv", *source, "-f", "../production.xtc", "-pbc", "whole",
               "-o", "solute.xtc", choice="Semaglutide\n")
        traj = ("-s", "solute.tpr", "-f", "solute.xtc", "-n", "groups.ndx", "-xvg", "none")
        invoke("gyrate", *traj, "-sel", "all", "-mode", "mass", "-o", "rg.xvg")
        # Explicitly include AIB and SLY. Use DSSP pseudo-H and energy criterion.
        invoke("dssp", *traj, "-sel", "all", "-hmode", "dssp", "-hbond", "energy",
               "-clear", "-nonb", "-o", "dssp.dat")
        # The surface is the whole solute. Column 3 is the C18 contribution.
        invoke("sasa", *traj, "-surface", "all", "-output", 'group "C18"', "-nopbc",
               "-probe", "0.14", "-ndots", "240", "-o", "sasa.xvg")
        invoke("distance", *traj, "-select", 'group "Ends"', "-nopbc", "-oall", "ends.xvg")
        invoke("mindist", *traj, "-nopbc", "-nogroup", "-d", "0.45",
               "-od", "min_contact_nm.xvg", "-on", "contacts.xvg",
               choice="C18_heavy\nPeptide_heavy\n")
        invoke("mindist", *traj, "-pi", "-od", "images.xvg", choice="Semaglutide\n")
        invoke("energy", "-f", "../production.edr", "-xvg", "none", "-o", "thermo.xvg",
               choice="Temperature\nDensity\n0\n")

    rg, sasa, ends, contacts, images = [np.loadtxt(out / f"{key}.xvg", ndmin=2)
                                       for key in ("rg", "sasa", "ends", "contacts", "images")]
    ss = (out / "dssp.dat").read_text().splitlines()
    if len(ss) != len(rg) or any(not re.fullmatch(r"[HBEGIPST~]{31}", row) for row in ss):
        raise ValueError("Expected DSSP assignments for 31 contiguous residues per frame")
    if not len(rg) or np.any(np.diff(rg[:, 0]) <= 0):
        raise ValueError("Expected monotonically increasing production times")
    for data in (rg, sasa, ends, contacts, images):
        if (not np.isfinite(data).all() or len(data) != len(rg)
                or not np.allclose(data[:, 0], rg[:, 0], rtol=1e-6, atol=0.001)):
            raise ValueError("Metric times differ or contain nonfinite values")
    if sasa.shape[1] != 3 or np.any(sasa[:, 2] > sasa[:, 1]):
        raise ValueError("Invalid tail selection in gmx sasa output")
    thermo = np.loadtxt(out / "thermo.xvg", ndmin=2)
    if not np.isfinite(thermo).all() or thermo.shape[1] != 3:
        raise ValueError("Check production energy output")
    quality = dict(min_image_nm=float(images[:, 1].min()),
                   mean_temperature_K=float(thermo[:, 1].mean()),
                   mean_density_kg_m3=float(thermo[:, 2].mean()))
    (out / "quality.json").write_text(json.dumps(quality, indent=2) + "\n")
    temp = result.with_suffix(".tmp")
    with temp.open("w", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(FIELDS)
        for i, codes in enumerate(ss):
            writer.writerow([rg[i, 0], rg[i, 1], codes.count("H") / 31,
                             sasa[i, 2], ends[i, 1], int(contacts[i, 1])])
    temp.replace(result)
    return result
