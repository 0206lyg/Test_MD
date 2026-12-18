# Paired semaglutide starting structures

The gzip files are unminimized GRO coordinates without velocities. Use
[prepare.py](../../tools/stage1/prepare.py) with the existing
[single_sema assets](../single_sema/) to build the systems offline. The
preparation step checks SHA-256 hashes of the decompressed coordinates, source
topology and restraints. It emits a standalone topology with a local restraint
include. The peptide topology, initial peptide coordinates and box are identical
in both models. Each system must undergo its own minimization and equilibration.

| Model | TIP3P | WT4 units | Na⁺ / Cl⁻ | NaW / ClW | Total sites |
|---|---:|---:|---:|---:|---:|
| AA | 5,795 | 0 | 20 / 16 | 0 / 0 | 17,999 |
| Hybrid | 1,584 | 377 | 8 / 4 | 12 / 12 | 6,874 |

Each system contains one 578-atom peptide with a fixed net charge of −4 e.
Four sodium ions neutralize it. Sixteen additional salt pairs correspond to
about 145 mM using the initial total volume of 183.2854 nm³ (nominal 150 mM).
The hybrid model changes both the bulk water and part of the electrolyte.
Matching the number of ion pairs does not ensure equal ion activities.

## Coordinate provenance

The starting peptide is adapted from Colston, Faivre and Schneebeli (2025),
[Supplementary Data 1](https://doi.org/10.1038/s41467-025-64891-0),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the source
[NOTICE](../single_sema/NOTICE.txt) for the extraction, stereochemical
correction, fixed protonation and provisional ff14SB/AM1-BCC parameterization.
The source peptide includes Aib2 and SLY20, the latter incorporating the linker
and C18 diacid. Neither is coarse-grained.

The two snapshots were prepared once and frozen to avoid differences in
solvent packing between machines. These steps describe how they were made.

1. The single_sema OPC box was minimized and propagated in GROMACS 2025.2
   with 1 ps restrained NVT, 2 ps restrained NPT and 4 ps unrestrained NPT
   at 298.15 K (velocity seed 1729, 2 fs, 1 bar in NPT). The common source
   snapshot SHA-256 was
   `c372c4a0d02ee2d5e02f6ad520911ced9127ec096de6b46c26f09a5826d65f34`.
2. Retain oxygen positions and water orientation. Remove the OPC virtual
   sites and rebuild TIP3P hydrogens with O–H length 0.09572 nm and H–O–H
   angle 104.52°. Sort each AA ion species by increasing minimum distance to
   the drug under periodic boundaries.
3. For Hybrid, keep the 1,439 waters whose oxygen was within 1.0 nm of the
   peptide plus the nearest eight Na⁺ and four Cl⁻. Solvate this shell with
   `gmx solvate` and SIRAH `wt4tip3p.gro`, adding 145 TIP3P and 323 WT4.
   Place 12 NaW and 12 ClW in bulk gaps. Insert another 54 randomly rotated
   WT4 templates in the remaining gaps to match the AA mass within 0.03%
   (packing seed 2717). The 1.0 nm selection defines the initial shell.
   Molecules move freely and retain their original resolution throughout.
4. Both GRO files retain the historical title “Semaglutide timing test”.
   Their first 578 atom records, including LF terminators, have SHA-256
   `cf6468d4751292324a32ee63dbf42889b014e4256ead1845b130dea4f464b9bc`.
   The OPC source and original speed-test ion parameters are replaced when
   the new Stage 1 topologies are built.

## Solvent parameters and auditing

- The AA water model is rigid AMBER TIP3P. Atomistic ions use
  [Joung & Cheatham (2008)](https://doi.org/10.1021/jp8001614).
  The TIP3P values of Rmin/2 in Å and well depth in kcal/mol are
  (1.369, 0.0874393) for Na⁺ and (2.513, 0.0355910) for Cl⁻.
- The WT4 model, NaW/ClW and the two ion–oxygen LJ overrides follow
  [SIRAH Tutorial 2](https://sirahff.github.io/documentation/Tutorials%20gromacs.html)
  and [Gonzalez, Darré & Pantano (2013)](https://doi.org/10.1021/jp4079579).
  The numeric reference is the July 2020 GROMACS parameter set from the
  Biomolecular Simulations Group, Institut Pasteur de Montevideo, distributed
  in this [hybrid solvation archive](https://github.com/Eddy-Barraud/SIRAH-FF-Hybrid-Solvation/blob/main/Protocol.Hybrid.Solvation.FILES.tar.gz)
  (SHA-256 `af0c087eed75d6e2a575f76e243b3e703138cd1bb16578069da8aa4d0087c8c8`).
  Only the required solvent interactions are specified in the code.
- To audit a hybrid topology, compare the WT4 and ion constants with
  `hybsol_comb2.itp`, `wt4.itp` and `sirah_ions.itp` from this archive.
  The six WT4 edge springs are included. The zero-strength angle and dihedral
  placeholders are omitted. A fixed-coordinate `gmx mdrun -rerun` check in
  GROMACS 2025.2 gave identical initial potential energies with the compact
  definitions and the original includes using the same corrected AA ion LJ
  parameters. This checks implementation consistency only.
