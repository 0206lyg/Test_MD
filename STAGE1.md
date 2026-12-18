# Stage 1 · Semaglutide in water on Negishi

Use the existing Test_MD CPU setup. Both simulations use GROMACS and the
same 578-atom semaglutide. AA uses TIP3P throughout. Hybrid retains atomistic
water around the peptide and represents the bulk using SIRAH WT4 with
part of the salt at CG resolution. No DPD, AmberTools installation, GPU
or network access is needed by these jobs. See [paired starting structures
and parameters](cases/stage1/README.md).

## Submit

Work from your Test_MD checkout. On a new installation, submit
`sbatch setup_cpu.sbatch` first and wait for completion. An existing working
GROMACS and preparation environment can be reused. Set `MD_ROOT` to the checkout
that contains the code and the installed environments.

```bash
cd ~/MD
export MD_ROOT="$PWD"
sbatch --array=0-1 run_stage1.sbatch pair
```

This creates two independent Slurm tasks. Task 0 runs AA and task 1 runs
Hybrid. Both use the name `array_<array_job_id>`. Their results go in
`/scratch/negishi/$USER/stage1_array_<array_job_id>/` by default. The job log
prints the exact location, including any `MD_SCRATCH_ROOT` override.

To submit the two jobs **separately**, give them a common new name.

```bash
sbatch run_stage1.sbatch aa water01
sbatch run_stage1.sbatch hybrid water01
```

Choose either submission method. The two jobs can finish in either order.
The first finisher exits without waiting for the second. The last finisher
creates the comparison under a shared lock, so no third allocation is needed.
A completed run is never reused as a new simulation with the same name.
Use a fresh name for another seed, duration or protocol.

## Options and protocol

Each job requests one task with 8 CPU threads, 16 GiB and 12 hours in the
`ardekani` CPU account. Use identical settings and CPU counts for both models.
The default is a 1 ns pilot. The minimization and equilibration are excluded
from timing and structural summaries.

| Option | Default | Meaning |
|---|---:|---|
| `--nvt-ps` | 100 | Position-restrained NVT, generated velocities |
| `--npt-ps` | 500 | Position-restrained NPT, velocities from NVT |
| `--production-ns` | 1 | Unrestrained NPT, velocities from NPT |
| `--stride-ps` | 2 | Saved production frame spacing, 501 frames by default |
| `--seed` | 1729 | Seed for startup velocities, thermostat seed is one higher |
| `--discard-ps` | 0 | Exclude earlier production frames from structural statistics |

Use positive multiples of 2 fs for all durations and the stride. Production
must span an integer number of output intervals. Keep at least two frames.
An optional very short installation check uses its own name.

```bash
sbatch --array=0-1 run_stage1.sbatch pair smoke01 \
  --nvt-ps 1 --npt-ps 2 --production-ns 0.004 --stride-ps 0.2
```

- Fixed protonation (net charge −4 e), nominal 150 mM added NaCl and four
  neutralizing sodium ions. Initial box volume 183.285 nm³. The same
  semaglutide and initial box are used for both models.
- ff14SB with provisional AM1-BCC parameters for Aib and the acylated lysine,
  rigid AMBER TIP3P and Joung–Cheatham TIP3P ions. The hybrid start uses an
  initial 1 nm AA solvent selection. Each molecule retains its original model.
- Steepest descent to maximum force below 1,000 kJ mol⁻¹ nm⁻¹. Both warm-up
  stages restrain the peptide heavy atoms to their minimized positions.
- 298.15 K V-rescale thermostat, isotropic 1 bar C-rescale during NPT, 2 fs
  timestep, constrained bonds to H, PME with 0.12 nm grid spacing setting and
  fourth order interpolation. Both real-space cutoffs are 1.2 nm. The matched
  protocol uses truncated LJ with no dispersion correction.

## Find and interpret results

For the named submissions, inspect the following files.

```bash
pair="${MD_SCRATCH_ROOT:-/scratch/negishi/$USER}/stage1_water01"
cat "$pair"/{aa,hybrid}/status.json
cat "$pair/comparison/comparison.md"
```

- `comparison/comparison.md` reports production wall time, ns/day, speedup,
  structural means, sample SDs, differences, temperature, density and the
  shortest distance to a periodic image. A warning identifies different CPU
  models or GROMACS builds and close periodic contacts.
- `comparison/comparison.csv` and `comparison/comparison.json` store numeric
  values. `comparison/comparison.png` shows both time series and matching
  histograms when Matplotlib is installed. GROMACS and NumPy suffice for
  the numerical reports. To plot elsewhere, copy both model directories
  with their summary JSON and time series, then run
  `python tools/stage1/compare.py AA_DIRECTORY HYBRID_DIRECTORY OUTPUT_DIRECTORY`.
- Each of `aa/` and `hybrid/` contains `input/` with the MDPs, starting GRO,
  metadata and topology, the MD files, code snapshot, logs, `summary.json`,
  `analysis/timeseries.csv`, raw XVG and DSSP assignments, and the whole
  solute trajectory. `settings.json` in the pair directory records shared
  settings and hashes. Use the main production TPR and checkpoint for MD.
  The reduced solute TPR in `analysis/` is for analysis only.

| Quantity | Definition |
|---|---|
| Speedup | Hybrid ns/day divided by AA ns/day. Each rate is requested production ns × 86,400 divided by the sum of completed production segment Wall t values in seconds. Queue, analysis and warm-up are excluded. |
| Rg (nm) | Mass-weighted `gmx gyrate` of all 578 solute atoms with the molecule made whole across periodic boundaries. |
| α-helix fraction | Number of DSSP H assignments divided by 31, excluding G and I from the numerator. The analysis checks for 31 contiguous assignments every frame including Aib and SLY. The chart and Markdown report percent and differences in percentage points. |
| C18 SASA (nm²) | Tail contribution to the solvent-accessible area of the whole solute, 0.14 nm probe, 240 dots per atom. Counts the 18 acyl carbons, three oxygens and attached H. It measures geometric exposure. |
| C18 end-to-end (nm) | Distance between the acyl carbonyl C24 and terminal carboxyl C41 of SLY20. Smaller values indicate a more bent chain. |
| C18–peptide contacts | Number of non-hydrogen atom pairs within 0.45 nm between C18 and the peptide, excluding the linker. A folded tail can also point away from the peptide, so interpret all three C18 measures together. |

The analysis takes the 31-residue drug explicitly, including SLY20. Default
GROMACS Protein groups may omit the modified lysine. The full time series
is retained when discarding frames. Frame SDs describe fluctuations within one
run. A pilot does not establish converged populations or physical equivalence.

## Recompare or resume

To change only the averaging window, regenerate the comparison without MD.
This overwrites only the comparison report files for that name.

```bash
sbatch run_stage1.sbatch compare water01 --discard-ps 200
```

For longer jobs, increase the Slurm time before submission within the site limit.
If Slurm exposes a job end time, MD reserves five minutes for shutdown and
analysis. A clean wall-time stop writes `paused` in the model's `status.json`
and exits nonzero to avoid reporting completion. Repeat that model with the
same name, options, code and CPU count plus `--resume`. Completed stages are
skipped. Interrupted dynamics append from a verified checkpoint. A paused
analysis can also be retried this way.

```bash
sbatch run_stage1.sbatch aa water01 --resume
```

For unnamed arrays use the printed `array_<array_job_id>` as the name.
A hard kill or a fatal MD error requires inspection of logs and checkpoints.
The launcher refuses to silently overwrite failed or completed simulations.
Incomplete or mismatched pairs never produce a fresh automatic comparison.

## Developer checks

Run the fast tests in an environment containing NumPy. The optional integration
test runs both short simulations in a temporary directory with a CPU thread-MPI
GROMACS executable specified by `GMX` or available as `gmx`. Run it on a
compute node or workstation.

```bash
python -m unittest discover -s tests -p test_stage1.py
STAGE1_TEST_GMX=1 OMP_NUM_THREADS=8 python -m unittest discover -s tests -p test_stage1.py
```
