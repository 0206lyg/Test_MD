"""One paired CPU protocol. Only the topology, solvent and ion resolution differ."""

import math

DT_PS = 0.002
STAGES = ("em", "nvt", "npt", "production")


def steps(ps):
    exact = ps / DT_PS
    if not math.isfinite(exact) or exact < 1 or not math.isclose(exact, round(exact), rel_tol=0, abs_tol=1e-6):
        raise ValueError("Durations and stride must be positive multiples of 0.002 ps")
    return round(exact)


def protocol(args):
    counts = dict(em=20000, nvt=steps(args.nvt_ps), npt=steps(args.npt_ps),
                  production=steps(1000 * args.production_ns))
    stride = steps(args.stride_ps)
    if counts['production'] % stride:
        raise ValueError("Production must contain a whole number of output intervals")
    if not 0 <= args.discard_ps <= (counts["production"] - stride) * DT_PS:
        raise ValueError("Leave at least two production frames after --discard-ps")
    if not 0 < args.seed < 2**31 - 1:
        raise ValueError("Seed must be a positive 32-bit integer")
    return {stage: mdp(stage, count, stride, args.seed) for stage, count in counts.items()}


def mdp(stage, count, stride, seed):
    opts = dict(cutoff_scheme='Verlet', pbc='xyz', nstlist=20, coulombtype='PME',
                rcoulomb=1.2, vdwtype='Cut-off', rvdw=1.2, DispCorr='no',
                fourierspacing=0.12, pme_order=4, ewald_rtol=1e-5,
                constraints='h-bonds', constraint_algorithm='lincs',
                lincs_order=4, lincs_iter=1, nsteps=count)
    if stage == 'em':
        opts.update(integrator='steep', emtol=1000, emstep=0.01, nstlog=100, nstenergy=100)
    else:
        opts.update(integrator='md', dt=DT_PS, tcoupl='V-rescale', tc_grps='System',
                    ref_t=298.15, tau_t=0.5, continuation='no' if stage == 'nvt' else 'yes',
                    comm_mode='Linear', nstcomm=100, nstxout=0, nstvout=0, nstfout=0,
                    nstxout_compressed=stride if stage == 'production' else 0,
                    compressed_x_precision=1000, nstenergy=1000, nstlog=1000,
                    ld_seed=seed + 1)
        if stage == 'nvt':
            opts.update(gen_vel='yes', gen_temp=298.15, gen_seed=seed, pcoupl='no')
        else:
            opts.update(gen_vel='no', pcoupl='C-rescale', pcoupltype='isotropic',
                        tau_p=2.0, ref_p=1.0, compressibility=4.5e-5, refcoord_scaling='com')
        if stage != 'production':
            opts.update(define='-DSEMA_POSRES')
    return ''.join(f"{k.replace('_', '-'):<24} = {v}\n" for k, v in opts.items())
