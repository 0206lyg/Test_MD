"""Compare matched Stage 1 production runs. Plotting is optional on compute nodes."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

# Field, label, unit on disk, displayed precision. Only the figure and Markdown
# convert the DSSP H fraction to percent (differences in percentage points).
METRICS = (
    ('rg_nm', 'Radius of gyration', 'nm', 3),
    ('alpha_helix_fraction', 'α-helix content', 'fraction', 1),
    ('c18_sasa_nm2', 'C18 SASA', 'nm²', 2),
    ('c18_end_to_end_nm', 'C18 end-to-end distance', 'nm', 3),
    ('c18_peptide_contacts', 'C18–peptide contacts', 'pairs', 1),
)


def _read(run, model):
    info = json.loads((run / 'summary.json').read_text(encoding='utf-8'))
    if info['model'] != model:
        raise ValueError(f'Expected {model} at {run}')
    for key in ('ns_per_day', 'wall_s'):
        value = info['performance'][key]
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'Invalid {key} in {run}')
    fields = ['time_ps'] + [m[0] for m in METRICS]
    with (run / 'analysis/timeseries.csv').open(newline='') as stream:
        data = np.array([[float(row[k]) for k in fields] for row in csv.DictReader(stream)])
    if not data.size or not np.isfinite(data).all() or np.any(data < 0) or np.any(data[:, 2] > 1):
        raise ValueError(f'Empty or invalid time series in {run}')
    if np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f'Duplicate or reversed frame times in {run}')
    if info.get('frames', len(data)) != len(data):
        raise ValueError(f'Truncated time series in {run}')
    return info, data


def _stats(values):
    return float(np.mean(values)), float(np.std(values, ddof=1))


def _display(metric, stats):
    key, label, unit, digits = metric
    scale = 100 if unit == 'fraction' else 1
    unit = '%' if unit == 'fraction' else unit
    def fmt(k):
        return f'{stats[k] * scale:.{digits}f}'
    return (f'{label} ({unit})', fmt('aa_mean') + ' ± ' + fmt('aa_sd'),
            fmt('hybrid_mean') + ' ± ' + fmt('hybrid_sd'),
            f'{stats["delta_mean"] * scale:+.{digits}f}')


def _markdown(report):
    aa, hy = report['aa'], report['hybrid']
    start, end = report['start_ps'], report['end_ps']
    lines = [
        '# Semaglutide in water · Stage 1', '',
        f'Hybrid production throughput was **{report["speedup"]:.3f}×** the AA throughput.', '',
        '| Model | Production wall time (s) | ns/day |', '|---|---:|---:|',
        f'| AA · TIP3P | {aa["wall_s"]:.3f} | {aa["ns_per_day"]:.3f} |',
        f'| Hybrid · TIP3P + WT4 | {hy["wall_s"]:.3f} | {hy["ns_per_day"]:.3f} |', '',
        f'Each structure summary covers {report["frames"]:,} frames from {start:g} to {end:g} ps. '
        'Throughput uses the full production run.', '',
        '| Metric | AA | Hybrid | Hybrid − AA |', '|---|---:|---:|---:|',
    ]
    for metric in METRICS:
        cells = _display(metric, report['metrics'][metric[0]])
        lines.append('| ' + ' | '.join(cells) + ' |')
    lines += ['', 'Values are frame means ± sample SD. The last column compares means. '
              'Helicity uses DSSP H and its difference is in percentage points. '
              'CSV and JSON store helicity as a fraction.', '',
              'Frames are correlated. These SDs describe fluctuations within each trajectory. '
              'Compare the C18 solvent-accessible area, end-to-end distance and contact count together '
              'when assessing exposure and folding.', '']
    if aa.get("quality") and hy.get("quality"):
        lines += ['## Full production checks', '',
                  '| Model | Mean T (K) | Mean density (kg/m³) | Nearest periodic copy (nm) |',
                  '|---|---:|---:|---:|']
        for model, info in (('AA', aa), ('Hybrid', hy)):
            q = info['quality']
            lines.append(f'| {model} | {q["mean_temperature_K"]:.2f} | {q["mean_density_kg_m3"]:.2f} '
                         f'| {q["min_image_nm"]:.3f} |')
        lines += ['', 'T and density use the saved energy samples. The minimum image distance uses '
                  'all saved production structures.', '']
    for warning in report['warnings']:
        lines += ['**Caution**  ' + warning, '']
    if report['plot']:
        lines += ['![Matched production trajectories](comparison.png)', '']
    return '\n'.join(lines)


def _plot(path, report, data):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MaxNLocator

    ink, muted, rule = '#152e45', '#52677a', '#dce4ea'
    colors = ('#1263a4', '#bd501a')
    fig = plt.figure(figsize=(14.4, 10.2), facecolor='white')
    def label(x, y, content, size=11, color=ink, align='left', weight='normal'):
        fig.text(x, y, content, fontsize=size, color=color, ha=align, va='center',
                 fontweight=weight)
    label(.035, .957, 'Semaglutide in water', 22, weight='bold')
    label(.035, .918, f'Stage 1     /     {report["frames"]:,} production frames per model', 12, muted)
    for i, (name, title) in enumerate((('aa', 'AA · TIP3P'), ('hybrid', 'Hybrid · TIP3P + WT4'))):
        x = (.50, .699)[i]
        label(x, .962, title, 11, colors[i], 'center', 'bold')
        label(x, .921, f'{report[name]["ns_per_day"]:.2f} ns/day', 16, ink, 'center')
    label(.902, .962, 'Hybrid / AA', 11, muted, 'center', 'bold')
    label(.902, .921, f'{report["speedup"]:.2f}×', 19, ink, 'center', 'bold')
    grid = fig.add_gridspec(5, 2, left=.075, right=.63, bottom=.118, top=.811,
                            width_ratios=(3.7, 1), wspace=.05, hspace=.59)
    cols = (.70, .819, .93)
    label(.075, .864, 'Production trajectory', 12, weight='bold')
    label(.57, .864, 'Frame share', 11, muted, 'center', 'bold')
    for x, title, color in zip(cols, ('AA', 'Hybrid', 'Δ mean'), (*colors, muted)):
        label(x, .864, title, 12, color, 'center', 'bold')
    factor, unit = (1000, 'ns') if report['end_ps'] >= 1000 else (1, 'ps')
    t = data[0][:, 0] / factor
    histograms = []
    for j, metric in enumerate(METRICS):
        field = metric[0]
        title, *cells = _display(metric, report['metrics'][field])
        ax = fig.add_subplot(grid[j, 0])
        hist = fig.add_subplot(grid[j, 1], sharey=ax)
        ax.set_title(title, loc='left', fontsize=11, color=ink, pad=6, fontweight='bold')
        values = data[:, :, j + 1] * (100 if field == 'alpha_helix_fraction' else 1)
        # Center bins on the discrete DSSP H count and share the frame scale across rows.
        if field == 'alpha_helix_fraction':
            count = np.rint(values * 31 / 100)
            bins = np.arange(count.min() - .5, count.max() + 1.5) * (100 / 31)
        else:
            bins = np.histogram_bin_edges(values, bins=min(25, max(5, int(len(t)**.5))))
        if field == 'c18_peptide_contacts' and np.ptp(values) <= 20:
            bins = np.arange(values.min() - .5, values.max() + 1.5)
        histograms.append(hist)
        for y, c in zip(values, colors):
            ax.plot(t, y, color=c, lw=1, alpha=.8)
            counts, _ = np.histogram(y, bins=bins)
            hist.stairs(100 * counts / len(y), bins, orientation='horizontal',
                        color=c, fill=True, alpha=.44, lw=.8, edgecolor=c)
        ax.set_xlim(t[0], t[-1])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=field == 'c18_peptide_contacts'))
        hist.tick_params(labelleft=False)
        hist.xaxis.set_major_locator(MaxNLocator(nbins=3))
        if field == 'c18_peptide_contacts' and values.min() == 0:
            ax.set_ylim(bottom=-.1, top=max(1, ax.get_ylim()[1]))
        else:
            ax.set_ylim(bottom=max(0, ax.get_ylim()[0]))
        for panel in (ax, hist):
            panel.spines[['top', 'right', 'left']].set_visible(False)
            panel.spines['bottom'].set_color(rule)
            panel.set_axisbelow(True)
            panel.grid(axis='y', color=rule, lw=.7)
            panel.tick_params(colors=muted, labelsize=9, length=0, pad=4)
            panel.ticklabel_format(useOffset=False)
            if j != len(METRICS) - 1:
                panel.tick_params(labelbottom=False)
        ypos = (ax.get_position().y0 + ax.get_position().y1) / 2
        for x, cell, color in zip(cols, cells, (*colors, ink)):
            label(x, ypos, cell, 11, color, 'center', 'bold')
    width = max(panel.get_xlim()[1] for panel in histograms)
    for panel in histograms:
        panel.set_xlim(0, width)
    ax.set_xlabel(f'Production time ({unit})', color=muted)
    hist.set_xlabel('Frames (%)', color=muted)
    label(.035, .045, 'Mean ± SD across saved frames.   Δ mean = Hybrid − AA.   '
          'Helicity differences are in percentage points.', 10, muted)
    if report['warnings']:
        label(.035, .020, report['warnings'][0], 10, colors[1])
    fig.savefig(path, dpi=155)
    plt.close(fig)


def compare(aa: Path, hybrid: Path, output: Path, discard_ps: float = 0.0):
    """Compare complete, aligned trajectories with an optional initial time exclusion."""
    aa_info, a = _read(Path(aa), 'aa')
    hy_info, b = _read(Path(hybrid), 'hybrid')
    if aa_info['settings'] != hy_info['settings']:
        raise ValueError('The two runs have different Stage 1 settings')
    for k in ('solute_sha256', 'box_nm', 'source_sha256'):
        if aa_info.get('system', {}).get(k) != hy_info.get('system', {}).get(k):
            raise ValueError(f'Inconsistent starting structures or solute parameters ({k})')
    if a.shape != b.shape or not np.allclose(a[:, 0], b[:, 0], atol=1e-6, rtol=0):
        raise ValueError('Production frame times differ between AA and Hybrid')
    if not math.isfinite(discard_ps) or discard_ps < 0:
        raise ValueError('discard_ps must be finite and nonnegative')
    data = np.stack([a, b])[:, a[:, 0] >= discard_ps - 1e-6, :]
    if data.shape[1] < 2:
        raise ValueError('At least two frames per run must remain after discarding')
    report = dict(settings=aa_info['settings'], discard_ps=discard_ps,
                  frames=data.shape[1], start_ps=float(data[0, 0, 0]), end_ps=float(data[0, -1, 0]),
                  metrics={}, warnings=[], plot=None)
    for key, info, folder in [('aa', aa_info, aa), ('hybrid', hy_info, hybrid)]:
        report[key] = dict(run=str(Path(folder).resolve()), hardware=info['hardware'],
                           quality=info.get('quality'),
                           ns_per_day=info['performance']['ns_per_day'],
                           wall_s=info['performance']['wall_s'])
        if info.get('quality') and info['quality']['min_image_nm'] <= info['settings']['cutoff_nm']:
            report['warnings'].append(f'{key} approached its periodic copy within the real-space cutoff.')
    aa_rate, hy_rate = report['aa']['ns_per_day'], report['hybrid']['ns_per_day']
    report['speedup'] = hy_rate / aa_rate
    if aa_info['hardware'] != hy_info['hardware']:
        report['warnings'].append('Hardware or GROMACS builds differ. This can affect the throughput ratio.')
    for j, (name, _, unit, _) in enumerate(METRICS, start=1):
        am, ad = _stats(data[0, :, j])
        hm, hd = _stats(data[1, :, j])
        report['metrics'][name] = dict(unit=unit, aa_mean=am, aa_sd=ad, hybrid_mean=hm,
                                       hybrid_sd=hd, delta_mean=hm - am)
    report['metrics']['ns_per_day'] = dict(unit='ns/day', aa_mean=aa_rate, aa_sd=None,
                                           hybrid_mean=hy_rate, hybrid_sd=None,
                                           delta_mean=hy_rate - aa_rate)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'comparison.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['metric', 'unit', 'aa_mean', 'aa_sd', 'hybrid_mean', 'hybrid_sd',
                         'delta_mean', 'speedup'])
        for name, vals in report['metrics'].items():
            writer.writerow([name, *vals.values(), report['speedup'] if name == 'ns_per_day' else ''])
    try:
        _plot(output / 'comparison.png', report, data)
        report['plot'] = 'comparison.png'
    except ImportError:
        report['warnings'].append('Matplotlib unavailable. Rerun compare.py with Matplotlib to plot.')
    (output / 'comparison.md').write_text(_markdown(report), encoding='utf-8')
    (output / 'comparison.json').write_text(json.dumps(report, indent=2, ensure_ascii=False,
                                                       allow_nan=False) + '\n', encoding='utf-8')
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ('aa', 'hybrid', 'output'):
        p.add_argument(arg, type=Path)
    p.add_argument('--discard-ps', type=float, default=0.0)
    result = compare(**vars(p.parse_args()))
    print(f'Hybrid / AA production speedup = {result["speedup"]:.3f}x')
    for notice in result['warnings']:
        print(notice)
