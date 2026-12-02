"""Build README figures from nuclear data and packaged synthetic observations.

Run from the repository root after restoring the data attachment:
    python -m pip install matplotlib
    python docs/generate_figures.py

Nuclear references are linked in README.md. No reference solver is rerun.
"""

from pathlib import Path
from datetime import datetime
import csv
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TASK = ROOT / 'tasks/physical-sciences/physics/bipo212-reconstruction'
OUT = ROOT / 'docs/assets'
OUT.mkdir(parents=True, exist_ok=True)
NAVY, TEAL, ORANGE, MUTED = '#15354b', '#087e83', '#bf661c', '#617586'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'path',
                     'font.size': 11, 'axes.labelcolor': NAVY,
                     'text.color': NAVY, 'savefig.facecolor': '#f6f9fc'})


def decay_chain():
    fig, ax = plt.subplots(figsize=(14.4, 6.1), facecolor='#f6f9fc')
    fig.subplots_adjust(0, 0, 1, 1)
    ax.set(xlim=(0, 1440), ylim=(0, 610))
    ax.axis('off')
    ax.text(55, 558, 'THE BiPo212 CASCADE', fontsize=27, weight='bold')
    ax.text(55, 521, 'A short beta-alpha sequence within a radioactive decay chain',
            fontsize=13, color=MUTED)

    def node(x, y, isotope, half_life, focus=False):
        ax.add_patch(FancyBboxPatch((x, y), 245, 127,
                     boxstyle='round,pad=0,rounding_size=16',
                     facecolor='#e5f4f3' if focus else 'white',
                     edgecolor=TEAL if focus else '#cfdae3', linewidth=1.6))
        ax.text(x+122.5, y+78, isotope, fontsize=29, ha='center')
        ax.text(x+122.5, y+32, half_life, fontsize=12, ha='center', color=MUTED)

    def edge(start, end, label, xy, focus=True):
        color = TEAL if focus else '#96a6b2'
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle='-|>',
                     mutation_scale=20, linewidth=2.5 if focus else 1.6,
                     linestyle='-' if focus else '--', color=color))
        ax.text(*xy, label, fontsize=13, ha='center', color=color,
                bbox={'facecolor': '#f6f9fc', 'edgecolor': 'none', 'pad': 4})

    edge((305, 330), (585, 405), r'$\beta^{-}$  64.06%', (447, 412))
    edge((835, 405), (1115, 330), r'$\alpha$  100%', (980, 412))
    edge((305, 285), (585, 202), r'$\alpha$  35.94%', (447, 215), False)
    edge((835, 202), (1115, 285), r'$\beta^{-}$  ~100%', (980, 215), False)
    node(60, 250, r'$^{212}\mathrm{Bi}$', 'Half-life: 60.55 min', True)
    node(590, 345, r'$^{212}\mathrm{Po}$', 'Half-life: ~300 ns', True)
    node(590, 135, r'$^{208}\mathrm{Tl}$', 'Half-life: 3.053 min')
    node(1120, 250, r'$^{208}\mathrm{Pb}$', 'Stable')
    ax.text(710, 490, 'BENCHMARK TARGET', ha='center', fontsize=11,
            weight='bold', color=TEAL)
    ax.text(55, 67, 'The task reconstructs the highlighted beta-alpha branch.',
            fontsize=13, weight='bold')
    ax.text(55, 35, 'Simplified physical scheme; excited levels and gamma transitions omitted. '
            'Branch fractions are not dataset composition.', fontsize=10, color=MUTED)
    for suffix in ['svg', 'png']:
        fig.savefig(OUT / f'decay_chain.{suffix}', dpi=170)
    plt.close(fig)


def timestamp(value):
    d = datetime.strptime(value[:14], '%Y%m%d%H%M%S')
    return ((d.toordinal()*86400+d.hour*3600+d.minute*60+d.second)*10**9
            + int(value[14:]))


def waveforms():
    with (TASK / 'authoring/evidence/reference/candidates.csv').open() as f:
        rows = list(csv.DictReader(f))
    same = [r for r in rows if r['beta_event_id'] == r['alpha_event_id']]
    delta = lambda r: float(r['t_po_ns'])-float(r['t_bi_ns'])
    resolved = min(same, key=lambda r: abs(delta(r)-300)
                   + (500 if float(r['q_bi']) < 650 else 0))
    overlapping = min(same, key=lambda r: abs(delta(r)-45)
                      + (500 if float(r['q_bi']) < 650 else 0))
    cross = next(r for r in rows if r['beta_event_id'] != r['alpha_event_id']
                 and float(r['q_bi']) > 650)
    examples = [resolved, overlapping, cross]
    wanted = {r[k] for r in examples for k in ['beta_event_id', 'alpha_event_id']}
    observations = {}
    with (TASK / 'environment/data/events.csv').open(newline='') as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            if row[0] in wanted:
                observations[row[0]] = (timestamp(row[1]), np.array(row[3:], dtype=float))
            if len(observations) == len(wanted):
                break
    assert len(observations) == len(wanted)
    fig, axes = plt.subplots(3, 1, figsize=(14.4, 8.6), facecolor='#f6f9fc')
    fig.subplots_adjust(left=.07, right=.975, top=.82, bottom=.11, hspace=.78)
    fig.text(.055, .95, 'FROM OBSERVATIONS TO CANDIDATES', fontsize=23, weight='bold')
    fig.text(.055, .906, 'Actual synthetic waveforms from the packaged dataset',
             fontsize=12, color=MUTED)
    metadata = []
    for ax, row, title in zip(axes, examples, ['Same-window cascade', 'Overlapping pulses',
                                             'Cross-window cascade']):
        beta, alpha = row['beta_event_id'], row['alpha_event_id']
        t0, y = observations[beta]
        gap = observations[alpha][0]-t0
        ax.set_facecolor('white')
        t = np.arange(1, 1000, 2)
        ax.plot(t, y, color=NAVY, linewidth=1, label='Observed PE counts')
        if beta != alpha:
            ax.plot(t+gap, observations[alpha][1], color=NAVY, linewidth=1)
            ax.axvspan(1000, gap, color='#e2e8ef', alpha=.7)
            ax.axvline(1000, color='#b2bec9', linewidth=.9)
            ax.axvline(gap, color='#b2bec9', linewidth=.9)
        bt, at = float(row['t_bi_ns']), float(row['t_po_ns'])+gap
        ax.axvline(bt, color=TEAL, linestyle='--', linewidth=1.5, label='Beta template zero')
        ax.axvline(at, color=ORANGE, linestyle='--', linewidth=1.5, label='Alpha template zero')
        ax.set_title(f'{title}   |   fitted separation: {at-bt:.1f} ns',
                     fontsize=12, weight='bold', loc='left', pad=10)
        ax.set(xlim=(0, gap+1000), ylim=(0, None), ylabel='PE / 2 ns bin')
        ax.spines[['top', 'right']].set_visible(False)
        ax.spines[['bottom', 'left']].set_color('#cad6df')
        ax.grid(axis='y', alpha=.16)
        ax.set_xlabel('Time from the first window start (ns)', fontsize=10)
        metadata.append({'beta_event_id': beta, 'alpha_event_id': alpha,
                         'fitted_separation_ns': at-bt})
    axes[0].legend(loc='upper right', frameon=False, fontsize=9)
    fig.text(.07, .025, 'Dashed lines show time-zero estimates from packaged reference candidates; '
             'they are not pulse maxima or hidden ground truth.', fontsize=10, color=MUTED)
    for suffix in ['svg', 'png']:
        fig.savefig(OUT / f'waveform_examples.{suffix}', dpi=150)
    plt.close(fig)
    (OUT / 'waveform_examples.json').write_text(json.dumps(metadata, indent=2)+'\n')


if __name__ == '__main__':
    decay_chain()
    waveforms()
    print('README figures written to docs/assets/')
