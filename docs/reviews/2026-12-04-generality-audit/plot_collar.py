#!/usr/bin/env python3
"""Draw exact audit input/output. Rendering is illustrative, proof is separate."""
import json
from fractions import Fraction
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / 'collar_counterexample.json').read_text())
def points(poly):
    return [(float(Fraction(x)), float(Fraction(y))) for x, y in poly]
source = list(map(points, data['source_quads']))
result = list(map(points, data['result_quads']))
colors = ['#52b9b3', '#74c8d2', '#d2dfe8', '#b8ccda', '#9ebacb', '#a9c8b8', '#d7e5cd']
fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.2), layout='constrained')
for ax, cells, title in zip(axes, [source, result, result],
        ['Entrée du test : 3 cellules', 'Autre préparation : 7 cellules', 'Détail du coin : 2 cellules incidentes']):
    for i, poly in enumerate(cells):
        color = colors[i] if cells is result else ['#d2dfe8','#b8ccda','#a9c8b8'][i]
        ax.add_patch(Polygon(poly, closed=True, facecolor=color, edgecolor='#324457', lw=1.25))
    ax.plot([0], [0], 'o', color='#d65d42', ms=5, zorder=5)
    ax.annotate('E', (0,0), xytext=(6,6), textcoords='offset points', weight='bold', color='#933c2b')
    ax.set_aspect('equal')
    ax.set_title(title, fontsize=11, pad=12)
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=.12)
axes[0].set_xlim(-1.9,15.7); axes[0].set_ylim(-12,2.1)
axes[1].set_xlim(-1.9,15.7); axes[1].set_ylim(-12,2.1)
axes[2].set_xlim(-.055,.19); axes[2].set_ylim(-.14,.055)
fig.suptitle('Même frontière extérieure, autre décomposition du voisinage', fontsize=16, weight='bold')
fig.supxlabel('Témoin exact sur nearly_flat_corner_cell_refuses · λ = 1/100 · dessin indicatif ; calculs rationnels dans le script', fontsize=10)
fig.savefig(ROOT / 'collar_counterexample.png', dpi=170, facecolor='white')
print(ROOT / 'collar_counterexample.png')
