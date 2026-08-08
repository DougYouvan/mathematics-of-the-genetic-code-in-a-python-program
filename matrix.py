from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import cos, pi, sin
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec
import sympy as sp

from .data import ALPHABET, AMINO_ACIDS, canonical_codons, load_code_table, load_property_table
from .matrix import build_incidence_matrix, exact_pseudoinverse, projector, projector_values_by_hamming, numerical_svd
from .hydropathy import (
    amino_acid_reconstruction,
    codon_property_vector,
    coefficient_dict,
    coefficient_vector,
    fitted_field,
    linear_regression,
    membrane_profile_comparison,
)
from .topology import (
    anisotropic_distribution_from_spectra,
    build_cube_edges,
    canonical_undirected_path,
    degeneracies,
    isotropic_rows,
    loop_multiplicities,
    maximum_families,
    position_pair_weights,
    positional_spectra,
    score_edges,
    total_pair_weights,
)

BOOK_TITLE = 'Mathematics of the Genetic Code in a Python Program'
PACKAGE_VERSION = '1.1.1'
PURPLE = '#5b2a86'
YELLOW = '#f2e94e'


def _jsonable(x: Any) -> Any:
    if isinstance(x, sp.MatrixBase):
        return [[_jsonable(x[i, j]) for j in range(x.cols)] for i in range(x.rows)]
    if isinstance(x, sp.Basic):
        return str(x)
    if isinstance(x, tuple):
        return [_jsonable(v) for v in x]
    if isinstance(x, set):
        return sorted((_jsonable(v) for v in x), key=str)
    if isinstance(x, Counter):
        return {str(k): v for k, v in sorted(x.items())}
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_jsonable(v) for v in x]
    return x


def _dirs(root: Path) -> tuple[Path, Path]:
    fdir = root / 'results' / 'figures'
    tdir = root / 'results' / 'tables'
    fdir.mkdir(parents=True, exist_ok=True)
    tdir.mkdir(parents=True, exist_ok=True)
    return fdir, tdir


def _write_csv(path: Path, headers: list[str], rows: list[list[Any]]) -> None:
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)


def _write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(_jsonable(data), indent=2, sort_keys=True), encoding='utf-8')


def _save_table_png(
    headers: list[str],
    rows: list[list[str]],
    path: Path,
    *,
    font_size: float = 9.0,
    scale_y: float = 1.25,
    figsize: tuple[float, float] | None = None,
    bold_last_row: bool = False,
    col_widths: list[float] | None = None,
) -> None:
    if figsize is None:
        figsize = (max(7.0, 1.4 * len(headers)), max(3.0, 0.36 * (len(rows) + 2)))
    fig, ax = plt.subplots(figsize=figsize)
    ax.axis('off')
    tbl = ax.table(cellText=rows, colLabels=headers, loc='center', cellLoc='center', colWidths=col_widths)
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(font_size)
    tbl.scale(1.0, scale_y)
    for (r, c), cell in tbl.get_celld().items():
        if r == 0:
            cell.set_text_props(weight='bold')
        if bold_last_row and r == len(rows):
            cell.set_text_props(weight='bold')
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _sliding_window(values: list[float], window: int) -> list[float]:
    half = window // 2
    out: list[float] = []
    for i in range(len(values)):
        lo = max(0, i - half)
        hi = min(len(values), i + half + 1)
        block = values[lo:hi]
        out.append(sum(block) / len(block))
    return out


def _read_fasta(path: Path) -> str:
    lines = [ln.strip() for ln in path.read_text(encoding='utf-8').splitlines() if ln.strip()]
    return ''.join(ln for ln in lines if not ln.startswith('>')).upper()


def _translate_rna(rna: str, code: dict[str, str]) -> str:
    return ''.join(code[rna[i:i+3]] for i in range(0, len(rna), 3) if len(rna[i:i+3]) == 3)


def _render_figure_01(deg: dict[str, int], outpath: Path) -> None:
    items = sorted(deg.items(), key=lambda kv: (-kv[1], kv[0]))
    labels = [k for k, _ in items]
    vals = [v for _, v in items]
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    bars = ax.bar(range(len(labels)), vals)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels)
    ax.set_ylabel('Number of codons')
    ax.set_xlabel('Lookup output')
    ax.set_ylim(0, max(vals) + 1.2)
    for bar, val in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width()/2, val + 0.08, str(val), ha='center', va='bottom', fontsize=8)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_02(codons: list[str], code: dict[str, str], D: sp.Matrix, outpath: Path) -> None:
    headers = [f'{p+1}{n}' for p in range(3) for n in ALPHABET]
    binary = [[int(v) for v in row] for row in D.tolist()]
    cmap = ListedColormap([PURPLE, YELLOW])
    fig = plt.figure(figsize=(12.8, 15.6))
    gs = GridSpec(1, 3, width_ratios=[12, 0.45, 1.35], wspace=0.12, figure=fig)
    ax0 = fig.add_subplot(gs[0, 0])
    cax = fig.add_subplot(gs[0, 1])
    ax1 = fig.add_subplot(gs[0, 2])
    im = ax0.imshow(binary, aspect='auto', interpolation='nearest', cmap=cmap, vmin=0, vmax=1)
    cb = fig.colorbar(im, cax=cax, ticks=[0, 1])
    cb.ax.set_yticklabels(['0', '1'])
    ax0.set_xticks(range(12))
    ax0.set_xticklabels(headers, rotation=90, fontsize=8)
    ax0.set_yticks(range(64))
    ax0.set_yticklabels(codons, fontsize=5.5)
    ax0.set_xlabel('One-hot coordinate')
    ax0.set_ylabel('Codon')
    ax1.set_xlim(0, 1)
    ax1.set_ylim(63.5, -0.5)
    ax1.axis('off')
    ax1.text(0.5, -2.0, 'Output', ha='center', va='center', fontweight='bold', fontsize=10)
    for i, codon in enumerate(codons):
        ax1.text(0.5, i, code[codon], ha='center', va='center', fontsize=6.5, family='monospace')
    fig.subplots_adjust(left=0.10, right=0.96, bottom=0.08, top=0.98, wspace=0.18)
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_03(D: sp.Matrix, outpath: Path) -> list[float]:
    # Use an explicit numerical SVD here; exact labels show the closed-form spectrum it discovers.
    svals = [float(v) for v in numerical_svd(D)[1]]
    fig, ax = plt.subplots(figsize=(9.2, 4.8))
    bars = ax.bar(range(1, 13), svals)
    ax.set_xticks(range(1, 13))
    ax.set_xlabel('Singular-value index')
    ax.set_ylabel('Singular value')
    for bar, val in zip(bars, svals):
        label = '4√3' if abs(val - 4 * (3 ** 0.5)) < 1e-9 else ('4' if abs(val - 4) < 1e-9 else '0')
        ax.text(bar.get_x()+bar.get_width()/2, val+0.08, label, ha='center', va='bottom', fontsize=8)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)
    return svals


def _render_figure_04(Dplus: sp.Matrix, outpath: Path) -> None:
    vals = [[float(v) for v in row] for row in Dplus.tolist()]
    cmap = ListedColormap([PURPLE, YELLOW])
    fig, ax = plt.subplots(figsize=(13.8, 4.8))
    im = ax.imshow(vals, aspect='auto', interpolation='nearest', cmap=cmap,
                   vmin=float(sp.Rational(-1,96)), vmax=float(sp.Rational(5,96)))
    ax.set_yticks(range(12))
    ax.set_yticklabels([f'{p+1}{n}' for p in range(3) for n in ALPHABET], fontsize=8)
    ax.set_xlabel('Codon index')
    ax.set_ylabel('Coordinate')
    cbar = fig.colorbar(im, ax=ax, ticks=[float(sp.Rational(-1,96)), float(sp.Rational(5,96))])
    cbar.ax.set_yticklabels(['−1/96', '5/96'])
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_05(hvals: dict[int, set[sp.Rational]], outpath: Path) -> None:
    xs = sorted(hvals)
    exact = [next(iter(hvals[d])) for d in xs]
    ys = [float(v) for v in exact]
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    bars = ax.bar(xs, ys, width=0.65)
    ax.axhline(0, color='black', linewidth=0.8)
    ax.set_xticks(xs)
    ax.set_xlabel('Hamming distance between codons')
    ax.set_ylabel('Projector entry')
    for bar, val in zip(bars, exact):
        y = float(val)
        ax.text(bar.get_x()+bar.get_width()/2, y + (0.008 if y >= 0 else -0.008), str(val),
                ha='center', va='bottom' if y >= 0 else 'top', fontsize=9)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_06(beta_map: dict[str, sp.Rational], outpath: Path) -> None:
    labels = [f'{p}{n}' for p in (1,2,3) for n in ALPHABET]
    vals = [float(beta_map[k]) for k in labels]
    fig, ax = plt.subplots(figsize=(10.3, 5.0))
    bars = ax.bar(range(12), vals)
    ax.axhline(0, color='black', linewidth=0.8)
    ax.axvline(3.5, color='0.7', linewidth=1.0)
    ax.axvline(7.5, color='0.7', linewidth=1.0)
    ax.set_xticks(range(12))
    ax.set_xticklabels(labels)
    ax.set_xlabel('Position / nucleotide coordinate')
    ax.set_ylabel('Hydropathy coefficient')
    ax.set_ylim(-5, 5)
    for bar, val in zip(bars, vals):
        ax.text(bar.get_x()+bar.get_width()/2, val + (0.12 if val >= 0 else -0.12), f'{val:.3f}',
                ha='center', va='bottom' if val >= 0 else 'top', fontsize=7.5)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_07(kd: dict[str, Fraction], aa_recon: dict[str, sp.Rational], regression: dict[str, object], outpath: Path) -> None:
    xs = [float(kd[aa]) for aa in AMINO_ACIDS]
    ys = [float(aa_recon[aa]) for aa in AMINO_ACIDS]
    fig, ax = plt.subplots(figsize=(6.8, 6.4))
    ax.scatter(xs, ys)
    for aa, x, y in zip(AMINO_ACIDS, xs, ys):
        ax.text(x + 0.05, y + 0.05, aa, fontsize=8)
    slope = float(regression['slope'])
    intercept = float(regression['intercept'])
    xmin, xmax = min(xs), max(xs)
    ax.plot([xmin, xmax], [slope*xmin + intercept, slope*xmax + intercept])
    ax.axhline(0, color='0.75', linewidth=0.8)
    ax.axvline(0, color='0.75', linewidth=0.8)
    ax.set_xlabel('Empirical Kyte–Doolittle hydropathy')
    ax.set_ylabel('Reconstructed hydropathy')
    ax.text(0.02, 0.98,
            f"slope = {slope:.6f}\nintercept = {intercept:.6f}\nr = {float(regression['r']):.6f}\nR² = {float(regression['r2']):.6f}",
            transform=ax.transAxes, va='top', ha='left', fontsize=8.5,
            bbox=dict(facecolor='white', edgecolor='0.75', alpha=0.85))
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _profile_data(root: Path, code: dict[str, str], kd: dict[str, Fraction]) -> dict[str, object]:
    rna = _read_fasta(root / 'data' / 'reaction_center_L_subunit_example_rna.fasta')
    return membrane_profile_comparison(rna, code, kd, window=19, ua_scale=4.5)

def _render_figure_08(profile: dict[str, object], outpath: Path) -> None:
    x = profile['positions']
    kd_profile = profile['kd_profile']
    ua_profile = profile['ua_profile']
    window = int(profile['window'])
    r = float(profile['pearson_r'])
    r2 = float(profile['r2'])
    fig = plt.figure(figsize=(10.8, 6.2))
    gs = GridSpec(2, 1, hspace=0.18, figure=fig)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[1, 0], sharex=ax1)
    ax1.plot(x, kd_profile, linewidth=1.0)
    ax1.axhline(0, color='0.55', linewidth=0.8)
    ax1.set_ylabel('KD score')
    ax1.tick_params(labelbottom=False)
    ax1.text(0.01, 0.92, f'Kyte–Doolittle; window = {window}', transform=ax1.transAxes, fontsize=8)
    ax2.plot(x, ua_profile, linewidth=1.0)
    ax2.axhline(0, color='0.55', linewidth=0.8)
    ax2.set_ylabel('U−A score')
    ax2.set_xlabel('Residue / codon position')
    ax2.set_ylim(-4.5, 4.5)
    ax2.text(0.01, 0.92, f'Second-position U=+1, A=−1, C/G=0; window = {window}; scaled to ±4.5', transform=ax2.transAxes, fontsize=8)
    ax2.text(0.99, 0.92, f'profile Pearson r = {r:.4f}; R² = {r2:.4f}', transform=ax2.transAxes, fontsize=8, ha='right')
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.09, top=0.98, hspace=0.18)
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_09(codons: list[str], code: dict[str, str], edges: list[tuple[str, str]], synonymous: set[tuple[str, str]], outpath: Path) -> None:
    order = ('G', 'A', 'C', 'U')
    idx = {n: i for i, n in enumerate(order)}
    # Match the clean projected-cube convention of the programmer-book contact figure:
    # position 1 vertical, position 2 horizontal, position 3 diagonal.
    v1 = (0.0, 1.55)    # first position
    v2 = (1.55, 0.0)    # second position
    v3 = (-0.58, -0.58) # third position
    origin = (1.95, 1.25)

    def pt(codon: str) -> tuple[float, float]:
        i1 = idx[codon[0]]
        i2 = idx[codon[1]]
        i3 = idx[codon[2]]
        x = origin[0] + i1 * v1[0] + i2 * v2[0] + i3 * v3[0]
        y = origin[1] + i1 * v1[1] + i2 * v2[1] + i3 * v3[1]
        return (x, y)

    fig, ax = plt.subplots(figsize=(7.4, 9.8))
    ax.set_aspect('equal')
    ax.axis('off')

    # All local lattice edges, then the synonymous subset emphasized.
    for a, b in edges:
        x1, y1 = pt(a)
        x2, y2 = pt(b)
        ax.plot([x1, x2], [y1, y2], color='0.82', linewidth=0.75, zorder=1)
    for a, b in edges:
        if tuple(sorted((a, b))) not in synonymous:
            continue
        x1, y1 = pt(a)
        x2, y2 = pt(b)
        ax.plot([x1, x2], [y1, y2], color='black', linewidth=1.65, zorder=2)

    for codon in codons:
        x, y = pt(codon)
        ax.text(x, y, code[codon], ha='center', va='center', fontsize=11.0, zorder=3,
                bbox=dict(facecolor='white', edgecolor='none', pad=0.10))

    # Keep the projection key in a legend rather than drawing axis text through the lattice.
    legend_text = (
        'Projection: position 1 vertical; position 2 horizontal; position 3 diagonal down-left\n'
        'Axis order on all three positions: G → A → C → U\n'
        'light gray: all 144 local edges; black: 44 synonymous edges'
    )
    ax.text(0.02, 0.02, legend_text, transform=ax.transAxes, fontsize=7.8, va='bottom', ha='left',
            bbox=dict(facecolor='white', edgecolor='0.7', boxstyle='round,pad=0.25', alpha=0.94))
    xs=[pt(c)[0] for c in codons]; ys=[pt(c)[1] for c in codons]
    ax.set_xlim(min(xs)-0.8, max(xs)+0.8)
    ax.set_ylim(min(ys)-1.0, max(ys)+0.6)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _multigraph_data(codons: list[str], code: dict[str, str], edges: list[tuple[str,str]]) -> Counter[tuple[str,str]]:
    out: Counter[tuple[str,str]] = Counter()
    for a,b in edges:
        u,v = code[a], code[b]
        out[tuple(sorted((u,v)))] += 1
    return out


def _render_figure_10(pair_instances: Counter[tuple[str,str]], outpath: Path) -> None:
    # Hand-tuned quotient layout chosen to match the clear contact-figure geometry.
    pos = {
        'W': (-3.05, 2.55), 'X': (-1.00, 1.85), 'C': (-0.05, 2.40), 'Y': (1.32, 1.78),
        'R': (-1.35, 1.05), 'Q': (-0.78, 0.35), 'H': (0.95, 0.68), 'S': (0.08, 0.12),
        'F': (3.60, -0.10), 'G': (-2.52, -0.15), 'K': (-1.70, -0.92), 'N': (-0.08, -1.08),
        'P': (1.55, -0.18), 'L': (2.42, -1.02), 'E': (-2.95, -2.02), 'D': (-1.95, -2.10),
        'T': (0.12, -1.82), 'A': (-0.92, -2.82), 'I': (1.72, -2.22), 'V': (0.10, -3.10), 'M': (3.18, -2.85),
    }
    fig, ax = plt.subplots(figsize=(8.4, 8.6))
    ax.set_aspect('equal')
    ax.axis('off')

    for (u, v), mult in sorted(pair_instances.items()):
        if u == v:
            continue
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        dx, dy = x2 - x1, y2 - y1
        length = (dx * dx + dy * dy) ** 0.5
        px, py = -dy / length, dx / length
        offsets = [0.038 * (i - (mult - 1) / 2) for i in range(mult)]
        for off in offsets:
            ax.plot([x1 + px * off, x2 + px * off], [y1 + py * off, y2 + py * off],
                    color='0.70', linewidth=0.55, zorder=1)

    loop_base_angles = {
        1: [20],
        2: [20, 200],
        3: [25, 145, 275],
        4: [20, 110, 200, 290],
        6: [15, 75, 135, 195, 255, 315],
    }
    angle_shift = {'R': 5, 'L': 0, 'S': 12, 'P': -8, 'T': -18, 'A': 18, 'V': -10, 'G': 10, 'I': -5, 'X': 10}
    for node, (x, y) in pos.items():
        mult = pair_instances.get((node, node), 0)
        if not mult:
            continue
        angles = loop_base_angles.get(mult, [360.0 * i / mult for i in range(mult)])
        shift = angle_shift.get(node, 0)
        for ang in angles:
            theta = (ang + shift) * pi / 180.0
            cx = x + 0.16 * cos(theta)
            cy = y + 0.16 * sin(theta)
            ax.add_patch(patches.Ellipse((cx, cy), width=0.25, height=0.46, angle=ang + shift,
                                         fill=False, edgecolor='0.15', linewidth=0.75, zorder=2))

    for node, (x, y) in pos.items():
        ax.text(x, y, node, ha='center', va='center', fontsize=12.0, fontweight='bold', zorder=4,
                bbox=dict(facecolor='white', edgecolor='0.85', boxstyle='circle,pad=0.18', alpha=0.96))
    ax.set_xlim(-3.45, 3.95)
    ax.set_ylim(-3.80, 2.85)
    legend = (
        'Vertices are labeled by lookup outputs. Black loops are synonymous edge instances.\n'
        'Light-gray interclass edges retain full parallel-edge multiplicity.\n'
        'Totals: 21 vertices, 44 loop instances, 100 interclass edge instances.'
    )
    ax.text(0.02, 0.01, legend, transform=ax.transAxes, fontsize=8, va='bottom', ha='left',
            bbox=dict(facecolor='white', edgecolor='0.7', boxstyle='round,pad=0.25', alpha=0.92))
    fig.tight_layout()
    fig.savefig(outpath, dpi=220, bbox_inches='tight')
    plt.close(fig)


def _render_figure_11(loops: dict[str,int], outpath: Path) -> None:
    items = sorted(loops.items(), key=lambda kv:(-kv[1],kv[0]))
    labels=[k for k,_ in items]; vals=[v for _,v in items]
    fig,ax=plt.subplots(figsize=(10.2,4.8))
    bars=ax.bar(range(len(labels)),vals)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels)
    ax.set_xlabel('Lookup output'); ax.set_ylabel('Self-loop multiplicity')
    ax.set_ylim(0,max(vals)+1)
    for bar,val in zip(bars,vals):
        ax.text(bar.get_x()+bar.get_width()/2,val+0.08,str(val),ha='center',va='bottom',fontsize=8)
    fig.tight_layout(); fig.savefig(outpath,dpi=220,bbox_inches='tight'); plt.close(fig)


def _render_figure_12(iso: list[dict[str,object]], outpath: Path) -> None:
    rows=sorted(iso,key=lambda r:(-int(r['score']),'-'.join(r['path'])))
    labels=['-'.join(r['path']) for r in rows]; vals=[int(r['score']) for r in rows]
    fig,ax=plt.subplots(figsize=(14,5.3))
    bars=ax.bar(range(len(labels)),vals)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels,rotation=90,fontsize=7)
    ax.set_ylabel('Synonymous-edge score'); ax.set_xlabel('Oriented nucleotide order')
    ax.set_ylim(min(vals)-2,max(vals)+3)
    for bar,val in zip(bars,vals):
        ax.text(bar.get_x()+bar.get_width()/2,val+0.15,str(val),ha='center',va='bottom',fontsize=6.5)
    fig.tight_layout(); fig.savefig(outpath,dpi=220,bbox_inches='tight'); plt.close(fig)


def _render_figure_13(dist: Counter[int], outpath: Path) -> None:
    scores=sorted(dist); counts=[dist[s] for s in scores]
    total=sum(counts); mean=sum(s*dist[s] for s in scores)/total
    expanded=[]
    for s in scores: expanded.extend([s]*dist[s])
    median=(expanded[(len(expanded)-1)//2]+expanded[len(expanded)//2])/2
    var=sum(dist[s]*(s-mean)**2 for s in scores)/total
    sd=var**0.5
    fig,ax=plt.subplots(figsize=(9.6,5.0))
    ax.bar(scores,counts,width=0.62)
    ax.set_xticks(scores); ax.set_xlabel('Synonymous-edge total'); ax.set_ylabel('Oriented cube count')
    ax.text(0.98,0.96,
            f'min = {min(scores)}\nmax = {max(scores)}\nmean = {mean:.1f}\nmedian = {median:.1f}\nSD = {sd:.1f}\ncount at max = {dist[max(scores)]}\ncount at min = {dist[min(scores)]}',
            transform=ax.transAxes,ha='right',va='top',fontsize=8.5,bbox=dict(facecolor='white',edgecolor='0.75'))
    fig.tight_layout(); fig.savefig(outpath,dpi=220,bbox_inches='tight'); plt.close(fig)


def _render_figure_14(families: dict[int,dict[str,object]], outpath: Path) -> None:
    common=set(families[1]['undirected']) & set(families[2]['undirected']) & set(families[3]['undirected'])
    common_text='; '.join('-'.join(p) for p in sorted(common))
    fig,ax=plt.subplots(figsize=(10.5,6.2)); ax.axis('off')
    boxes=[
        ('position 1',families[1]),('position 2',families[2]),('position 3',families[3])
    ]
    xs=[0.03,0.36,0.69]
    for x,(label,d) in zip(xs,boxes):
        rect=patches.FancyBboxPatch((x,0.57),0.27,0.34,boxstyle='round,pad=0.02',fill=False)
        ax.add_patch(rect)
        paths='\n'.join('-'.join(p) for p in d['undirected'])
        ax.text(x+0.135,0.82,f"{label}\nmax = {d['maximum']}\n\nundirected maximizing paths = {len(d['undirected'])}",ha='center',va='center',fontsize=9)
        ax.text(x+0.135,0.66,paths,ha='center',va='center',fontsize=8,family='monospace')
    mid=patches.FancyBboxPatch((0.30,0.27),0.40,0.14,boxstyle='round,pad=0.03',fill=False); ax.add_patch(mid)
    ax.text(0.50,0.35,'unique common undirected path',ha='center',va='center',fontsize=11,fontweight='bold')
    ax.text(0.50,0.29,common_text,ha='center',va='center',fontsize=13,fontweight='bold')
    bot=patches.FancyBboxPatch((0.40,0.08),0.20,0.08,boxstyle='round,pad=0.02',fill=False); ax.add_patch(bot)
    ax.text(0.50,0.12,'4 + 1 + 39 = 44',ha='center',va='center',fontsize=13,fontweight='bold')
    for x in (0.165,0.495,0.825):
        ax.annotate('',xy=(0.50,0.41),xytext=(x,0.57),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',linewidth=1.2))
    ax.annotate('',xy=(0.50,0.16),xytext=(0.50,0.27),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',linewidth=1.2))
    fig.tight_layout(); fig.savefig(outpath,dpi=220,bbox_inches='tight'); plt.close(fig)


def render_all(root: Path, report: dict[str,Any] | None = None) -> dict[str,Any]:
    fdir,tdir=_dirs(root)
    code=load_code_table(root/'data'/'standard_rna_code.csv')
    kd=load_property_table(root/'data'/'kyte_doolittle.csv')
    codons=canonical_codons()
    deg=degeneracies(codons,code)
    D=build_incidence_matrix(codons)
    Dplus=exact_pseudoinverse(D)
    P=projector(D,Dplus)
    hvals=projector_values_by_hamming(codons,P)
    h=codon_property_vector(codons,code,kd)
    beta=coefficient_vector(Dplus,h); beta_map=coefficient_dict(beta)
    hhat=fitted_field(D,beta)
    aa_recon=amino_acid_reconstruction(codons,code,hhat)
    regression=linear_regression(kd,aa_recon)
    pos_weights=position_pair_weights(code); totals=total_pair_weights(pos_weights)
    gacu=('G','A','C','U')
    edges=build_cube_edges(codons,(gacu,gacu,gacu)); scored=score_edges(edges,code)
    synonymous={tuple(sorted(e)) for e in scored['synonymous']}
    loops=loop_multiplicities(codons,code,gacu)
    iso=isotropic_rows(codons,code,pos_weights)
    spectra=positional_spectra(pos_weights)
    dist=anisotropic_distribution_from_spectra(spectra)
    families=maximum_families(pos_weights)
    pair_instances=_multigraph_data(codons,code,edges)
    profile=_profile_data(root,code,kd)

    # ---------- Figures ----------
    _render_figure_01(deg,fdir/'Figure_01.png')
    _write_csv(fdir/'Figure_01.csv',['output','degeneracy'],[[k,v] for k,v in sorted(deg.items(),key=lambda kv:(-kv[1],kv[0]))])

    _render_figure_02(codons,code,D,fdir/'Figure_02.png')
    _write_csv(fdir/'Figure_02.csv',['codon']+[f'{p+1}{n}' for p in range(3) for n in ALPHABET]+['output'],
               [[codon]+[int(v) for v in D.row(i)]+[code[codon]] for i,codon in enumerate(codons)])

    svals=_render_figure_03(D,fdir/'Figure_03.png')
    _write_csv(fdir/'Figure_03.csv',['index','singular_value'],[[i+1,f'{v:.12g}'] for i,v in enumerate(svals)])

    _render_figure_04(Dplus,fdir/'Figure_04.png')
    _write_csv(fdir/'Figure_04.csv',['coordinate']+[f'codon_{i+1:02d}' for i in range(64)],
               [[f'{p+1}{n}']+[str(Dplus[r,c]) for c in range(64)] for r,(p,n) in enumerate((p,n) for p in range(3) for n in ALPHABET)])

    _render_figure_05(hvals,fdir/'Figure_05.png')
    _write_csv(fdir/'Figure_05.csv',['hamming_distance','exact_projector_value','decimal'],
               [[d,str(next(iter(hvals[d]))),float(next(iter(hvals[d])))] for d in sorted(hvals)])

    _render_figure_06(beta_map,fdir/'Figure_06.png')
    _write_csv(fdir/'Figure_06.csv',['coordinate','exact','decimal'],[[k,str(beta_map[k]),float(beta_map[k])] for k in beta_map])

    _render_figure_07(kd,aa_recon,regression,fdir/'Figure_07.png')
    _write_csv(fdir/'Figure_07.csv',['amino_acid','empirical','reconstructed'],[[aa,float(kd[aa]),float(aa_recon[aa])] for aa in AMINO_ACIDS])
    _write_json(fdir/'Figure_07.json',{'regression':regression})

    _render_figure_08(profile,fdir/'Figure_08.png')
    _write_csv(fdir/'Figure_08.csv',['position','kyte_doolittle_profile','second_position_U_minus_A_profile'],
               [[pos,kd_v,ua_v] for pos,kd_v,ua_v in zip(profile['positions'],profile['kd_profile'],profile['ua_profile'])])
    _write_json(fdir/'Figure_08.json',{
        'window':profile['window'],'source_file':'data/reaction_center_L_subunit_example_rna.fasta',
        'U_score':1,'A_score':-1,'C_score':0,'G_score':0,'U_A_scale':profile['ua_scale'],
        'pearson_r':profile['pearson_r'],'r2':profile['r2'],
        'ua_on_kd_slope':profile['ua_on_kd_slope'],'ua_on_kd_intercept':profile['ua_on_kd_intercept'],
        'scope_note':'This statistic describes the single deposited example sequence; it is not a general membrane-protein benchmark.'
    })

    _render_figure_09(codons,code,edges,synonymous,fdir/'Figure_09.png')
    _write_json(fdir/'Figure_09.json',{
        'vertices':[{'codon':c,'output':code[c]} for c in codons],
        'edges':[{'a':a,'b':b,'synonymous':tuple(sorted((a,b))) in synonymous} for a,b in sorted(edges)],
        'summary':{'vertices':64,'edges':144,'synonymous':44,'nonsynonymous':100,'axis_order':['G','A','C','U']},
    })

    _render_figure_10(pair_instances,fdir/'Figure_10.png')
    _write_csv(fdir/'Figure_10.csv',['output_a','output_b','multiplicity'],[[a,b,m] for (a,b),m in sorted(pair_instances.items())])
    _write_json(fdir/'Figure_10.json',{'quotient_vertex_count':21,'edge_instance_total':sum(pair_instances.values()),'self_loop_total':sum(v for (a,b),v in pair_instances.items() if a==b)})

    _render_figure_11(loops,fdir/'Figure_11.png')
    _write_csv(fdir/'Figure_11.csv',['output','self_loop_multiplicity'],[[k,v] for k,v in sorted(loops.items(),key=lambda kv:(-kv[1],kv[0]))])

    _render_figure_12(iso,fdir/'Figure_12.png')
    _write_csv(fdir/'Figure_12.csv',['path','reverse','undirected','L1','L2','L3','score','direct_score'],
               [['-'.join(r['path']),'-'.join(r['reverse']),'-'.join(r['undirected']),r['L1'],r['L2'],r['L3'],r['score'],r['direct_score']] for r in sorted(iso,key=lambda r:(-int(r['score']),'-'.join(r['path'])))])

    _render_figure_13(dist,fdir/'Figure_13.png')
    _write_csv(fdir/'Figure_13.csv',['score','oriented_count'],[[s,dist[s]] for s in sorted(dist)])

    _render_figure_14(families,fdir/'Figure_14.png')
    _write_json(fdir/'Figure_14.json',families)

    # ---------- Tables ----------
    # Table 1: complete lookup, 16 rows x four codon/output pairs.
    pairs=[(c,code[c]) for c in codons]
    rows=[]
    for i in range(16):
        row=[]
        for block in range(4):
            c,o=pairs[i+16*block]; row.extend([c,o])
        rows.append(row)
    headers=[]
    for _ in range(4): headers += ['Codon','Output']
    _save_table_png(headers,rows,tdir/'Table_01.png',font_size=9.5,scale_y=1.45,figsize=(10.2,7.2))
    _write_csv(tdir/'Table_01.csv',['codon','output'],[[c,code[c]] for c in codons])

    # Table 2: output class, degeneracy, codon membership.
    members: dict[str,list[str]]=defaultdict(list)
    for c in codons: members[code[c]].append(c)
    order_outputs=sorted(deg,key=lambda k:(-deg[k],k))
    rows=[[o,str(deg[o]),' '.join(members[o])] for o in order_outputs]
    _save_table_png(['Output','Degeneracy','Codons'],rows,tdir/'Table_02.png',font_size=8.4,scale_y=1.22,figsize=(10.8,8.1),col_widths=[0.12,0.15,0.70])
    _write_csv(tdir/'Table_02.csv',['output','degeneracy','codons'],[[o,deg[o],' '.join(members[o])] for o in order_outputs])

    # Table 3: matrix invariants.
    eig=(D.T*D).eigenvals()
    inv_rows=[
        ['Matrix shape','64 × 12'],['Row weight','3'],['Column weight','16'],['Rank',str(D.rank())],['Right nullity',str(D.cols-D.rank())],
        ['Gram eigenvalue 48','multiplicity 1'],['Gram eigenvalue 16','multiplicity 9'],['Gram eigenvalue 0','multiplicity 2'],
        ['Singular value 4√3','multiplicity 1'],['Singular value 4','multiplicity 9'],['Singular value 0','multiplicity 2'],
    ]
    _save_table_png(['Invariant','Value'],inv_rows,tdir/'Table_03.png',font_size=10,scale_y=1.35,figsize=(7.4,5.6))
    _write_csv(tdir/'Table_03.csv',['invariant','value'],inv_rows)

    # Table 4: exact pseudoinverse/projector rules plus explicit SVD agreement.
    if report is None:
        from .verify import run
        report = run(root, write_results=False)
    svd_cmp = report['matrix']['svd_exact_comparison']
    rule_rows=[
        ['D⁺ entry: coordinate present in codon','5/96'],['D⁺ entry: coordinate absent from codon','−1/96'],
        ['Numerical SVD rank','10'],
        ['max |D⁺(SVD) − D⁺(exact)|',f"{svd_cmp['max_abs_difference_from_exact']:.3e}"],
        ['max SVD Moore–Penrose residual',f"{max(svd_cmp['moore_penrose_residuals'].values()):.3e}"],
        ['Projector: Hamming distance 0','5/32'],['Projector: Hamming distance 1','3/32'],
        ['Projector: Hamming distance 2','1/32'],['Projector: Hamming distance 3','−1/32'],
    ]
    _save_table_png(['Rule / comparison','Value'],rule_rows,tdir/'Table_04.png',font_size=9.4,scale_y=1.35,figsize=(8.7,5.3),col_widths=[0.72,0.25])
    _write_csv(tdir/'Table_04.csv',['rule_or_comparison','value'],rule_rows)

    # Table 5: 3x4 hydropathy coefficient matrix.
    coef_rows=[[str(p)]+[f'{float(beta_map[f"{p}{n}"]):.6f}' for n in ALPHABET] for p in (1,2,3)]
    _save_table_png(['Codon position']+list(ALPHABET),coef_rows,tdir/'Table_05.png',font_size=10.5,scale_y=1.8,figsize=(7.4,3.0))
    _write_csv(tdir/'Table_05.csv',['codon_position']+list(ALPHABET),coef_rows)

    # Table 6: complete isotropic enumeration.
    iso_rows=[['-'.join(r['path']),'-'.join(r['reverse']),'-'.join(r['undirected']),str(r['L1']),str(r['L2']),str(r['L3']),str(r['score'])]
              for r in sorted(iso,key=lambda r:(-int(r['score']),'-'.join(r['path'])))]
    _save_table_png(['Path','Reverse','Undirected','L1','L2','L3','Total'],iso_rows,tdir/'Table_06.png',font_size=7.6,scale_y=1.17,figsize=(12.8,8.5))
    _write_csv(tdir/'Table_06.csv',['path','reverse','undirected','L1','L2','L3','total'],iso_rows)

    # Table 7: pair weights.
    pair_order=[('A','G'),('A','C'),('A','U'),('C','G'),('C','U'),('G','U')]
    weight_rows=[[f'{a}-{b}',str(pos_weights[(a,b)][0]),str(pos_weights[(a,b)][1]),str(pos_weights[(a,b)][2]),str(totals[(a,b)])] for a,b in pair_order]
    _save_table_png(['Nucleotide pair','Position 1','Position 2','Position 3','Total'],weight_rows,tdir/'Table_07.png',font_size=10,scale_y=1.4,figsize=(8.6,4.5))
    _write_csv(tdir/'Table_07.csv',['nucleotide_pair','position_1','position_2','position_3','total'],weight_rows)

    # Table 8: maximum families and counts.
    common=set(families[1]['undirected']) & set(families[2]['undirected']) & set(families[3]['undirected'])
    max_rows=[]
    for axis in (1,2,3):
        paths='; '.join('-'.join(p) for p in families[axis]['undirected'])
        max_rows.append([f'Position {axis}',str(families[axis]['maximum']),str(len(families[axis]['oriented'])),str(len(families[axis]['undirected'])),paths])
    max_rows.append(['Cartesian product','44','192','24','Common: '+'; '.join('-'.join(p) for p in sorted(common))])
    _save_table_png(['Position','Max score','Oriented count','Undirected count','Undirected maximizing paths'],max_rows,tdir/'Table_08.png',font_size=7.8,scale_y=1.7,figsize=(14.2,4.8),col_widths=[0.14,0.12,0.14,0.14,0.43])
    _write_csv(tdir/'Table_08.csv',['position','max_score','oriented_count','undirected_count','undirected_maximizing_paths'],max_rows)

    # Table 9: book-core verification summary, directly selected from verifier output.
    if report is None:
        from .verify import run
        report=run(root,write_results=False)
    core_names=[
        'codon_count','translated_class_count','standard_degeneracy_profile','matrix_shape','row_sums','column_sums','matrix_rank','right_nullity',
        'gram_eigenvalues','pseudoinverse_entry_values','closed_form_equals_generic_exact_pinv','svd_vs_exact_pseudoinverse_max_abs',
        'moore_penrose_condition_1','moore_penrose_condition_2','moore_penrose_condition_3','moore_penrose_condition_4',
        'projector_values_by_hamming_distance','second_position_U_minus_A','amino_acid_regression_r','amino_acid_regression_r2',
        'membrane_profile_example_pearson_r','all_synonymous_hamming_one_pairs','GACU_cube_edge_count','GACU_synonymous_edges','GACU_nonsynonymous_edges',
        'GACU_positional_synonymous_decomposition','loop_total','loop_multiplicities_independent_fiber_pairs','isotropic_oriented_path_count',
        'isotropic_maximum','isotropic_unique_maximum_up_to_reversal','anisotropic_case_count','anisotropic_distribution_independent_cube_enumeration',
        'anisotropic_maximizer_count_oriented','anisotropic_undirected_maximizers','unique_common_undirected_path',
    ]
    check_map={c['name']:c for c in report['checks']}
    verify_rows_full=[]
    verify_rows_png=[]
    for name in core_names:
        c=check_map[name]
        observed = c['observed']
        expected = c['expected']
        if isinstance(expected, float) and isinstance(observed, str):
            try:
                observed = float(sp.N(sp.sympify(observed), 12))
            except Exception:
                pass
        obs_full=json.dumps(observed,ensure_ascii=False,sort_keys=True) if isinstance(observed,(dict,list)) else (f'{observed:.17g}' if isinstance(observed,float) else str(observed))
        exp_full=json.dumps(expected,ensure_ascii=False,sort_keys=True) if isinstance(expected,(dict,list)) else (f'{expected:.17g}' if isinstance(expected,float) else str(expected))
        obs_png=obs_full if len(obs_full)<=34 else obs_full[:31]+'…'
        exp_png=exp_full if len(exp_full)<=34 else exp_full[:31]+'…'
        kind=c.get('kind','unclassified')
        status='PASS' if c['pass'] else 'FAIL'
        verify_rows_full.append([name,kind,obs_full,exp_full,status])
        verify_rows_png.append([name,kind,obs_png,exp_png,status])
    summary_kind='summary'
    verify_rows_full.append(['ALL REQUIRED CHECKS',summary_kind,str(report['summary']['passed']),str(report['summary']['checks']),'PASS' if report['summary']['all_pass'] else 'FAIL'])
    verify_rows_png.append(['ALL REQUIRED CHECKS',summary_kind,str(report['summary']['passed']),str(report['summary']['checks']),'PASS' if report['summary']['all_pass'] else 'FAIL'])
    _save_table_png(['Invariant','Kind','Observed','Expected','Status'],verify_rows_png,tdir/'Table_09.png',font_size=6.2,scale_y=1.08,figsize=(15.0,13.0),bold_last_row=True,col_widths=[0.31,0.18,0.20,0.20,0.08])
    _write_csv(tdir/'Table_09.csv',['invariant','kind','observed','expected','status'],verify_rows_full)

    figures=sorted(str(p.relative_to(root)) for p in fdir.glob('Figure_*.png'))
    tables=sorted(str(p.relative_to(root)) for p in tdir.glob('Table_*.png'))
    siblings=sorted(str(p.relative_to(root)) for p in list(fdir.glob('Figure_*.*'))+list(tdir.glob('Table_*.*')) if p.suffix.lower() in {'.csv','.json'})
    manifest={
        'book_title':BOOK_TITLE,
        'package_version':PACKAGE_VERSION,
        'figure_count':len(figures),
        'table_count':len(tables),
        'figures':figures,
        'tables':tables,
        'machine_readable_siblings':siblings,
        'figure_15_status':'Not generated. Reserved for a future rigorously specified null-model module.',
    }
    _write_json(root/'results'/'artifact_manifest.json',manifest)
    _write_csv(root/'results'/'artifact_manifest.csv',['kind','path'],
               [['figure',p] for p in figures]+[['table',p] for p in tables]+[['data',p] for p in siblings])
    return manifest
