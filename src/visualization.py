"""All plots and figures for the PWS Boolean network project."""

import os

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import networkx as nx
import numpy as np
import pandas as pd
import seaborn as sns

from .scenarios import GENE_NODES, run_scenario, SCENARIOS
from .perturbation import (
    evaluate_perturbation, PERTURBABLE_NODES, N_PERTURBABLE,
)
from .optimization import extract_pareto_front, decode_perturbation

RESULTS_DIR = os.path.join(os.path.dirname(__file__), '..', 'results')

# Consistent color scheme
COLOR_ON = '#2ecc71'   # green
COLOR_OFF = '#e74c3c'  # red
CMAP_BINARY = sns.color_palette([COLOR_OFF, COLOR_ON], as_cmap=True)


def _ensure_results_dir() -> None:
    os.makedirs(RESULTS_DIR, exist_ok=True)


# ---------- Figure 1: Network Wiring Diagram ----------

def plot_network_diagram(save_path: str | None = None) -> None:
    """Draw the Boolean network wiring diagram."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'network_diagram.png')

    G = nx.DiGraph()

    # Node categories
    regulatory = ['AS_IC', 'PWS_IC_deleted', 'PWS_IC_methylated', 'PWS_IC_active']
    protein_coding = ['SNRPN', 'MKRN3', 'MAGEL2', 'NDN', 'UBE3A']
    ncrna = ['SNHG14', 'SNORD116', 'SNORD115', 'UBE3A_ATS']

    all_nodes = regulatory + protein_coding + ncrna
    for n in all_nodes:
        G.add_node(n)

    # Edges: (source, target, type)
    activation_edges = [
        ('AS_IC', 'PWS_IC_methylated'),
        ('PWS_IC_active', 'SNRPN'),
        ('PWS_IC_active', 'MKRN3'),
        ('PWS_IC_active', 'MAGEL2'),
        ('PWS_IC_active', 'NDN'),
        ('PWS_IC_active', 'SNHG14'),
        ('SNHG14', 'SNORD116'),
        ('SNHG14', 'SNORD115'),
        ('SNHG14', 'UBE3A_ATS'),
    ]
    inhibition_edges = [
        ('PWS_IC_methylated', 'PWS_IC_active'),
        ('PWS_IC_deleted', 'PWS_IC_active'),
        ('UBE3A_ATS', 'UBE3A'),
    ]

    for src, tgt in activation_edges:
        G.add_edge(src, tgt, edge_type='activation')
    for src, tgt in inhibition_edges:
        G.add_edge(src, tgt, edge_type='inhibition')

    # Layered layout
    pos = {
        # Layer 0: external parameters
        'AS_IC': (0, 4),
        'PWS_IC_deleted': (2, 4),
        # Layer 1: regulatory
        'PWS_IC_methylated': (0, 3),
        'PWS_IC_active': (1, 2),
        # Layer 2: direct targets
        'SNRPN': (-1.5, 1),
        'MKRN3': (-0.5, 1),
        'MAGEL2': (0.5, 1),
        'NDN': (1.5, 1),
        'SNHG14': (2.5, 1),
        # Layer 3: SNHG14 targets
        'SNORD116': (1.5, 0),
        'SNORD115': (2.5, 0),
        'UBE3A_ATS': (3.5, 0),
        # Layer 4: UBE3A
        'UBE3A': (3.5, -1),
    }

    # Node colors
    node_colors = []
    for n in G.nodes():
        if n in regulatory:
            node_colors.append('#3498db')   # blue
        elif n in protein_coding:
            node_colors.append('#2ecc71')   # green
        else:
            node_colors.append('#e67e22')   # orange

    fig, ax = plt.subplots(1, 1, figsize=(12, 8))

    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                           node_size=2000, edgecolors='black', linewidths=1.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7, font_weight='bold')

    # Draw activation edges (solid arrows)
    act_edges = [(u, v) for u, v, d in G.edges(data=True) if d['edge_type'] == 'activation']
    nx.draw_networkx_edges(G, pos, edgelist=act_edges, ax=ax,
                           edge_color='black', arrows=True,
                           arrowstyle='->', arrowsize=20, width=1.5,
                           connectionstyle='arc3,rad=0.05')

    # Draw inhibition edges (dashed, flat head)
    inh_edges = [(u, v) for u, v, d in G.edges(data=True) if d['edge_type'] == 'inhibition']
    nx.draw_networkx_edges(G, pos, edgelist=inh_edges, ax=ax,
                           edge_color='red', arrows=True,
                           arrowstyle='-[', arrowsize=15, width=1.5,
                           style='dashed', connectionstyle='arc3,rad=0.05')

    # Legend
    legend_handles = [
        mpatches.Patch(color='#3498db', label='Regulatory'),
        mpatches.Patch(color='#2ecc71', label='Protein-coding gene'),
        mpatches.Patch(color='#e67e22', label='ncRNA'),
    ]
    ax.legend(handles=legend_handles, loc='lower left', fontsize=10)
    ax.set_title('PWS/AS Imprinted Locus Boolean Network', fontsize=14, fontweight='bold')
    ax.axis('off')

    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Figure 2: Scenario Comparison Heatmap ----------

def plot_scenario_heatmap(save_path: str | None = None) -> None:
    """Draw a heatmap of gene expression across all scenarios."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'scenario_heatmap.png')

    rows = {}
    for name in SCENARIOS:
        _, _, combined = run_scenario(name)
        rows[name] = [combined[g] for g in GENE_NODES]

    df = pd.DataFrame(rows, index=GENE_NODES).T

    fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    sns.heatmap(df, annot=True, fmt='d', cmap=CMAP_BINARY,
                linewidths=1, linecolor='white', cbar=False,
                vmin=0, vmax=1, ax=ax)
    ax.set_title('Gene Expression Across Disease Scenarios', fontsize=14, fontweight='bold')
    ax.set_ylabel('')
    ax.set_xlabel('')
    ax.tick_params(axis='x', rotation=45)

    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Figure 3: Pareto Front ----------

def plot_pareto_front(pareto: list, save_path: str | None = None) -> None:
    """Scatter plot of the Pareto front."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'pareto_front.png')

    distances = [int(ind.fitness.values[0]) for ind in pareto]
    n_perts = [int(ind.fitness.values[1]) for ind in pareto]

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    ax.scatter(n_perts, distances, s=120, c='#3498db', edgecolors='black',
               linewidths=1, zorder=3)

    # Annotate interesting points
    seen = set()
    for ind in pareto:
        d, n = int(ind.fitness.values[0]), int(ind.fitness.values[1])
        key = (d, n)
        if key not in seen:
            seen.add(key)
            nodes = decode_perturbation(ind)
            label = ', '.join(nodes) if nodes else 'no intervention'
            ax.annotate(label, (n, d), textcoords='offset points',
                        xytext=(10, 5), fontsize=8, fontstyle='italic')

    ax.set_xlabel('Number of Perturbations', fontsize=12)
    ax.set_ylabel('Rescue Distance (0 = perfect)', fontsize=12)
    ax.set_title('NSGA-II Pareto Front: Perturbation vs Rescue Quality',
                 fontsize=14, fontweight='bold')
    ax.set_xticks(range(0, N_PERTURBABLE + 1))
    ax.set_ylim(-0.5, max(distances) + 1)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Figure 4: Perturbation Frequency Bar Chart ----------

def plot_perturbation_frequency(pareto: list, save_path: str | None = None) -> None:
    """Horizontal bar chart of perturbation frequency in Pareto-optimal solutions."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'perturbation_frequency.png')

    n_pareto = len(pareto)
    freq = {node: 0 for node in PERTURBABLE_NODES}
    for ind in pareto:
        for node in decode_perturbation(ind):
            freq[node] += 1

    # Convert to fraction
    names = list(freq.keys())
    fracs = [freq[n] / n_pareto for n in names]

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    colors = plt.cm.YlOrRd(np.array(fracs) / max(max(fracs), 1e-9))
    y_pos = range(len(names))
    ax.barh(y_pos, fracs, color=colors, edgecolor='black', linewidth=0.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names)
    ax.set_xlabel('Frequency in Pareto Front', fontsize=12)
    ax.set_title('Perturbation Frequency Across Pareto-Optimal Solutions',
                 fontsize=14, fontweight='bold')
    ax.set_xlim(0, 1.05)
    ax.invert_yaxis()

    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Figure 5: Rescue Comparison Heatmap ----------

def plot_rescue_heatmap(
    pareto: list,
    disease_name: str = 'pws_paternal_deletion',
    save_path: str | None = None,
) -> None:
    """Heatmap comparing healthy, disease, and best k-perturbation rescues."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'rescue_heatmap.png')

    _, _, healthy_combined = run_scenario('healthy')
    _, _, disease_combined = run_scenario(disease_name)
    pat_config, mat_config = SCENARIOS[disease_name]

    rows = {
        'Healthy': [healthy_combined[g] for g in GENE_NODES],
        f'{disease_name}': [disease_combined[g] for g in GENE_NODES],
    }

    # Find best solutions for 1, 2, 3 perturbations
    by_n: dict[int, list] = {}
    for ind in pareto:
        n = int(ind.fitness.values[1])
        if n not in by_n:
            by_n[n] = []
        by_n[n].append(ind)

    for k in [1, 2, 3]:
        if k in by_n:
            best = min(by_n[k], key=lambda x: x.fitness.values[0])
            dist, _ = best.fitness.values

            # Simulate the rescue to get the combined state
            pinned_nodes = decode_perturbation(best)
            from .perturbation import _get_unperturbed_disease_state, _build_pinned_nodes
            from .network import PWSBooleanNetwork

            other_net = PWSBooleanNetwork(**pat_config)
            other_state, _ = other_net.run_to_steady_state()

            unperturbed = _get_unperturbed_disease_state(mat_config)
            pinned = _build_pinned_nodes(list(best), unperturbed)

            perturbed_net = PWSBooleanNetwork(**mat_config)
            perturbed_state, _ = perturbed_net.run_to_steady_state_with_pins(pinned)

            from .scenarios import combine_alleles
            combined = combine_alleles(other_state, perturbed_state)

            label = f'Best {k}-pert (d={int(dist)}): {pinned_nodes}'
            rows[label] = [combined[g] for g in GENE_NODES]

    df = pd.DataFrame(rows, index=GENE_NODES).T

    fig, ax = plt.subplots(1, 1, figsize=(11, max(4, len(rows) * 0.8 + 1)))
    sns.heatmap(df, annot=True, fmt='d', cmap=CMAP_BINARY,
                linewidths=1, linecolor='white', cbar=False,
                vmin=0, vmax=1, ax=ax)
    ax.set_title('Rescue Comparison: Perturbation Effects',
                 fontsize=14, fontweight='bold')
    ax.set_ylabel('')
    ax.tick_params(axis='x', rotation=45)

    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Figure 6: Allele-Level Detail ----------

def plot_allele_detail(save_path: str | None = None) -> None:
    """Side-by-side heatmaps of paternal and maternal allele states."""
    _ensure_results_dir()
    if save_path is None:
        save_path = os.path.join(RESULTS_DIR, 'allele_detail.png')

    scenarios_to_show = ['healthy', 'pws_paternal_deletion']
    pat_rows = {}
    mat_rows = {}

    for name in scenarios_to_show:
        pat_state, mat_state, _ = run_scenario(name)
        pat_rows[name] = [pat_state[g] for g in GENE_NODES]
        mat_rows[name] = [mat_state[g] for g in GENE_NODES]

    df_pat = pd.DataFrame(pat_rows, index=GENE_NODES).T
    df_mat = pd.DataFrame(mat_rows, index=GENE_NODES).T

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 4))

    sns.heatmap(df_pat, annot=True, fmt='d', cmap=CMAP_BINARY,
                linewidths=1, linecolor='white', cbar=False,
                vmin=0, vmax=1, ax=ax1)
    ax1.set_title('Paternal Allele', fontsize=13, fontweight='bold')
    ax1.set_ylabel('')
    ax1.tick_params(axis='x', rotation=45)

    sns.heatmap(df_mat, annot=True, fmt='d', cmap=CMAP_BINARY,
                linewidths=1, linecolor='white', cbar=False,
                vmin=0, vmax=1, ax=ax2)
    ax2.set_title('Maternal Allele', fontsize=13, fontweight='bold')
    ax2.set_ylabel('')
    ax2.tick_params(axis='x', rotation=45)

    fig.suptitle('Parent-of-Origin Asymmetry in Imprinting',
                 fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved: {save_path}")


# ---------- Generate all figures ----------

def generate_all_figures(pareto: list) -> None:
    """Generate all 6 figures and save to results/."""
    plot_network_diagram()
    plot_scenario_heatmap()
    plot_pareto_front(pareto)
    plot_perturbation_frequency(pareto)
    plot_rescue_heatmap(pareto)
    plot_allele_detail()
    print(f"\nAll figures saved to {os.path.abspath(RESULTS_DIR)}")
