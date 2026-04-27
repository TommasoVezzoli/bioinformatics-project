"""Test that all visualization figures generate without errors."""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

import matplotlib
matplotlib.use('Agg')  # non-interactive backend

from src.scenarios import SCENARIOS, run_scenario
from src.optimization import setup_nsga2, run_optimization, extract_pareto_front
from src.visualization import generate_all_figures


def test_generate_all_figures():
    """Generate all 6 figures and verify they exist."""
    pat_config, mat_config = SCENARIOS['pws_paternal_deletion']
    _, _, healthy_combined = run_scenario('healthy')

    toolbox = setup_nsga2(pat_config, mat_config, healthy_combined)
    pop = run_optimization(toolbox, seed=42)
    pareto = extract_pareto_front(pop)

    generate_all_figures(pareto)

    results_dir = os.path.join(os.path.dirname(__file__), '..', 'results')
    expected_files = [
        'network_diagram.png',
        'scenario_heatmap.png',
        'pareto_front.png',
        'perturbation_frequency.png',
        'rescue_heatmap.png',
        'allele_detail.png',
    ]
    for fname in expected_files:
        fpath = os.path.join(results_dir, fname)
        assert os.path.exists(fpath), f"Missing: {fpath}"
        assert os.path.getsize(fpath) > 0, f"Empty: {fpath}"
        print(f"  OK: {fname}")

    print("\nAll 6 figures generated successfully!")


if __name__ == '__main__':
    test_generate_all_figures()
