"""Unit tests for Step 4: NSGA-II optimization."""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.scenarios import SCENARIOS, run_scenario
from src.optimization import (
    setup_nsga2, run_optimization, extract_pareto_front,
    decode_perturbation, summarize_pareto_front,
)


def test_optimization():
    """Run NSGA-II on PWS paternal deletion and verify results."""
    pat_config, mat_config = SCENARIOS['pws_paternal_deletion']
    _, _, healthy_combined = run_scenario('healthy')

    print("Setting up NSGA-II...")
    toolbox = setup_nsga2(pat_config, mat_config, healthy_combined)

    print("Running optimization (100 generations, pop=100)...")
    pop = run_optimization(toolbox, seed=42)

    pareto = extract_pareto_front(pop)
    summarize_pareto_front(pareto)

    # Verify: one perturbation (demethylation) restores every PWS gene, but in the
    # deletion case it also switches on maternal UBE3A-ATS, which silences the only
    # remaining copy of UBE3A: distance 1, not 0.
    single_perts = [ind for ind in pareto if ind.fitness.values[1] == 1]
    assert len(single_perts) > 0, "Should find at least one single-perturbation solution"

    best_single = min(single_perts, key=lambda x: x.fitness.values[0])
    dist = best_single.fitness.values[0]
    nodes = decode_perturbation(best_single)
    assert dist == 1, f"Demethylation should leave only UBE3A wrong, got dist={dist}"
    assert 'PWS_IC_methylated' in nodes, (
        f"Best single perturbation should be PWS_IC_methylated, got {nodes}"
    )

    # Verify: should also contain the zero-perturbation (disease) solution
    zero_perts = [ind for ind in pareto if ind.fitness.values[1] == 0]
    assert len(zero_perts) > 0, "Should find the zero-perturbation solution"
    assert zero_perts[0].fitness.values[0] > 0, "Zero perturbation should have non-zero distance"

    print("\nAll optimization tests passed!")


if __name__ == '__main__':
    test_optimization()
