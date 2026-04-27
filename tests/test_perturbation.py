"""Unit tests for Step 3: Perturbation framework."""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.perturbation import evaluate_perturbation, N_PERTURBABLE
from src.scenarios import run_scenario, SCENARIOS

# Get configs and healthy reference
pat_config, mat_config = SCENARIOS['pws_paternal_deletion']
_, _, healthy_combined = run_scenario('healthy')


def test_no_perturbation():
    """Perturbing nothing should give the disease state distance."""
    no_perturbation = [0] * N_PERTURBABLE
    dist, n = evaluate_perturbation(
        no_perturbation, pat_config, mat_config, healthy_combined
    )
    assert n == 0
    # PWS disease vs healthy: PWS genes (SNRPN, MKRN3, MAGEL2, NDN, SNHG14,
    # SNORD116, SNORD115) are off + UBE3A_ATS is off = 8 differences
    print(f"  No perturbation: distance={dist}, n_pert={n}")
    assert dist > 0, "Disease state should differ from healthy"


def test_demethylation_cascades():
    """Perturbing PWS_IC_methylated (index 0) should cascade and rescue."""
    demethylate = [0] * N_PERTURBABLE
    demethylate[0] = 1  # force PWS_IC_methylated = 0 on maternal allele
    dist, n = evaluate_perturbation(
        demethylate, pat_config, mat_config, healthy_combined
    )
    assert n == 1
    print(f"  Demethylation: distance={dist}, n_pert={n}")
    # Unmethylating PWS-IC on maternal allele reactivates the entire cascade
    assert dist == 0 or dist <= 1, (
        f"Demethylation should rescue most/all genes, got distance={dist}"
    )


def test_single_gene_perturbation():
    """Perturbing just SNORD116 (index 6) should only fix that one gene."""
    snord116_only = [0] * N_PERTURBABLE
    snord116_only[6] = 1
    dist, n = evaluate_perturbation(
        snord116_only, pat_config, mat_config, healthy_combined
    )
    assert n == 1
    print(f"  SNORD116 only: distance={dist}, n_pert={n}")
    # Should reduce distance by 1 compared to no perturbation
    no_pert_dist, _ = evaluate_perturbation(
        [0] * N_PERTURBABLE, pat_config, mat_config, healthy_combined
    )
    assert dist < no_pert_dist, "Single gene perturbation should reduce distance"


if __name__ == '__main__':
    print("Test 1: No perturbation gives disease state")
    test_no_perturbation()
    print("  PASSED")

    print("Test 2: Demethylation cascades to rescue")
    test_demethylation_cascades()
    print("  PASSED")

    print("Test 3: Single gene perturbation")
    test_single_gene_perturbation()
    print("  PASSED")

    print("\nAll Step 3 tests passed!")
