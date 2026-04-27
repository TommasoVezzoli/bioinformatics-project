"""Unit tests for Step 2: Scenario runner."""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.scenarios import run_all_scenarios, GENE_NODES

# Expected combined outputs from the spec
EXPECTED = {
    'healthy':                     [1, 1, 1, 1, 1, 1, 1, 1, 1],
    'pws_paternal_deletion':       [0, 0, 0, 0, 0, 0, 0, 0, 1],
    'pws_maternal_upd':            [0, 0, 0, 0, 0, 0, 0, 0, 1],
    'angelman_maternal_deletion':  [1, 1, 1, 1, 1, 1, 1, 1, 0],
    'angelman_imprinting_defect':  [1, 1, 1, 1, 1, 1, 1, 1, 0],
}


def test_all_scenarios():
    """Verify combined cell states match the spec's expected table."""
    df = run_all_scenarios()
    print()

    for scenario, expected_vals in EXPECTED.items():
        for gene, expected in zip(GENE_NODES, expected_vals):
            actual = df.loc[scenario, gene]
            assert actual == expected, (
                f"MISMATCH: {scenario}/{gene}: expected {expected}, got {actual}"
            )

    print("All scenario outputs match expected values!")


if __name__ == '__main__':
    test_all_scenarios()
