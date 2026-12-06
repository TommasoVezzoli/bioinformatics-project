"""Disease scenario definitions and runner for the PWS/AS Boolean network."""

import pandas as pd

from .network import PWSBooleanNetwork

# Gene-level nodes used for combined cell state
GENE_NODES = [
    'SNRPN', 'MKRN3', 'MAGEL2', 'NDN', 'SNHG14',
    'SNORD116', 'SNORD115', 'UBE3A_ATS', 'UBE3A',
]

# Scenario definitions: {name: (paternal_config, maternal_config)}
SCENARIOS = {
    'healthy': (
        {'AS_IC': 0, 'PWS_IC_deleted': 0},
        {'AS_IC': 1, 'PWS_IC_deleted': 0},
    ),
    'pws_paternal_deletion': (
        {'AS_IC': 0, 'PWS_IC_deleted': 1},
        {'AS_IC': 1, 'PWS_IC_deleted': 0},
    ),
    'pws_maternal_upd': (
        {'AS_IC': 1, 'PWS_IC_deleted': 0},
        {'AS_IC': 1, 'PWS_IC_deleted': 0},
    ),
    'angelman_maternal_deletion': (
        {'AS_IC': 0, 'PWS_IC_deleted': 0},
        {'AS_IC': 1, 'PWS_IC_deleted': 1},
    ),
    'angelman_imprinting_defect': (
        {'AS_IC': 0, 'PWS_IC_deleted': 0},
        {'AS_IC': 0, 'PWS_IC_deleted': 0},
    ),
}


def combine_alleles(paternal_state: dict[str, int], maternal_state: dict[str, int]) -> dict[str, int]:
    """
    Combine two allele states into a cell-level expression state.
    A gene is ON if expressed from either allele (OR).
    """
    combined = {}
    for gene in GENE_NODES:
        combined[gene] = max(paternal_state[gene], maternal_state[gene])
    return combined


def apply_deletion(state: dict[str, int], config: dict[str, int]) -> dict[str, int]:
    """A deleted region is physically absent: every gene on that allele is off."""
    if config.get('PWS_IC_deleted'):
        state = dict(state)
        for gene in GENE_NODES:
            state[gene] = 0
    return state


def run_scenario(name: str) -> tuple[dict[str, int], dict[str, int], dict[str, int]]:
    """
    Run a single scenario by name.

    Returns:
        (paternal_state, maternal_state, combined_state)
    """
    pat_config, mat_config = SCENARIOS[name]

    pat_net = PWSBooleanNetwork(**pat_config)
    pat_state, _ = pat_net.run_to_steady_state()

    mat_net = PWSBooleanNetwork(**mat_config)
    mat_state, _ = mat_net.run_to_steady_state()

    # When a region is deleted, all genes on that allele are physically absent
    pat_state = apply_deletion(pat_state, pat_config)
    mat_state = apply_deletion(mat_state, mat_config)

    combined = combine_alleles(pat_state, mat_state)
    return pat_state, mat_state, combined


def run_all_scenarios() -> pd.DataFrame:
    """
    Run all scenarios and return a DataFrame of combined cell-level states.

    Also prints per-allele and combined tables.
    """
    pat_rows = {}
    mat_rows = {}
    combined_rows = {}

    for name in SCENARIOS:
        pat_state, mat_state, combined = run_scenario(name)
        pat_rows[name] = {g: pat_state[g] for g in GENE_NODES}
        mat_rows[name] = {g: mat_state[g] for g in GENE_NODES}
        combined_rows[name] = combined

    df_pat = pd.DataFrame(pat_rows).T[GENE_NODES]
    df_mat = pd.DataFrame(mat_rows).T[GENE_NODES]
    df_combined = pd.DataFrame(combined_rows).T[GENE_NODES]

    print("=== Paternal Allele States ===")
    print(df_pat.to_string())
    print()
    print("=== Maternal Allele States ===")
    print(df_mat.to_string())
    print()
    print("=== Combined Cell States ===")
    print(df_combined.to_string())

    return df_combined
