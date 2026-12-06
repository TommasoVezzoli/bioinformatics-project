"""Perturbation evaluation framework for the PWS/AS Boolean network."""

from .network import PWSBooleanNetwork
from .scenarios import GENE_NODES, apply_deletion, combine_alleles

# Only computed nodes can be perturbed (not external parameters)
PERTURBABLE_NODES = [
    'PWS_IC_methylated',  # index 0: demethylation therapy
    'SNRPN',              # index 1: direct gene activation
    'MKRN3',              # index 2
    'MAGEL2',             # index 3
    'NDN',                # index 4
    'SNHG14',             # index 5
    'SNORD116',           # index 6: direct snoRNA delivery
    'SNORD115',           # index 7
    'UBE3A_ATS',          # index 8: antisense oligonucleotide
    'UBE3A',              # index 9
]
N_PERTURBABLE = 10


def _get_unperturbed_disease_state(config: dict[str, int]) -> dict[str, int]:
    """Run an allele to steady state and return the unperturbed disease state."""
    net = PWSBooleanNetwork(**config)
    state, _ = net.run_to_steady_state()
    return state


def _build_pinned_nodes(
    perturbation_vector: list[int],
    unperturbed_state: dict[str, int],
) -> dict[str, int]:
    """
    Convert a binary perturbation vector into pinned node values.

    A 1 at position i means: force node i to the OPPOSITE of its
    unperturbed disease value.
    """
    pinned = {}
    for i, do_perturb in enumerate(perturbation_vector):
        if do_perturb:
            node = PERTURBABLE_NODES[i]
            pinned[node] = 1 - unperturbed_state[node]
    return pinned


def evaluate_perturbation(
    perturbation_vector: list[int],
    disease_paternal_config: dict[str, int],
    disease_maternal_config: dict[str, int],
    healthy_combined: dict[str, int],
    perturb_which_allele: str = 'maternal',
) -> tuple[int, int]:
    """
    Apply perturbation to one allele in a disease scenario, simulate,
    combine with the other allele, and evaluate rescue quality.

    Args:
        perturbation_vector: Binary vector of length N_PERTURBABLE.
        disease_paternal_config: {AS_IC, PWS_IC_deleted} for paternal allele.
        disease_maternal_config: {AS_IC, PWS_IC_deleted} for maternal allele.
        healthy_combined: Target cell-level state to rescue toward.
        perturb_which_allele: Which allele to apply perturbation to.

    Returns:
        (rescue_distance, num_perturbations)

        rescue_distance: Hamming distance between perturbed combined state
                         and healthy combined state (lower = better).
        num_perturbations: Count of 1s in perturbation_vector.
    """
    num_perturbations = sum(perturbation_vector)

    # Get unperturbed disease state for the target allele
    if perturb_which_allele == 'maternal':
        perturb_config = disease_maternal_config
        other_config = disease_paternal_config
    else:
        perturb_config = disease_paternal_config
        other_config = disease_maternal_config

    # Simulate the unperturbed allele
    other_net = PWSBooleanNetwork(**other_config)
    other_state, _ = other_net.run_to_steady_state()
    # Same rule as run_scenario: a deleted allele expresses nothing, UBE3A included.
    other_state = apply_deletion(other_state, other_config)

    # Get unperturbed disease state to determine flip targets
    unperturbed = _get_unperturbed_disease_state(perturb_config)

    # Build pinned nodes from perturbation vector
    pinned = _build_pinned_nodes(perturbation_vector, unperturbed)

    # Simulate the perturbed allele with pins
    perturbed_net = PWSBooleanNetwork(**perturb_config)
    perturbed_state, _ = perturbed_net.run_to_steady_state_with_pins(pinned)
    perturbed_state = apply_deletion(perturbed_state, perturb_config)

    # Combine alleles
    if perturb_which_allele == 'maternal':
        combined = combine_alleles(other_state, perturbed_state)
    else:
        combined = combine_alleles(perturbed_state, other_state)

    # Compute rescue distance (Hamming distance on gene nodes)
    rescue_distance = sum(
        combined[gene] != healthy_combined[gene] for gene in GENE_NODES
    )

    return rescue_distance, num_perturbations
