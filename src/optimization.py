"""NSGA-II multi-objective optimization for perturbation discovery."""

import random

from deap import base, creator, tools, algorithms

from .perturbation import evaluate_perturbation, N_PERTURBABLE, PERTURBABLE_NODES


def setup_nsga2(
    disease_pat_config: dict[str, int],
    disease_mat_config: dict[str, int],
    healthy_combined: dict[str, int],
    perturb_which_allele: str = 'maternal',
) -> base.Toolbox:
    """Set up and return the DEAP toolbox configured for our problem."""
    # Avoid duplicate class creation across multiple calls
    if not hasattr(creator, "FitnessMulti"):
        creator.create("FitnessMulti", base.Fitness, weights=(-1.0, -1.0))
    if not hasattr(creator, "Individual"):
        creator.create("Individual", list, fitness=creator.FitnessMulti)

    toolbox = base.Toolbox()
    toolbox.register("attr_bool", random.randint, 0, 1)
    toolbox.register("individual", tools.initRepeat, creator.Individual,
                     toolbox.attr_bool, n=N_PERTURBABLE)
    toolbox.register("population", tools.initRepeat, list, toolbox.individual)
    toolbox.register("mate", tools.cxTwoPoint)
    toolbox.register("mutate", tools.mutFlipBit, indpb=0.1)
    toolbox.register("select", tools.selNSGA2)

    def eval_fitness(individual):
        return evaluate_perturbation(
            individual, disease_pat_config, disease_mat_config,
            healthy_combined, perturb_which_allele
        )

    toolbox.register("evaluate", eval_fitness)
    return toolbox


def run_optimization(toolbox: base.Toolbox, seed: int = 42) -> list:
    """Run NSGA-II and return the final population."""
    random.seed(seed)

    pop = toolbox.population(n=100)

    # Evaluate initial population
    fitnesses = list(map(toolbox.evaluate, pop))
    for ind, fit in zip(pop, fitnesses):
        ind.fitness.values = fit

    # Run evolution for 100 generations
    for gen in range(100):
        offspring = algorithms.varAnd(pop, toolbox, cxpb=0.7, mutpb=0.3)
        fits = list(map(toolbox.evaluate, offspring))
        for ind, fit in zip(offspring, fits):
            ind.fitness.values = fit
        pop = toolbox.select(pop + offspring, k=100)

    return pop


def extract_pareto_front(pop: list) -> list:
    """Extract non-dominated (Pareto-optimal) solutions from the population."""
    fronts = tools.sortNondominated(pop, len(pop), first_front_only=True)
    return fronts[0]


def decode_perturbation(individual: list) -> list[str]:
    """Return the names of perturbed nodes for a given individual."""
    return [PERTURBABLE_NODES[i] for i, v in enumerate(individual) if v == 1]


def summarize_pareto_front(pareto: list) -> None:
    """Print a summary of the Pareto front solutions."""
    print(f"\n{'='*60}")
    print(f"Pareto Front: {len(pareto)} non-dominated solutions")
    print(f"{'='*60}")
    print(f"{'N_Pert':>8}  {'Distance':>10}  Perturbed Nodes")
    print(f"{'-'*8}  {'-'*10}  {'-'*30}")

    # Deduplicate and sort by number of perturbations
    seen = set()
    unique = []
    for ind in pareto:
        key = tuple(ind)
        if key not in seen:
            seen.add(key)
            unique.append(ind)
    unique.sort(key=lambda x: (x.fitness.values[1], x.fitness.values[0]))

    for ind in unique:
        dist, n_pert = ind.fitness.values
        nodes = decode_perturbation(ind)
        print(f"{int(n_pert):>8}  {int(dist):>10}  {nodes}")

    # Identify best single perturbation
    single_perts = [ind for ind in pareto if ind.fitness.values[1] == 1]
    if single_perts:
        best_single = min(single_perts, key=lambda x: x.fitness.values[0])
        dist, _ = best_single.fitness.values
        nodes = decode_perturbation(best_single)
        print(f"\nBest single perturbation: {nodes} (rescue distance={int(dist)})")

    # Identify knee point (best tradeoff: lowest dist + n_pert sum)
    best_knee = min(pareto, key=lambda x: sum(x.fitness.values))
    dist, n_pert = best_knee.fitness.values
    nodes = decode_perturbation(best_knee)
    print(f"Knee point: {nodes} (distance={int(dist)}, perturbations={int(n_pert)})")
