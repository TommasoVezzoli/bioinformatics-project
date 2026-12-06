"""Run the full analysis: scenarios, NSGA-II perturbation search, and all figures.

Usage:
    python main.py
Figures are written to results/.
"""
import random

import matplotlib
import numpy as np

matplotlib.use("Agg")

from src.optimization import (  # noqa: E402
    extract_pareto_front, run_optimization, setup_nsga2, summarize_pareto_front,
)
from src.scenarios import SCENARIOS, run_all_scenarios, run_scenario  # noqa: E402
from src.visualization import generate_all_figures  # noqa: E402


def main() -> None:
    random.seed(42)
    np.random.seed(42)

    print("Combined gene expression per scenario (1 = expressed):")
    print(run_all_scenarios().to_string())

    pat_config, mat_config = SCENARIOS["pws_paternal_deletion"]
    _, _, healthy_combined = run_scenario("healthy")
    toolbox = setup_nsga2(pat_config, mat_config, healthy_combined)
    pareto = extract_pareto_front(run_optimization(toolbox, seed=42))
    summarize_pareto_front(pareto)

    generate_all_figures(pareto)


if __name__ == "__main__":
    main()
