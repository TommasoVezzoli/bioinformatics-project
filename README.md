# Boolean network model of the Prader-Willi / Angelman locus

A Boolean network of the imprinted region on chromosome 15q11-q13, the locus behind
Prader-Willi syndrome (PWS) and Angelman syndrome (AS), and a multi-objective search
(NSGA-II) for the smallest intervention that restores healthy gene expression.

![Network wiring](results/network_diagram.png)

## What it does

1. **Model one allele.** 13 nodes: two fixed inputs (parent of origin, PWS imprinting-centre
   deletion) and 11 genes and regulatory elements (SNRPN, MKRN3, MAGEL2, NDN, SNHG14,
   SNORD116, SNORD115, UBE3A-ATS, UBE3A, ...) updated synchronously until a steady state.
2. **Simulate five scenarios.** Healthy, PWS by paternal deletion and by maternal uniparental
   disomy, AS by maternal deletion and by imprinting defect. The two alleles are combined with OR
   logic (a gene is expressed if either copy is).
3. **Search for rescues.** NSGA-II (DEAP) over which nodes to pin, minimising two objectives at
   once: Hamming distance from the healthy expression profile, and the number of interventions.

## Results

The model reproduces the expected expression pattern in all five scenarios:

![Scenario heatmap](results/scenario_heatmap.png)

For PWS by paternal deletion, no intervention leaves the full disease state (distance 8 from
healthy). The best single intervention, **demethylating the maternal PWS imprinting centre**,
reactivates every PWS gene, but it is not a complete rescue (distance 1): in a deletion patient
the maternal chromosome holds the only copy of UBE3A, and activating the maternal locus also
switches on UBE3A-ATS, which silences it. The model reproduces the known risk of this
therapeutic strategy, and no combination of interventions in it removes the trade-off.

![Pareto front](results/pareto_front.png)

| Figure | Shows |
|---|---|
| `network_diagram.png` | Wiring of the network |
| `scenario_heatmap.png` | Combined expression per scenario |
| `pareto_front.png` | Rescue distance vs number of interventions |
| `perturbation_frequency.png` | How often each node appears on the front |
| `rescue_heatmap.png` | Expression after each candidate rescue |
| `allele_detail.png` | Paternal and maternal allele states separately |

## Limitations

Boolean states collapse continuous expression to on/off; 13 nodes are a small slice of the real
regulation; there is no tissue specificity; synchronous updates can miss behaviour that
asynchronous models show; a deletion is a single flag rather than specific breakpoints.

## Running it

Requires Python 3.12. With [uv](https://docs.astral.sh/uv/):

```bash
uv sync
uv run python main.py      # prints the scenario table and Pareto front, writes results/
uv run pytest tests -q
```

or with pip: `pip install -r requirements.txt && python main.py`.
The step-by-step walkthrough is in [`notebooks/main_analysis.ipynb`](notebooks/main_analysis.ipynb).

## Layout

```
src/
  network.py        Boolean rules for one allele
  scenarios.py      the five scenarios and allele combination
  perturbation.py   pinning nodes and scoring a rescue
  optimization.py   NSGA-II setup (DEAP)
  visualization.py  all figures
tests/              pytest suite
results/            generated figures
```
