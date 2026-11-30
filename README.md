# Ant Hill Simulation — Statistical Analysis

This work is heavily based on *"An Agent-Based Model of Ant Colony Energy and Population Dynamics: Effects of
Temperature and Food Fluctuation"* (Guo Xiaohui, 2014, ETSU). Values, proportions, and design decisions have, for the most part, been drawn from it.

## Authors

- **Enrique Luviano Núñez**

Final project for the Modeling and Simulation course, UNAM ENES Morelia.

---

*Developed with assistance from DeepSeek V3.*
## Model description

The simulation models the energy and population dynamics of an ant colony with a
**queen**, **workers** (active and inactive) and **larvae**. Each *tick* equals
10 minutes of simulated time (6 ticks = 1 hour, 144 ticks = 1 day).

Key components:

- **Metabolism (MTE)**: energy consumption depends on temperature according to the
  Metabolic Theory of Ecology.
- **Foraging**: active workers gather food during the day, proportional to seasonal
  availability and temperature.
- **Day/Night Cycle**: foragers will stop working during night.
- **Dynamic Temperature**: temperature will vary depending on the hour of the day and season of the year.
- **Reproductive reserve (*fat body*)**: the queen accumulates body fat continuously
  (as part of her metabolism, faithful to the paper), and only lays an egg when her
  reserve exceeds the energy cost of a larva.
- **Natural (age-controlled) death**: workers are born as larvas and age until they die of old age.
- **Emergency cannibalism**: ants will add deceased colony members to the reserve. Under mass mortality, the colony sacrifices larvae to
  recover energy.

## Experimental method

| Variable | Values |
|---|---|
| Temperature profile | Temperate, Tropical, Arid, Wintry |
| Food availability | Standard, Abundant, Scarce |
| Initial population | 50, 200, 800 workers |
| Replicates (seeds) | 10 per combination |

Factorial design: 4 × 3 × 3 = 36 combinations × 10 replicates = **360 simulations**
of **one year** (365 days = 52,560 ticks), each with a distinct (reproducible) seed.

## Results

### Global summary

- Total runs: 360.
- **Global extinction rate: 37.5%** (colonies die out mainly under scarce food;
  abundant food always sustains the colony, as predicted by hypothesis H2).

### Descriptive statistics

| Metric | Mean | SD | Min | Max |
|---|---|---|---|---|
| Final workers | 46.1 | 112 | 0 | 448 |
| Peak workers | 664 | 434 | 50 | 1,337 |
| Final larvae | 11.9 | 15.4 | 0 | 77 |
| Peak larvae | 137 | 88.4 | 13 | 500 |
| Final food (eu) | 2,735 | 6,641 | 0 | 19,000 |
| Queen fat body (eu) | 91,763,289 | 1.43×10⁸ | 125 | 5.51×10⁸ |

### Two-way ANOVA (final workers)

| Factor | F | p-value |
|---|---|---|
| Temperature | 45.0 | < 2e-16 *** |
| Food | 27.0 | 1.3e-11 *** |
| Temperature × Food | 26.4 | < 2e-16 *** |

**Both temperature and food are strongly significant**, with a strong interaction.

### Linear regression (final workers ~ temperature + food + initial population)

| Predictor | Estimate | p-value |
|---|---|---|
| Intercept (temperate) | +111 workers | 5e-16 *** |
| Tropical | −57 workers | 4.7e-5 *** |
| Arid | −59 workers | 2.1e-5 *** |
| Wintry | +61 workers | 1.2e-5 *** |
| Abundant food | +1.6 workers | 0.893 |
| Scarce food | −65 workers | 8.1e-8 *** |
| Initial population | −0.085 per worker | 3e-8 *** |

Warm climates (tropical/arid) reduce final population; wintry increases it (slower
metabolism conserves energy). Scarce food is strongly negative. Initial population has
a weak negative effect (a larger founding cohort ages out faster).

### Extinction rate (%) by condition

| Temperature | Standard | Abundant | Scarce |
|---|---|---|---|
| Temperate | 0% | 0% | 67% |
| Tropical | 37% | 0% | 100% |
| Arid | 53% | 0% | 100% |
| Wintry | 0% | 0% | 93% |

**Abundant food always prevents extinction** (0% everywhere, consistent with H2).
**Scarce food is near-fatal** (67–100%). **Standard food is intermediate**, with warm
climates (tropical/arid) being harsher than temperate/wintry — consistent with H1
(temperature elevation raises death risk).

## Figures

### Final and peak population by condition

![Final population](results/figures/boxplot_final_workers.png)

![Peak population](results/figures/boxplot_peak_workers.png)

### Extinction rate and reserves

![Extinction rate](results/figures/bar_extinction.png)

![Final food reserve](results/figures/bar_final_food.png)

### Initial population effect and heatmap

![Initial vs final population](results/figures/boxplot_init_vs_final.png)

![Heatmap](results/figures/heatmap_final_workers.png)

### Queen's fat body

![Reproductive reserve](results/figures/boxplot_repro_reserve.png)

## Conclusions

1. **Food is critical for survival**: abundant food guarantees colony viability (0%
   extinction); scarce food is near-fatal (67–100%). This confirms hypothesis H2.
2. **Temperature matters, especially in interaction with food**: warm climates
   (tropical/arid) reduce population and raise extinction risk, while wintry climates
   conserve energy and sustain colonies. This confirms hypothesis H1.


## How to reproduce

```bash
# Build
gcc -o anthill anthill.c -lm

# Interactive menu
./anthill

# Full sweep (requires R with ggplot2)
bash results/run_experiments.sh
Rscript results/analisis.R
```

## Files

- `anthill.c` — model source code.
- `results/experiments.csv` — raw results of the 360 simulations.
- `results/analisis.R` — R analysis and plotting script.
- `results/figures/*.png` — generated figures.
- `results/summary_temp_food.csv` — summary table temperature × food.
- `results/summary_population_temp.csv` — summary table population × temperature.
- `results/run_experiments.sh` — reproducible sweep script.
