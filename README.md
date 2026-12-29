# Radiation therapy treatment planning with linear programming

This project uses AMPL and CPLEX to choose the intensities of **126 radiation beams** on a **60 × 80 grid**. It compares two ways to select a plan after minimizing violations of the tumor and critical-tissue dose targets.

The distinction matters in the supplied example. Of the 54 pixels immediately outside the critical region, **44 are also tumor pixels**. Reducing dose along that boundary can conflict with the tumor dose target. The two-stage formulation gives priority to meeting the dose targets before considering how much radiation reaches the boundary.

## Run the models

Install AMPL with access to the CPLEX solver. Run the commands from the repository root so AMPL can resolve the relative input paths.

### Part C — Penalize dose near critical tissue

```sh
ampl EO1cactual.run
```

The script displays the minimum total violation, beam intensities, boundary coordinates and dose matrix. It writes the final dose grid to `beamactualc.out`.

### Part B — Minimize total beam intensity

[Part B’s data file](EO1aactual.dat) expects filenames ending in `_raw_actual.txt`. To use the same inputs as Part C, create local copies with those names before running the model. In a Unix shell, run the following from a fresh checkout.

```sh
cp tumor_raw.txt tumor_raw_actual.txt
cp critical_raw.txt critical_raw_actual.txt
cp beam_raw.txt beam_raw_actual.txt
ampl EO1b.run
```

The final dose grid is written to `beamactualb.out`.

[Part A](EO1a.run) references `EO1a.mod`, which is missing from this repository. Parts B and C use their own model files.

## Mathematical formulation

Let $x_k \ge 0$ be the intensity of beam $k$ and $b_{kij}$ its dose contribution per unit intensity at pixel $(i,j)$. The dose at each pixel is a linear combination of beam intensities.

$$
d_{ij} = \sum_{k=1}^{126} b_{kij} x_k
$$

The [tumor mask](tumor_raw.txt) defines a set $T$ of 564 pixels. The [critical-tissue mask](critical_raw.txt) defines a set $C$ of 136 pixels. Both models use the same [beam coefficients](beam_raw.txt).

### Stage 1 — Minimize total dose violations

The supplied data set a minimum tumor dose of 10 and a maximum critical-tissue dose of 2. Nonnegative slack variables measure the shortfall at each tumor pixel and the excess at each critical pixel.

$$
\begin{aligned}
Z_1^* = \min_{x,e^+,e^- \ge 0} \quad &
\sum_{(i,j)\in T} e^-_{ij} + \sum_{(i,j)\in C} e^+_{ij} \\
\text{subject to} \quad &
d_{ij} \ge 10 - e^-_{ij} && (i,j)\in T \\
& d_{ij} \le 2 + e^+_{ij} && (i,j)\in C
\end{aligned}
$$

A zero optimum means every dose target can be met simultaneously. A positive optimum measures the smallest combined violation achievable with the available beams.

### Stage 2 — Select among equally good first-stage plans

Both models retain the dose constraints and cap total slack at $Z_1^*$. This is a **lexicographic optimization** approach. The second objective can redistribute violations across pixels while preserving the best achievable total.

[Part B](EO1b.mod) minimizes the sum of beam intensities.

$$
\min \sum_k x_k
$$

[Part C](EO1cactual.mod) adds a penalty for dose delivered to the boundary set $E$. A pixel belongs to $E$ if it lies outside the critical region and shares an edge or corner with a critical pixel.

$$
\min \left(\sum_k x_k + p \sum_{(i,j)\in E} d_{ij}\right)
$$

The [Part C data file](EO1cactual.dat) sets $p = 100{,}000$. Setting $p = 0$ recovers Part B’s objective.

## Compare the plans

With identical inputs, the two runs should report the same Stage 1 optimum within solver tolerance. To see what the boundary penalty changes, compare the sum of beam intensities, total dose on $E$, and tumor shortfalls at the 44 overlapping pixels. The dose maps can reveal differences that the aggregate violation alone hides.

This is an educational optimization model. It has not been validated for clinical use.
