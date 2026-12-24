# Reproducing the probe bounds and sensor examples

This directory contains two independent families of graph certificates, exact checks of the finite calculations and a synthetic sensor experiment. It can be copied and run offline. The manuscript and technical supplement establish the reduction from continuous models to these finite calculations. This package checks the resulting inequalities, examples and games. It does not formally verify the analytic proofs.

## Running the checks

Open a terminal in the directory containing this file. Use Python 3.11 or later with assertions enabled and Node.js 18 or later with `node` on the executable search path. Leave `PYTHONOPTIMIZE` unset. The standard run uses only their built-in libraries.

```sh
python3 -B verify.py
```

The runner checks the directory against `SHA256SUMS.txt`, executes eight programmes and compares their JSON results with the reference files of the same stem. The final line should read `PASS  All requested checks completed`. A failed comparison or an unexpectedly accepted mutation stops the run with a non-zero exit status. Use `python3 -B verify.py --hashes` for the inventory check alone. Keep new files outside this directory. The inventory excludes itself and Python cache directories.

For an additional solution of the symmetric sensor problems, use an environment with NumPy and SciPy installed.

```sh
python3 -B verify.py --solve
```

HiGHS proposes numerical solutions. The programme reconstructs rational coefficients with denominators at most 1,000,000 and checks feasibility and matching objective values exactly. Different optimal witnesses may certify the same radii. The comparison uses the radii, endpoint flags and column counts as well as the game and cost table. The tested Linux environment used Python 3.12.16, Node.js 24.24.0, NumPy 2.3.5 and SciPy 1.17.0.

Both runs leave the data unchanged. To save regenerated copies of `radii.json`, `game.json` and `costs.tsv`, specify a new sibling directory.

```sh
python3 -B sensors/symmetric.py --out ../replication
```

Individual checks can also be inspected by running, for instance, `node geometry/certificates.mjs` or `python3 -B geometry/interpolation.py`. Each prints a JSON report. Fractions in JSON strings denote exact rational numbers. The sensor data are deterministic constructions. No observed motor data or random draws enter the calculations.

## Ordered graphs and four-probe inequalities

`geometry/certificates.mjs` generates the ordered simple graphs on four or five vertices with more than \(2n-4\) edges. The unit caps handle smaller edge counts. For each triangle \(i<j<k\), edge \(ik\) is long. Two closed branches designate either \(ij\) or \(jk\) as the smaller short edge, allowing ties.

| Vertices | Edges | Cases | Alternative leaves |
| ---: | ---: | ---: | ---: |
| 4 | 5 | 24 | 24 |
| 4 | 6 | 16 | 16 |
| 5 | 7 | 1,000 | 1,015 |
| 5 | 8 | 1,200 | 1,253 |
| 5 | 9 | 1,280 | 1,384 |
| 5 | 10 | 1,024 | 1,122 |
| Total | | 4,544 | 4,814 |

Both data files use compact JSON. The checker enumerates vertex and edge counts in increasing order, then edge subsets and triangle choices lexicographically. Vertices, complete-graph edge indices and row indices start at zero.

- `geometry/direct.json` maps each case to a list of multipliers. Each key concatenates the vertex count, an underscore, the selected edge indices, a hyphen and the smaller short-edge indices in triangle order.
- `geometry/alternative.json` contains one tree per case in enumeration order. Each tree uses preorder traversal. A null node bisects the interval for \(3200u\), initially \([0,320]\), and the left subtree comes first. The checker counts 270 splits and a maximum depth of five.

A certificate lists triples of row index, positive numerator and positive denominator. Unlisted rows have zero multiplier. The checker rebuilds the ordered rows \(Ay\le b\) for each case. It computes the minimum of
\(B-c^\mathsf{T}y-\lambda^\mathsf{T}(b-Ay)\) on the unit box by adding all negative coefficients to the constant after clearing denominators with `BigInt`. A non-negative minimum certifies the bound. A zero residual on this box need not correspond to equality in an admissible model. Twelve altered cases test the rejection of invalid multipliers, incomplete coverage and faulty trees.

`geometry/independent.py` rebuilds the direct systems from ordered graph masks. It checks the same witnesses with separate code using exact fractions, checks the centred cube and rejects twelve mutations. It processes 102,529 positive multipliers and finds 258 zero margins. The alternative calculation in `certificates.mjs` has its own witnesses.

`geometry/orientation.py` enumerates signed graphs and checks 6,048 width replacements on a finite grid. At the critical boundary it tests 726 signed affine inequalities. `geometry/obstruction.py` exhibits eight edge weights whose sum exceeds six under a weaker credit rule. The stronger system excludes them by a margin of 1/250 on triangle 123.

`geometry/interpolation.py` clears positive denominators and reconstructs nine Bernstein expansions by rational tensor interpolation. An additional grid of size \(6\times5\times2\times4\) per piece checks the identities under the multidegree bound \((5,4,1,3)\). Of 195 coefficients, 188 are positive and seven vanish. Non-negativity on the full box follows from the basis functions and coefficient signs.

## Sensor experiment

`sensors/catalogue.json` defines five unit-cost channels, a budget of two and two actions with utilities \(1/2\pm w/20\) at signal \(w\). The tolerance is 1/10. The labels in `sensors/costs.tsv` denote the empty purchase (`-`), five single channels and ten pairs. The rows contain channel costs, total cost and radii under the product model `P` and six target models.

`sensors/check.py` constructs generators independently of the numerical solver. It enumerates 167 integer points in \(C\) and 20 in each target face, giving 669 product generators and 876 per target. The 112 programmes cover 94,800 generator–design incidences before projection removes repetitions. The checker also examines the ten relabelled cuts and rejects ten in-memory changes.

In `sensors/radii.json`, index `radii` by model then design. Each primal row gives a weight, scale, signal and purchased readings. Weights sum to one, mean signal is one and mean readings vanish. The dual gives a constant, a positive signal slope and one coefficient per purchased reading. Its affine value is bounded by the scale at every generator and matches the primal mean scale at the required moments. The flag `safe` records safety at the critical radius. The count `columns` retains one minimum scale per signal and reading vector.

`sensors/game.json` gives the six-by-sixteen matrix of optimal radius divided by purchased radius. Nature sees the policy before the draw. The best pure loss is 2. Uniform draws from all ten pairs and the six target pairs give 19/10 and 11/6 respectively. The informed loss is 1. In `sensors/check.json` the six decoder tests record two readings, action and regret in that order. Ties select the first action.

`sensors/asymmetric.py` uses coordinates in fifths and 77,653 points in \(C\). It checks 112 radii including those of the relaxed model `13*`. The loss here is normalised by subtracting one and dividing by \(a-1\). With mass 1/3 on pair 12, the six initial contacts give 5/12 but the relaxed model gives 34/81. The threshold is 5/16. The 6,732 scalar tests complement the analytic description of the non-unique optimal lotteries.

`sensors/contacts.py` checks the column slacks in Section G4.1 of Online Resource 1 and tests their aggregate identity on all pure purchases for both profiles. It reconstructs the cross-pair masses on a grid with step 1/48 and checks the seventh model separately.
