# Buying two probes under unknown dependence

**Replication software and data · Version 1.0.0**

Andrei Toma and Antonio Clim  
Department of Economic Informatics and Cybernetics, Bucharest University of Economic Studies, Bucharest, Romania  
Correspondence to Antonio Clim at antonio.clim@csie.ase.ro

Which measurement pairs should a buyer keep available when the joint model is unknown? This package reproduces the finite calculations and checks accompanying the paper and its technical supplement (Online Resource 1). The continuous results rely on the analytic proofs. Prices and utility assignments are synthetic. The calibration screen uses the 178 observations in the [UCI Wine dataset](https://doi.org/10.24432/C5PC7J).

## Where to start

| Research question | Entry point |
| --- | --- |
| Which pairings can be withdrawn or restored? | [Worked examples](examples.py), [quota and price calculations](Quotas/), [tables](Tables/) and [restoration without quotas](repair.py) |
| How can the finite certificates be checked? | [Verification instructions](Verification/README.md), [alternative calculation](Alternative.md) and [additional checks](Checks/) |
| What do the observations imply about eligible panels? | [Calibration protocol](Calibration/README.md) and [data attribution](RIGHTS.md) |
| How can the figure be reconstructed? | [Plotting script](Figures/figure.py), [exact input values](Figures/Figure_1.csv) and [rational checks](allocation.py) |

## Getting started

1. Download `two-probe-acquisition-v1.0.0.zip` and its SHA-256 checksum from the [version 1.0.0 release](https://github.com/antonioclim/two-probe-acquisition/releases/tag/v1.0.0). The checksum applies to the named asset. GitHub also supplies automatically generated source archives with different archive bytes.
2. Extract into a fresh directory, preserving the dotfiles. From the directory containing `reproduce.py`, run `python3 -B reproduce.py --integrity-only`. Use `python3 -B reproduce.py --examples` for a short demonstration with the Python standard library.
3. For the complete run, prepare the dependencies below in a separate environment. On Windows, `py -3.12 -X utf8` can replace `python3` when using the Python launcher with Python 3.12.

The [licence and data attribution](RIGHTS.md) distinguish the original software (MIT) from the documentation, results, artwork and Wine observations (CC BY 4.0). Cite the [software](CITATION.cff) and the original Wine dataset separately where applicable. Figure 1 can be rebuilt in a working copy with Inkscape 1.4 and Liberation Sans. The default checks use the supplied editable SVG without redrawing it.

## Reproduce the results offline

Extract the archive into a new directory. Run the following command from the directory containing this file.

~~~sh
python3 -B reproduce.py
~~~

The complete run requires Python 3.11 or later with assertions enabled, Node.js 18 or later available as `node` and the three Python packages in `requirements.txt`. Keep `PYTHONOPTIMIZE` unset. On Windows the Python launcher can be used as `py -3` in place of `python3`. The reference environment is Linux with Python 3.12.16, Node.js 24.24.0, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. The Python pins record the versions tested together. Use Python 3.12 to match this environment. With a local collection of wheels including transitive dependencies, install them in a separate environment before running the checks.

~~~sh
python3 -m pip install --no-index --find-links ../wheels -r requirements.txt
~~~

The checks require neither network access nor a proprietary solver. They write reports to the terminal and stop on the first failure. A successful complete run ends with `PASS  43 requested programmes completed.` The verification scripts include further subprogrammes. To run smaller subsets use one of the following options.

| Command | Coverage | Requirements |
|---|---|---|
| `python3 -B reproduce.py --integrity-only` | Both SHA-256 inventories | Python standard library |
| `python3 -B reproduce.py --examples` | Inventories, six-probe tables, menu masks and five-probe ticket tests and repair examples | Python standard library |
| `python3 -B reproduce.py --exact` | All of the above plus graph certificates, finite games, symbolic identities, weight tests, figure and rational checks | Python, Node.js and SymPy |

The root `SHA256SUMS.txt` covers all distributed files except itself, including the inventory in `Verification`. The latter covers only that directory apart from its own manifest. Keep new files and environments outside the extracted tree. Python cache directories and the Git metadata directory at the root of a standard checkout are ignored. Optional commands that generate files should be run on a working copy.

## Six probes, restrictions and minimum row counts

For Section 5 and Online Resource 1, Sections D2–D8, use `examples.py` with the Python standard library. The fixed reading geometry has one strong probe (1), two weak probes (2 and 3) and three probes in the other group (4, 5 and 6). Here s = 4/5 and L = 8. The scale factor a exceeds one. Changing a changes the generators. Section S5 separately holds the symmetric public profile fixed and varies only the admissibility condition. The quota m is the total probability of the two substitute purchases 12 and 13.

~~~sh
python3 -B examples.py --a 2
python3 -B examples.py --a 3 --quota 1/6
python3 -B examples.py --a 3 --exclude 12 14 15 16
python3 -B examples.py --a 3 --exclude 24
python3 -B examples.py --a 5
python3 -B examples.py --a 5 --exclude 12 13
python3 -B examples.py --a 5 --exclude 14 --quota 7/27
~~~

Use integers, decimals or fractions. The optional `--exclude` accepts distinct labels among the two substitutes, three strong cross-pairs (14, 15, 16) and six weak cross-pairs (24, 25, 26, 34, 35, 36). The eleven other purchases remain available. Exclusions restrict the buyer and leave the comparison radius unchanged. The optional `--quota` specifies an exact mass in [0,1]. Excluding both substitutes makes every positive quota infeasible. Invalid inputs give exit code 2.

JSON output gives the interval [`m_min`, `m_max`] of optimal masses, which reduces to the requested mass when a quota is specified. The algorithm minimises the upper envelope of affine bounds by evaluating endpoints and line intersections. It constructs one optimal lottery at `m_max` by equally splitting the mass among available substitutes, meeting the probability floors and placing any surplus on the first available weak cross-pair or the empty purchase. Omitted probabilities vanish. For the twelve rows in `row_losses`, the target pair names an ordinary row and a star identifies a relaxed row. The largest normalised loss w gives ratio 1 + (a − 1)w. The key `minimum_rows_full_simplex` always refers to the unrestricted loss function on all 22 purchases, including when a menu or quota is supplied.

| Factor | Optimal substitute mass without restrictions | Worst expected ratio | Minimum rows for all lotteries |
|---:|---:|---:|---:|
| 2 | 0 | 13/9 | 9 |
| 3 | [0, 1/3] | 17/9 | 9 |
| 5 | 28/109 | 301/109 | 12 |

At factor 3, losing all strong cross-pairs and one substitute preserves 17/9, whereas losing 24 raises the ratio to 2. At factor 5, withdrawing both substitutes costs 16/981 in ratio units. These calculations concern guarantees under uncertainty and use no monetary estimates.

Three files in `Tables` contain exact fractions. Import their columns as text to avoid automatic date conversions. `six_designs.csv` gives probabilities at the upper endpoint of each optimal interval. `six_menus.csv` gives eight menus per factor. `six_rows.csv` compares the optimum against the ordinary rows after withdrawing 14 with the relaxed score λ. Equality at a = 3 leaves the relaxed rows redundant. For each of these tables the following commands recalculate the values and print CSV to standard output. The last command checks all three files.

~~~sh
python3 -B examples.py --csv designs
python3 -B examples.py --csv menus
python3 -B examples.py --csv rows
python3 -B examples.py --check
~~~

The exact checks cover all 2,048 subsets of the eleven relevant purchases at each of the three factors, giving 6,144 cases. A strict witness is checked for each essential row. For each redundant row, the code checks a dominating convex combination of ordinary rows on every pure purchase. These tests are separate from the numerical margin calculations below.

## General bound and the deformed profiles

The following programmes reproduce the additional checks for Online Resource 1, Sections G2–G4 and D2–D8.

~~~sh
python3 -B Checks/identities.py
python3 -B Checks/weights.py
python3 -B Checks/deformation_geometry.py
python3 -B Checks/deformation_lp.py
python3 -B Checks/exposure.py
python3 -B Checks/availability.py
~~~

- `identities.py` uses SymPy and rational arithmetic to check the credit, absorption, tangency and mass identities, size bounds for n = 6 through 500 and the three six-probe choices.
- `weights.py` uses the Python standard library. It enumerates 1,671,834 assignments on four finite grids. Of these, 344,955 reach the mass threshold before the ordering test. It adds 729 comparisons with direct order searches and 1,680 trials with a fixed seed. The test concerns the abstract weighted inequality. Feasible weights need not be geometrically realisable.
- `deformation_geometry.py` independently builds the two-state linear programmes from the graph generators. It checks 1,818 radii and 1,818 margins at the threshold across 63 graphs on five to eight probes. Two further solves illustrate the change in behaviour outside the theorem at s = 2/5.
- `deformation_lp.py` compares rational probability witnesses with 1,857 linear programmes on all purchases. There are 243 without a quota, 807 with an aggregate quota and 807 with individual quotas. The rational checks include 594 corners of the zero-slope mass sets.
- `exposure.py` measures the maximum margin of each row over the others in 39 games, solving 627 linear programmes. These include the five-probe transition at a = 3/2.
- `availability.py` removes every subset of the eleven relevant purchases in eight six-probe configurations, leaving all other purchases available. This gives 16,384 unrestricted problems and 24,576 additional problems with exact mass 1/5 or 2/3 when a substitute survives.

The last four programmes use NumPy and SciPy. Together they solve 47,082 linear programmes, with residual tolerance 1e-8. The exposure and availability checks use the same payoff matrix as the full-column tests and separate optimisation problems. The geometry tests build the polytopes independently. Numerical margins at a threshold cannot establish strict conflicts or certify analytic statements for arbitrary completions.

## Five probes, the sensor tables and the figure

The first three commands use Python and Node.js standard libraries. The last also requires NumPy and SciPy.

~~~sh
python3 -B allocation.py
python3 -B Figures/figure.py --check
python3 -B Verification/verify.py
python3 -B Verification/verify.py --solve
~~~

The first command compares the tables and the 25 policies in Fig. 1 with the stored radii, including all 48 ticket assignments by multiplicity. The second checks the rational data and editable SVG. To regenerate the SVG, PDF, EPS and 1200 dpi PNG use python3 -B Figures/figure.py without flags in a working copy. This requires Inkscape and Liberation Sans. Drawing coordinates are rounded for display. The verification directory has its own instructions, inventory and unchanged test fixtures. The solve option repeats the exact suite and adds numerical search with exact validation of the symmetric model. Different numerical witnesses may be equally valid. The final status line is PASS  All requested checks completed.

## Joint purchase quotas

From the same directory, the first two commands use only the Python standard library. The other two require NumPy and SciPy.

~~~sh
python3 -B Quotas/geometry_lp.py --certificates
python3 -B Quotas/lotteries.py
python3 -B Quotas/geometry_lp.py --check
python3 -B Quotas/lotteries.py --lp
~~~

The geometry script verifies the two-state programmes for every combination of 13 transfer factors, nine compatible graphs and 16 purchases. For each of 1,872 thresholds it checks both the minimum scale and the maximum strict margin at that scale. The compressed file stores sparse rational witnesses for the 3,744 primal and dual comparisons. The CSV and JSON files contain the corresponding radii. To regenerate all three files, use --generate ../new_checks with a destination which does not yet exist. Different bases can give distinct certificates of the same optimum.

The decision script reads the radii, reconstructs the losses and checks 5,238 choices of quota and factor, 6,656 test lotteries and 6,643 non-empty subsets. The --lp option adds 1,362 numerical checks on the full set of purchases, including exact and lower quotas. The numerical tolerance for the value is 1e-9. Section 6.3 gives the proof for all compatible completions. Section S7.1 proves the lower bounds for lists that may contain any such completion.

For the second profile at factor three, the five-probe allocation table gives one draw from 48 tickets at the unconstrained optimum. Section 6.5 instead allows an expected ratio of 1.84. In the order 12, 13, 14, 15, 23, 24, 25 the ticket counts are (71, 11, 11, 11, 32, 32, 32) out of 200. The comparator on the line in Fig. 1 uses (201, 33, 33, 33, 100, 100, 100) out of 600. Every ticket specifies two sensors and the model is fixed before the draw.

## Fixed quotas and total variation

These commands share the geometry data in Quotas/geometry_lp.json. The first two use the Python standard library. The last uses NumPy and SciPy.

~~~sh
python3 -B Quotas/exact.py
python3 -B Quotas/test_policy.py
python3 -B Quotas/independent.py Quotas/geometry_lp.json
~~~

Quotas/exact.py reconstructs the nine loss vectors and checks 1,174 factor and exact-quota combinations. It examines all 511 non-empty sublists per combination for each of two objectives, preserving the value and preserving the entire maximum-distance curve. The test visits 7,070 ceilings, checks 5,802 perturbations and tests 348 individual deletions at full-support policies. The 30 extra rational slopes test a limiting family of examples.

Quotas/independent.py uses a separate linear formulation with all 16 columns. It reconstructs the objective from radii. Across 18 combinations it solves 9,198 sublist programmes, 18 reference programmes, 7,406 event-deficit programmes for total variation at 165 ceilings and two lower-quota diagnostics. In all 16,624 solves it checks primal and dual feasibility and the gap with absolute tolerance 1e-9. These finite checks complement the arguments for arbitrary completions in Sections 6.3 and S7.

## Assess or repair a lottery

Use the following commands at the root of the extracted archive. Each reports exact JSON on standard output and leaves the input intact. All examples use the second profile in Section 6, transfer factor 3 and ratio cap 1.84.

~~~sh
python3 -B Quotas/policy.py Quotas/examples/600.json
python3 -B Quotas/policy.py Quotas/examples/600_centre.json
python3 -B Quotas/policy.py Quotas/examples/1800_before.json
python3 -B Quotas/policy.py Quotas/examples/1800_after.json
~~~

The input is one UTF-8 JSON object with exactly these five fields.

~~~json
{
  "a": "3",
  "quota": "1/3",
  "ratio_cap": "1.84",
  "total": 600,
  "tickets": {"12": 200, "13": 33, "14": 33, "15": 33, "23": 96, "24": 96, "25": 96, "34": 13}
}
~~~

- a exceeds one. quota is the exact probability m of purchase 12 in [0,1]. ratio_cap is a ceiling on the worst expected ratio, at least one. Use integers or quote decimal and fractional inputs as shown. Floating-point JSON numbers, exponents, decimal commas and zero denominators are rejected.
- total is a positive integer N. Each ticket denotes one possible result of a single uniform draw. Counts are non-negative integers summing to N, with exactly Nm tickets for 12. Thus the chosen denominator must represent m.
- The allowed purchase labels are -, 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35 and 45. A dash denotes no purchase. Omitted labels receive zero. Repeated keys and unknown labels are rejected.
- Invalid input returns exit code 2. A valid input returns 0 even if a policy violates the ceiling. Test the boolean submitted.passes to decide compliance. Rational output values are strings and counts are integers.

### Interpret the output

- optimum gives the nominal optimum for this exact quota, independent of the chosen cap. Its two minimum list lengths concern the optimum and the complete total variation (TV) curve respectively. The underlying purchase simplex is continuous.
- submitted lists the nine losses, all maximising rows, the worst expected ratio and the TV distance to the nominal optimum. The labels A3, B3 and C3 stand for A, B and C with j=3 in (18a), corresponding to the stored graphs 23, 13* and 13. The same convention applies to j=4,5.
- continuous gives the largest feasible quota across all policies, feasibility of the specified quota, probability floors and TV quantities. The guaranteed radius at the nominal optimum protects against every admissible perturbation within it. The maximum TV is the largest distance achieved by at least one feasible policy. The robust centre maximises the guaranteed radius. Its perturbations keep purchase 12 fixed. If the whole slice is safe, the effective radius is capped at 1−m and no centre is singled out. Infeasible slices have null distance and design fields. The lower-quota diameter is a separate comparison for probability at least m.
- grid rounds each floor upward after multiplying by N. A negative spare count shows by how many tickets the required allocations exceed the budget. The maximum safe number of changes uses the spare count divided by the number of positive requirements, rounded down. The displayed design adds this many tickets to each positive requirement and places the remainder on 34. If all requirements vanish, every allocation is safe with effective budget N−Nm and no centre is singled out. A change reassigns one ticket while maintaining the quota. Only net count changes matter.
- If the grid is feasible, the minimum number of reassignments equals the sum of target deficits. Each reassignment can remove at most one unit of deficit. The reported moves attain that bound by drawing from counts above their minima, keeping purchase 12 fixed. A non-compliant submitted design has no safe budget. An infeasible grid has no repair at that N.

### Reference cases

All files below are in Quotas/examples. The quota is 1/3 except for the two 1,800-ticket inputs, where it is 47/150.

| File | Expected result |
|---|---|
| 120_grid.json | A continuous policy exists, but the rounded requirements need 121 tickets. |
| 600.json | TV reaches 13/600. The policy meets the cap with zero guaranteed changes. |
| 600_centre.json | The grid design protects two changes. Moving three tickets from 23 to 34 breaches the cap. |
| 1800_before.json | C3, C4 and C5 give a ratio of 3313/1800. The minimum repair moves three tickets. |
| 1800_after.json | The repaired lottery meets the cap and reaches TV 1/25. |
| 3600.json | The continuous robust centre has ratio 7439/4050 and safe radius 13/3600. |
| 30600_at_cap.json | Moving 104 tickets from 23 to 34 at the nominal optimum reaches the cap. |
| 30600_breach.json | Moving 105 instead breaches it by 1/30600 on the ratio scale. |
| 30600_targeted.json | The 600-ticket witness scaled by 51 allows a targeted move of 663 tickets. |
| 61200_nominal.json | The nominal optimum protects 208 ticket changes. |
| 61200_centre.json | Reassigning 39 tickets raises the guaranteed number to 221. |

Quotas/test_policy.py checks all examples, invalid inputs, boundary cases and the expected losses of every pure purchase against all 13 sets of stored radii. A separate small-grid test classifies all 19,698 pooled count vectors at three parameter choices using radius ratios. It computes distances to compliant and non-compliant allocations by breadth-first search, then compares deterministic samples and extremal points against the calculator. Pooling is exact here because the nine purchases outside the six cross-pairs and 12 have identical loss columns.

## Protection and unavailable purchases

For Sections 6.6 and S7.5 the following independent checks use the 16 pure purchases. Only the first command needs no packages beyond the Python standard library.

~~~sh
python3 -B Quotas/availability.py
python3 -B Quotas/availability.py --lp
python3 -B Quotas/safety_lp.py Quotas/geometry_lp.json
~~~

Quotas/availability.py keeps each model's full benchmark when restricting the support of the lottery. It counts every subset of 16 purchases, including the empty set and sets incompatible with the quota. It checks equality of nine interchangeable columns before pooling them. With 13 factors and four quotas (0, 1/3, 2/3 and 1) the 3,407,872 labelled cases reduce to 13,312 cases for exact evaluation. At factor three the optional numerical run solves all 636 feasible pooled programmes using HiGHS and checks primal and dual feasibility, the gap and the predicted value within 1e-9.

Quotas/safety_lp.py runs 92 nominal programmes, 261 centre programmes and 1,836 adverse row maximisations over total variation balls. It also checks the 186 ceilings at which every lottery with the specified quota is safe. The numerical tolerance is 1e-9. A distinct family of models is fixed for each factor. Restricting the menu does not change the benchmark, the information available to the buyer or the time at which nature chooses the model.

The calculation of changes is in net ticket counts before the draw. A transfer changes the label of one ticket. A code of 34 means the two sensors numbered 3 and 4. A list of N tickets encodes one distribution and does not commit the laboratory to conduct N trials. Neither the continuous nor the integer margin allows changing the quota.

## Restoration prices and the seven-probe examples

In Section 5.6 a repair allows one pair of existing probes to be read jointly. Its non-negative cost is paid once if needed, independently of other pairs and of the sampling probability. Store prices in a Python dictionary indexed by increasing pairs, using consecutive labels starting at 1 for the strong group, followed by the weak group and finally the opposite group. An omitted or zero price means available at no cost. All pairs can be restored. Inputs are exact integers or Fraction objects. The ceiling w is the normalised loss, equal to (ratio ceiling minus one) divided by (a minus one). The algorithms require 0 ≤ w < 1/2, a > 1 and 1/2 ≤ s < 1.

~~~python
from fractions import Fraction as F
from repair import cheapest
from repair_quota import fixed
prices = {(1,5):4, (2,5):9, (3,5):3, (1,4):6, (2,4):10, (3,4):8}
args = 3, 1, 3, 5, F(4,5), F(91,200), prices
print(cheapest(*args))
print(fixed(*args, F(1,2)))
~~~

Run the snippet at the archive root with Python -B. Each call returns the minimum bill and a feasible lottery or None for infeasibility. The prices are synthetic. At ratio 141/50 the unrestricted minimum is 19 for pairs 14, 24 and 35. An exact quota of 1/2 raises it to 27. An exact quota of zero is infeasible.

~~~sh
python3 -B repair.py --check
python3 -B repair_quota.py
python3 -B Checks/repair_mip.py
~~~

The first test enumerates initial menus and computes the cheapest feasible supersets with exact arithmetic, covering 47,616 cases. The second compares the quota algorithm with independent breakpoint calculations in 1,560 cases. The third solves 864 mixed-integer programmes using the original witness radii, with binary activation variables for priced pairs. It compares minimum cost and infeasibility, including 504 infeasible problems. The algorithms assume independent additive charges. Bundles, unrepairable pairs and restrictions on the informed benchmark are outside this calculation.

## Assumptions of the general bound

~~~sh
python3 -B Checks/refinements.py
python3 -B Checks/calibrate.py
python3 -B Checks/weak_transfer.py
python3 -B Checks/hidden_pairs.py --lp
~~~

The first verifies the shorter identities in G2 and G3. The older checks in identities.py include independent algebraic bounds. The second checks the symmetric profile with changed calibration limits and the extra generators in S5. The third solves 4,557 programmes for the single-scale certificate and purchased thresholds on augmented symmetric graphs. The final script checks two hidden regimes in S4 with 189 models, also solving 10,080 programmes with the optional flag. These last two tests require NumPy and SciPy for numerical solutions. They leave the source files untouched. The proof over continuous models is in Online Resource 1.



## Exact price curves and calibration reports

Run these commands from the archive root.

~~~sh
python3 -B repair_exact.py --compare
python3 -B repair_curve.py
python3 -B Checks/reports.py
python3 -B Checks/partial_calibration.py
python3 -B Calibration/panels.py
python3 -B Calibration/independent.py
~~~

The procedure repair_exact.fixed accepts the same arguments as repair_quota.fixed. It returns an attaining lottery with its minimum price or None. It is the sorted procedure of Section D10. The dynamic programme in repair_quota.py remains as a separate check. For a fixed ceiling the following example returns the price function and a list of the open intervals and singleton breakpoints in its representation. The price None denotes infeasibility.

~~~python
from fractions import Fraction as F
from repair_curve import curve
fees = {(1,4):3, (2,4):2, (1,3):1, (2,3):4}
quote, cells = curve(2, 1, 2, 3, F(2,3), F(5,12), fees)
assert [quote(m) for m in (0,F(1,6),F(1,3),F(1,2),F(2,3),1)] == [5,6,3,7,5,None]
~~~

The report check tests exact bounds with heterogeneous bases, visible and ambiguous reports, rank orders and compatible target games. The partial calibration check tests the three sharp caps by reducing the target constraint to a scalar difference. The two scripts in Calibration test all assay pairs and panel sizes. See Calibration/README.md for the source, terms of reuse, definitions and assumptions. All seven additional exact checks including pair_certificate.py use standard Python.

## Pair calibration and independent checks

Run `python3 -B Checks/pair_certificate.py` from the replication directory. This uses only the Python standard library. The nine rectangular-error examples compare two exact methods. A further 812 square corners check the separation example on five probe counts. For each of two right-hand sides, the programme enumerates 40,920 four-column subsets of the projected delayed model. The number of feasible nonsingular bases is 6,679 for zero on the target pair at signal one and 5,255 for the projected reading (−2,−1) at signal one. Respectively 437 and 4,301 bases attain the required minimum identically throughout the parameter region. These are counts of bases, including degeneracies.

To check one pair use the following interface. Each centre describes one positive reading vector minus one negative reading vector, divided by two, on the selected pair. Give the coordinatewise half-widths of the error boxes on these differences. Vertices, centres and half-widths use the same units. Coordinates may be integers, exact fractions or decimal strings. The example uses a square of half-width one and four reference trials at the ends of the coordinate axes. All data are synthetic.

~~~python
from Checks.pair_certificate import certify
vertices = [(-1,-1), (-1,1), (1,-1), (1,1)]
centres = [('2.5',0), ('-2.5',0), (0,'2.5'), (0,'-2.5')]
ok, rows = certify(vertices, centres, [('0.25','0.25')]*4)
assert ok and len(rows)==16
~~~

For each vertex and orthant, a success row gives two trial indices and the weight on the first. On failure the output includes the adverse corners and a separating direction. Increasing both half-widths to 0.251 makes the example fail. The input polygon must contain the projected half-differences at normalised scale one. Each run must be admissible at the specified scale and the two utility signs must be certified independently. These assumptions are outside the programme. A positive result applies to all trial points in the supplied boxes. A negative result refutes guaranteed containment by the trial hull under independent error boxes. It need not rule out a given model.

For the projected check, symmetry in the witnesses reduces a pair of weak opposite signs to one positive state. Its signal can be reduced to one at no higher cost by mixing with the origin for the target zero, or with the neutral vertex at scale one for (−2,−1). The latter projected reading already requires scale at least one. Eliminating dominated duplicates leaves 33 columns. Their entries are one, two readings and signal. Scale is an affine cost in $x=a-1$ and $y=D-a$. Every feasible basic cost exceeds or equals its proposed minimum if the difference is non-negative at $(0,0)$ and $(1,1)$ and has non-negative slopes along $(1,0)$ and $(3,1)$. These are the vertices and recession rays of $0\le y\le x$, $3y\le x+2$. The computation uses integer cofactors. This check is confined to the constructed witnesses. The analytic upper bound still addresses all other completions.

## Verifying a supplied score

The additional numerical programme Calibration/score.py tests the operating rule in Section 7. From the archive root run python3 -B Calibration/score.py or use the following interface.

~~~python
from Calibration.score import decide
vertices = [(0, 0), (0, 4), (1, -2)]
print(decide(vertices, 1))
print(decide(vertices, '0.99'))
~~~

The last field of each row must be the difference of the two utilities. The other fields are the purchased readings. The tolerance is in utility units. For signals scaled as in Section 3, use signal w with tolerance 1 instead. Provide integer, rational string or Fraction inputs. The first call returns a score, with the weight on the positive side, a tuple of slopes and an intercept. The second returns two probability vectors giving a strict conflict. A constant decision is returned when possible. The solver is used for proposals only. The rational checks certify the supplied polytope, with a possible inconclusive exception for ill-conditioned inputs. A sample alone is not an outer description of a physical operating range.

## Independent checks

Run python3 -B followed by any of these paths from the archive root.

* Checks/profile_lp.py checks projected conflict thresholds using exact simplex calculations in S4 and S5.
* Checks/quota_projection.py adds and clips rational polygons to test all cells of 1,008 curves in D10. It tests the sharp budget bound for one to 64 strong coordinates.
* Calibration/stress.py, Calibration/cube.py and Calibration/targets.py check the Wine sensitivity calculation, pooled box inclusion and constructed completions in S5.4. The stress calculation keeps the reference scale fixed.
* Calibration/score_oracle.py enumerates bases on 84 hulls. The numerical proposal is now also reconstructed from active equations and rechecked at every vertex. Inconclusive exceptions remain possible. None occurred in the 281 comparisons.

The full run comprises 43 programmes and includes the separate pooled box check.

Alternative.md preserves the optional proof using both short weights alongside Verification/geometry/alternative.json. The proof in the technical supplement uses the direct certificates alone.

## Budget components, quotation and the Wine example

Run the following checks separately or as part of the full run.

* `python3 -B Checks/budget11.py` projects the individual inequalities by exact elimination and enumerates labelled reservation plans. Its auxiliary equality test concerns the experimental grid.
* `python3 -B Checks/negotiation.py` checks the seven-probe price intervals and validates each returned lottery on the tested quotas. Prices and the ceiling are design inputs.
* `python3 -B Calibration/wine11.py` reconstructs the intact-data hull and tests the original target examples, their product extension and the finite game restricted to those examples.
* `python3 -B Calibration/contacts.py` checks the extra sections for the augmented public profile of S5.4. The rows of axes.json give successive one-based supports for negative and positive points on axes 1 to 13. Only the exact weights reconstructed from those supports certify inclusion. Add `--search` to look for new supports with SciPy and verify them exactly. Basis choices can vary by solver. All geometric statements about arbitrary completions use the analytic argument in S5.4.

The two versions have different public profiles. The additional products and sections are imposed. The observations do not specify the transfer factor, the utility thresholds or the loss from withdrawal.

## Citation and source information

The [Zenodo record for version 1.0.0](https://doi.org/10.5281/zenodo.25589091) identifies this distribution. See [CITATION.md](CITATION.md) for the software and Wine references and [CITATION.cff](CITATION.cff) for machine-readable metadata. [RIGHTS.md](RIGHTS.md) explains the licences and the origin of the data. [CHANGELOG.md](CHANGELOG.md) summarises the scope of this version.
