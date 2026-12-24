# Two-assay calibration screen

**Buying two probes under unknown dependence**  
Andrei Toma and Antonio Clim

## Material and attribution

Aeberhard, S., & Forina, M. (1992). *Wine* [Data set]. UCI Machine Learning Repository. https://doi.org/10.24432/C5PC7J

The file wine.data reproduces the numeric and class fields of all 178 observations in their original order with LF line endings and a final newline. The 13 measurements concern wines from three cultivars grown in the same region in Italy. The data are supplied under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The source is not an endorsement of this analysis. The four stress tests and derived tables are new calculations. No observation is imputed or relabelled in the supplied data.

* [Dataset and licence](https://archive.ics.uci.edu/dataset/109/wine)
* [Raw values](https://archive.ics.uci.edu/ml/machine-learning-databases/wine/wine.data)
* [Original definitions](https://archive.ics.uci.edu/ml/machine-learning-databases/wine/wine.names)

After the class label the one-based indices are 1 alcohol, 2 malic acid, 3 ash, 4 alkalinity of ash, 5 magnesium, 6 total phenols, 7 flavanoids, 8 nonflavanoid phenols, 9 proanthocyanins, 10 colour intensity, 11 hue, 12 OD280/OD315 of diluted wines and 13 proline. The decimal 9.899999 in row 172 is retained. The SHA-256 digest on LF-normalised data with a final newline is 6be6b1203f3d51df0b553a70e57b8a723cd405683958204f96d23d7cd6aea659.

## Reproduction

From this directory run the following separately in Python 3.11 or later with assertions on. Both checks use only the standard library and read the supplied data.

~~~sh
python3 -B panels.py
python3 -B independent.py
~~~

To regenerate the three derived tables, run the first script with --write in a working copy. It replaces only those CSVs. The independent script uses the original observations and the reported coefficients and panel counts. It constructs difference polygons with gift wrapping, explicitly removes each distinct exposed singleton when testing loss of a record and checks the panel optima at factor ten by enumerating vertex covers of the complement. It does not import the first script.

## Meaning

Each task checks one declared class against the other two. Class labels assign weak opposite utility signs by design. The assumption that such reference states are feasible at the nominated stress scale is external to these observations. The nominal domain is contracted about the centre by 1/a, using the full recorded hull enlarged by the declared measurement box before contraction. No distribution or accuracy estimate is fitted. The word “all” requires one panel to pass each of three separate binary tasks. It does not represent a three-action theorem.

All printed coordinates are treated as exact decimals. A factor of ten and error half-widths of 1% of the full observed range in each channel are illustrative inputs. The mode nominal uses the listed observations. The mode box allows independent errors and inflates the outer envelope. The mode omit allows the loss of any one signed record, with the original envelope frozen. The mode both combines these changes. Dropping a record does not change the ranges, the envelope or the original assignment of tasks.

* pairs.csv records the limiting coefficient separately for each pair, class and mode. Positive coefficients give the reciprocal of the minimum scale factor in this screen. A non-positive value rules out any finite positive factor for this certificate. The row number is one-based, or zero without deletion. The signed span and width use coordinates multiplied by one million. The coefficient is (100 times signed_span minus error_times_100) divided by (100 times width plus error_times_100). Integer normals and the deleted record, if any, witness the upper bound.
* panels.csv reports the maximum of the minimum pair coefficient over all panels of the given cardinality, the number of maximisers, the lexicographically first one and how many panels of that size pass at ten.
* summary.csv gives the full-panel coefficient and a limiting pair, minimum finite factor if any, number of passing edges, greatest passing panel size, number of greatest panels and the first such panel in lexicographic order. A panel must pass for every pair it contains.

The separation coefficients in panels.py were obtained by linear feasibility on min–max coordinates, using positive and negative margins of one, multiplying by 100 and rounding to integers. Their exact verification is independent of the solver. These in-sample hyperplanes prove that the two full signed hulls are disjoint for each task. They are not a prediction model for new samples.

A passing screen bounds the two-dimensional differences using the specified evidence. A failed screen need not refute actual transfer. A new operating range, a change in the utility threshold or selection of a different catalogue calls for a new check. Assay costs, future operating limits and field performance are not observations in these files.

Use stress.py to verify all 936 coefficients by upper envelopes and to vary the nominal width at fixed stress scale ten. The width multiplier changes the required operating range. It is separate from perturbing measured records. Run cube.py before targets.py for the construction in S5.4. The normalised box follows by checking a rational right inverse. The target and miss radii are designed to demonstrate non-identification. They are not measured quantities. Run score_oracle.py for the independent exact small-hull test of the operating rule.
