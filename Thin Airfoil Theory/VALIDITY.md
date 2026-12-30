# Where thin airfoil theory agrees with the panel solver

At 5° incidence on NACA 2412, the predicted lift coefficient was $C_L=0.77611$ (thin airfoil theory) and 0.86169 (sharp-edge panel solution). The difference of **0.08558** exceeded the selected 0.05 limit. Refining the mesh from 640 to 1,280 panels changed the panel lift coefficient by only 0.0000072.

For the same section, both lift and quarter-chord moment met the selected limits (0.05 in $C_L$ and 0.01 in $C_{m,c/4}$) at every sampled angle from **−7° to +1°** with either trailing edge. These results compare two steady, two-dimensional inviscid models. Neither model establishes where real flow separates or stalls.

![Load agreement versus thickness and incidence](results/validity/agreement.png)

## How thin is thin enough at 5°?

At 5° with sharp trailing edges, all 43 mean lines met both limits at 2% and 4% thickness. The count fell to 25 at 6% thickness and eight at 8%. At 10%, only the symmetric section met both limits. None met both limits at 12% thickness or above. These counts apply only to the sampled thicknesses, with no interpolation between them.

| NACA family | Thickest passing sample at 5° | Sampled angles meeting both limits at 12% thickness |
|---|---:|---:|
| 00xx | 10% | −4° to +4° |
| 24xx | 6% | −7° to +1° |
| 44xx | 4% | −8° to −2° |

NACA 4412 still met both limits at −8°, the lowest angle tested. With thickness fixed at 4% and camber fixed at 6%, shifting maximum camber from 20% to 70% chord increased the count of passing angles from 15 to 24. However, at 80% chord the count fell to 18.

![Number of sampled angles within both limits](results/validity/camber.png)

## Geometry and mesh refinement

The [sweep](examples/validity.py) used NACA four-digit mean lines with 0–6% camber in 1% steps and maximum camber at 20–80% chord in 10% steps, with the symmetric line included once. The nominal chord was held fixed, and nominal thickness was varied from 2% to 24% in 2% steps to give 516 sections. Each section was then solved from −8° to +15° in 1° steps with 40, 80, 160, 320, 640 and 1,280 cosine-spaced panels. Closed, sharp sections were used for the primary comparison to avoid a transmitting base sheet.

Repeating the sweep with the [finite-gap model](TRAILING_EDGE.md) changed the classification in 289 of 12,384 matched cases. The edge treatment changes the geometry as well as the boundary condition. At 5° incidence on NACA 2412, the absolute moment difference was 0.00958 (sharp edge) and 0.01016 (finite gap). The lift difference exceeded 0.05 in both cases.

## Read the maps

The study uses absolute coefficient differences, including near zero lift, with engineering limits selected for this comparison. For each load, $e$ is the absolute difference between thin airfoil theory and the 1,280-panel value, and $s$ is the absolute change from 640 to 1,280 panels. The quantity $s$ measures sensitivity to the last refinement and does not bound the remaining error. Each case is assigned the first matching class below.

1. **Unresolved** if either $s$ exceeds 20% of its limit, or if $\max(|C_{D,p}|, |C_{L,p}-C_{L,\Gamma}|)>0.01$ on the final mesh. The subscript $p$ denotes pressure integration and $\Gamma$ denotes circulation. The pressure drag coefficient measures numerical imbalance.
2. **Outside** if $e-s$ exceeds 0.05 for lift or 0.01 for quarter-chord moment.
3. **Within** if $e+s$ meets both limits, including equality.
4. **Borderline** otherwise.

Across the 12,384 sharp-edge cases, 4,690 (37.87%) were within, 7,662 were outside, 27 were borderline and five were unresolved. [Halving both limits](results/validity/tolerances.csv) reduced the share within to 20.46%, and doubling both limits raised it to 60.14%. These percentages describe the sampled grid.

The maps use 1,280 panels throughout. A separate [2,560-panel check](results/validity/refinement.csv) repeated the same rules using the change from 1,280 to 2,560 panels. Of the 32 flagged sharp-edge cases, 12 were within, five were outside and 15 remained borderline. All five original unresolved cases cleared the force checks. The file also includes 36 finite-gap checks.

## Six comparisons

The [absolute differences](results/validity/metrics.csv) below cover the sharp-edge grid, including flagged cases. Only the first two quantities determine the load limits. Positions are fractions of the nominal chord measured from the leading edge.

| Quantity | Samples | Median | 95th percentile |
|---|---:|---:|---:|
| Lift coefficient | 12,384 | 0.06942 | 0.30879 |
| Quarter-chord moment coefficient | 12,384 | 0.00867 | 0.04356 |
| Lift slope at zero lift, per radian | 516 | 0.72229 | 1.29495 |
| Zero-lift angle | 516 | 0.07369° | 0.35061° |
| Local aerodynamic centre, x/c | 12,384 | 0.01428 | 0.03016 |
| Centre of pressure, x/c | 11,508 | 0.00880 | 0.07307 |

For circulation lift $C_L=A\cos\alpha+B\sin\alpha$, the zero-lift angle is $\operatorname{atan2}(-A,B)$ and the slope at zero lift is $\sqrt{A^2+B^2}$ per radian. At 1,280 panels, the [mesh table](results/validity/meshes.csv) flags 36 sharp-edge roots outside the angle sweep. For sharp NACA 2412, the lift slope at zero lift was 6.92411 per radian (panel solver) and $2\pi$ per radian (thin airfoil theory), and the zero-lift angles differed by only 0.07162°. This slope difference helps explain why the lift predictions separate at positive incidence.

With nose-up moment $Q=C_{m,c/4}$, the chord-normal pressure force coefficient is $C_N=C_{L,p}\cos\alpha+C_{D,p}\sin\alpha$. Translating the moment along the chord gives

$$
x_{cp}/c=0.25-Q/C_N,\qquad x_{ac}/c=0.25-Q'/C_N'.
$$

Primes denote derivatives with respect to incidence in radians. The local aerodynamic centre is the chord position where the moment derivative vanishes at that incidence. The [implementation](airfoil_panel/validity.py) evaluates the pressure derivatives from 0°, 45° and 90° basis solutions, where the last two are algebraic probes. The local aerodynamic centre is omitted if the magnitude of the normal-force derivative is below $10^{-6}$ per radian. [Classical thin airfoil theory](https://eaglepubs.erau.edu/introductiontoaerospaceflightvehicles/chapter/classic-airfoil-theory/) uses $C_N\approx C_L$ and $x_{ac}/c=0.25$. Both centre-of-pressure values are left blank if either normal-force coefficient magnitude is below 0.10. Intersections outside the chord are kept.

## Reproduce

After [installation](README.md#reproduce-the-results), run both commands from the study directory.

~~~sh
python3 -m pytest -q
python3 -m examples.validity
~~~

Filter [individual cases](results/validity/cases.csv) by section, edge and angle. The [coverage table](results/validity/coverage.csv) counts the 43 mean lines at each thickness and angle for each edge, and the [analytical benchmarks](VERIFICATION.md) check the solver independently. Agreement in integrated loads does not guarantee accurate local pressure.
