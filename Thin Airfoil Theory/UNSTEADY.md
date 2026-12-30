# How the timing of plunge changes the work done by the air

I prescribed a pitch amplitude of 2° about 35% chord and a plunge amplitude of 3% chord on a flat plate at a fixed reduced frequency of $k=0.20$, changing only the relative phase between cases. The air did **+21.4 J/m** of work per cycle when plunge led pitch by 90°. When plunge lagged pitch by 90°, the air removed **49.8 J/m** per cycle.

To express work per metre of span, I used the illustrative chord $c=1.5$ m and dynamic pressure $q=1{,}000$ Pa from the [steady load study](LOADS.md). With downward plunge $h$ in chord lengths, lift positive upwards and pitch and moment positive nose-up, the work done by the fluid is

$$
\frac{W'}{qc^2}=\oint(C_m\,d\alpha-C_L\,dh).
$$

| Plunge relative to pitch | Pitch contribution | Plunge contribution | Total work divided by $qc^2$ |
|---|---:|---:|---:|
| Leads by 90° | −0.000857 | +0.010370 | +0.009513 |
| Lags by 90° | −0.001418 | −0.020713 | −0.022131 |

In both cases, the moment removed energy. When plunge led pitch, the lift did enough positive work to offset this loss. The [phase sweep](results/unsteady/phase_work.csv) uses 15° increments, and I combined the complex loads before calculating work.

![Work per cycle against reduced frequency and relative phase](results/unsteady/work.png)

With the relative phase fixed at a 90° lead, I solved for [zero net work](results/unsteady/work_reversal.csv) between $k=0.50$ and $0.75$. The reduced frequency at reversal is **0.54686** (discrete wake) and **0.54701** (Theodorsen theory). The motion is prescribed. A flutter calculation would also require structural inertia, stiffness and damping and a solution for the coupled motion.

## Lift and moment through a cycle

I used $k=\omega c/(2U)$, where $U$ is the freestream speed and $\omega$ is the angular frequency. With $\tau=Ut/c$, the pitch in radians and the plunge are the real parts of $(A,H)e^{2ik\tau}$. Positive phase means a lead relative to pitch, or to plunge for pure plunge.

![Frequency response for pure pitch and pure plunge](results/unsteady/response.png)

In pure pitch, the lift amplitude falls from 0.2010 ($k=0.05$) to 0.1530 ($k=0.35$) and rises again to 0.2096 ($k=1$). Across this range, the lift phase shifts from a 4.33° lag to a 60.55° lead. At $k=0.5$, the plate passes through zero incidence twice, with $C_L=+0.07433$ (nose rising) and $-0.07433$ (nose falling). For pure pitch, integrating the moment coefficient around the loop against angle in radians gives the dimensionless work per cycle.

![Lift and moment during both halves of the pitch cycle](results/unsteady/hysteresis.png)

## What the wake carries

I used a separate [unsteady solver](airfoil_panel/unsteady.py) for small disturbances in two-dimensional inviscid, incompressible flow. I placed the control points between successive bound vortices, with the last point aft of the last vortex. To enforce no penetration, I set the downwash divided by $U$ equal to $\alpha+\dot h+(x-p)\dot\alpha$, where $x$ and the pivot $p$ are fractions of chord and dots denote derivatives with respect to $\tau$.

To conserve circulation at each step under Kelvin’s theorem, a change in clockwise bound circulation $G=\Gamma/(Uc)$ releases $G_{n-1}-G_n$ into a uniform vortex sheet segment. The wake convects at $U$ along the mean chord line. During start-up, I retained all previous segments. For periodic motion, I grouped segments one period apart and summed their influence using log-gamma differences. This avoids choosing a wake cut-off distance.

![One period of pitch and plunge, with wake strength, bound circulation and lift](results/unsteady/wake.gif)

The animation uses $k=0.5$ and a 90° plunge lead. Colour shows the signed [sheet strength](results/unsteady/wake.csv), and the plate motion is enlarged vertically. The model excludes wake roll-up, finite thickness, separation and dynamic stall.

For each bound strength $g_j$ at $u_j$, linearised Bernoulli gives a concentrated load and a pressure step extending aft of the vortex. The integrated coefficients are

$$
C_L=2\sum_j[g_j+(1-u_j)\dot g_j],
$$

$$
C_m=2\sum_j(p-u_j)g_j-\sum_j[(1-p)^2-(u_j-p)^2]\dot g_j.
$$

The [32 strips per case](results/unsteady/strips.csv) store the mean pressure jump, lower minus upper, and the integrated lift and moment for each strip.

## Checks against Theodorsen theory

I compared the periodic solution against [Theodorsen, NACA Report 496](https://ntrs.nasa.gov/citations/19930090935). Only the analytical reference uses the Theodorsen function, and the [response table](results/unsteady/response.csv) separates its circulatory and non-circulatory terms, including added mass. For example, the non-circulatory lift in pure plunge is $-2\pi k^2 H$. At $k=0.5$ it contributes $-0.04712$ to the real part of the lift coefficient for the 3% plunge. The circulatory contribution to that component is $+0.02841$.

I ran pure pitch, pure plunge and the two combined motions at seven reduced frequencies from 0.05 to 1 using 512 bound vortices and 1,024 steps per period. Across these 28 cases, I calculated the relative error as the magnitude of the complex difference divided by the reference magnitude.

| Largest error | Lift coefficient | Moment coefficient |
|---|---:|---:|
| Absolute complex difference | 0.000362 | 0.000129 |
| Relative complex difference | 0.1304% | 0.7226% |
| Absolute phase difference | 0.0405° | 0.3339° |

I [refined the chord and wake independently](results/unsteady/refinement.csv) at $k=0.5$ and $k=1$. At $k=1$ with 1,024 steps, increasing the bound vortex count reduced the largest absolute lift error from 0.00287 (64 vortices) to 0.000362 (512 vortices). With 512 vortices, doubling the step count reduced the error from 0.000374 (512 steps) to 0.000362 (1,024 steps).

In a separate [start from rest](results/unsteady/startup.csv) at $k=0.5$, I increased the pitch amplitude with a half-cosine ramp over two cycles using 128 vortices and 512 steps per cycle. The largest absolute sum of bound and shed circulation was $4.02\times10^{-16}$ in units of $Uc$. On the same grid, the [tenth-cycle harmonics](results/unsteady/startup_cycles.csv) differed from the periodic solution by 0.00165% (lift) and 0.00208% (moment). These are numerical checks. The [wind-tunnel comparisons](VALIDATION.md) cover steady cases.

## Reproduce the study

Follow the [installation instructions](README.md#reproduce-the-results), then run the commands below from the Thin Airfoil Theory directory.

~~~sh
python -m pytest -q
python -m examples.unsteady
~~~

The [study script](examples/unsteady.py) regenerates the tables, figures and animation. The [cycle data](results/unsteady/cycles.csv) contain 128 samples per period, and each shed increment refers to one solver step.
