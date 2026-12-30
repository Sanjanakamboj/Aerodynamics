# Wind-tunnel validation of the NACA 0012 and 2412

At 0° on the NACA 2412, Wichita State University (WSU) measured a lift coefficient of approximately **0.17** on the tripped section. At the same angle, thin airfoil theory gave $C_L=0.228$ and the panel solver gave 0.261. Their difference of 0.033 met the [Phase 3](VALIDITY.md) lift limit of 0.05. Both predictions exceeded the digitised value by more than 0.05. The 0.05 limit was chosen for model agreement and is used here only for scale. Refining the mesh from 640 to 1,280 panels changed the panel result by only 0.0000044.

![Lift, lift error and quarter-chord moment at the measured angles](results/validation/forces.png)

## Lift and pitching moment at low incidence

I used the 1,280-panel finite-gap model with the standard four-digit thickness law for both sections. Lift was obtained from circulation, and the quarter-chord moment, positive nose up, was computed from surface pressures excluding the base. I evaluated each model at the published or digitised angles without adjusting incidence or fitting the solver to the data.

I used $|\alpha|\leq 6.5^\circ$ for the low-angle fits to retain the readings near 6° in every run. This cutoff does not locate stall. For each coefficient, $e_i$ is defined as prediction minus measurement. Bias is the mean of $e_i$ and the root mean square error (RMSE) is $\sqrt{\sum_i e_i^2/n}$, with equal weight given to each matched reading. The table below compares the panel results with thin airfoil theory (TAT).

| Section and run | n | Panel lift bias | Panel lift RMSE | Max abs. lift error | Panel moment RMSE | TAT lift RMSE |
|---|---:|---:|---:|---:|---:|---:|
| 0012, Ladson 80 grit | 6 | +0.0187 | 0.0476 | 0.0806 | 0.0057 | 0.0094 |
| 0012, Ladson 120 grit | 7 | +0.0204 | 0.0421 | 0.0769 | 0.0052 | 0.0108 |
| 0012, Ladson 180 grit | 7 | +0.0163 | 0.0426 | 0.0794 | 0.0052 | 0.0076 |
| 2412, NACA TN 404 | 6 | +0.0999 | 0.1134 | 0.1922 | 0.0170 | 0.0638 |
| 2412, WSU grit | 6 | +0.1174 | 0.1353 | 0.2101 | 0.0150 | 0.0776 |

Across all five runs, thin airfoil theory gives the lower lift RMSE. The [least-squares fits](results/validation/lift_fits.csv) below help explain why. Fitting $C_L=a\alpha+b$ with $\alpha$ in radians produces a slope $a$ and a zero-lift angle $-b/a$, reported in degrees. In every run, the panel slope is steeper than the measured slope, while the theoretical slope $2\pi$ per radian lies closer to each measured value. This result applies only to these runs and this angle range.

| Run | Measured slope per rad | Panel slope per rad | Measured zero-lift angle | Panel zero-lift angle |
|---|---:|---:|---:|---:|
| Ladson 120 grit | 6.268 | 6.922 | +0.095° | +0.001° |
| NACA TN 404 | 5.878 | 6.918 | −1.674° | −2.160° |
| WSU grit | 5.838 | 6.916 | −1.615° | −2.159° |

The [force data](results/validation/forces.csv) contain 78 readings. Across the 32 low-angle points, doubling the panel count from 640 to 1,280 changed lift by less than 0.000010. Switching to a sharp edge at 1,280 panels changed lift by at most 0.0028. This changes both the geometry and the boundary condition. Neither check accounts for the observed lift errors. The [error tables](results/validation/force_metrics.csv) keep each run separate and include the remaining angles as well as the full range. The pressure drag residual measures numerical imbalance, and the measured drag is retained for reference only.

## What changes as the flow separates?

In the WSU measurements, the lift coefficient reached a sampled maximum of about **1.41** (14.4°) before falling to **1.26** (16.4°). However, the panel prediction rose from 1.977 (14.4°) to 2.207 (16.4°). WSU's [oil and tuft tests, Table 2](https://ntrs.nasa.gov/api/citations/19950002355/downloads/19950002355.pdf#page=13) located upper-surface separation at the stations below.

![NACA 2412 surface pressures and measured upper-surface separation](results/validation/pressure.png)

| Angle | Separation x/c | Upper $C_p$ RMSE | Lower $C_p$ RMSE | Max abs. upper error |
|---|---:|---:|---:|---:|
| 12.4° | 0.925 | 0.314 | 0.172 | 0.778 |
| 14.4° | 0.80 | 0.449 | 0.210 | 1.081 |
| 16.4° | 0.40 | 1.051 | 0.285 | 2.376 |

At 16.4°, the measured upper pressure coefficient stays between −0.71 and −0.64 from 40% to 80% chord. However, over the same chord range the panel solution rises from −1.40 to −0.35. At each angle, the largest absolute upper error occurs at 5% chord, the first station read. The steady inviscid model misses both the pressure plateau and the loss of lift. Do not use it to predict stall, separation or viscous drag.

To check sensitivity to reading the scan, I shifted all WSU pressure positions by −0.006, 0 or +0.006 chord and all measured pressure coefficients by −0.02, 0 or +0.02. Across the [nine combinations](results/validation/digitisation.csv), the upper RMSE at 16.4° ranged from 0.967 to 1.147, while the largest value at the two lower angles was 0.536. These shifts test digitisation sensitivity only and do not estimate instrument uncertainty.

## Pressure on the NACA 0012

![NACA 0012 upper-surface pressure at three angles](results/validation/gregory.png)

For Gregory and O'Reilly's upper-surface measurements, the pressure RMSE increases with angle, giving **0.064, 0.278 and 0.839** at 0°, 10° and 15° respectively. At 15°, the largest absolute error is 2.423 at $x/c=0.00243$. The station spacing gives the nose considerable weight. In each [pressure comparison](results/validation/pressure.csv), panel values on the same face were linearly interpolated at the experimental station. Six endpoint readings lie outside the midpoint range and remain blank on the model side, so the [scores](results/validation/pressure_metrics.csv) use 67 of 73 readings on the NACA 0012 and all 114 on the NACA 2412.

## Independent calculation with XFOIL 6.99

Inviscid XFOIL returned all 78 points, with a largest difference from panel lift of 0.00681 in the low-angle window. For a separate viscous calculation, I used the reported Reynolds and Mach numbers, forced transition at 5% chord on both surfaces, $N_{\rm crit}=9$ and a limit of 100 iterations. Each target started from a fresh NACA section with default panelling, and the viscous run approached the target from zero in 1° steps up to 12° before requesting the actual angle.

| Run | Common points | Panel lift RMSE | Inviscid XFOIL | Viscous XFOIL |
|---|---:|---:|---:|---:|
| Ladson 120 grit | 12/18 | 0.1124 | 0.1114 | 0.0550 |
| WSU grit | 10/12 | 0.2786 | 0.2728 | 0.1283 |

Within each run, all three [scores](results/validation/paired_xfoil.csv) use the same angles. On these subsets, viscous XFOIL lowers the lift RMSE from 0.1114 to 0.0550 (Ladson 120 grit) and from 0.2728 to 0.1283 (WSU grit) compared with inviscid XFOIL. Viscous XFOIL returned no usable result for the last six Ladson angles (14.30° to 19.25°) or the last two WSU angles (16.4° and 18.4°). These eight cases remain flagged in the [reference file](data/xfoil/reference.csv). The improvement is consistent with viscous effects. The viscous runs also include compressibility and a transition model. The two codes generate and discretise the geometry independently. This comparison cannot isolate their individual contributions or establish post-stall accuracy.

## Measurements and digitisation

- **NACA 0012 loads.** [Ladson, NASA TM 4074, Tables IX, XI and XIII](https://ntrs.nasa.gov/api/citations/19880019495/downloads/19880019495.pdf#page=21) gives the results at Mach 0.15 with trips at 5% chord on both sides. The 120-grit run is at the target Reynolds number of 6.00 million, while the 80- and 180-grit runs are at 5.95 million. I checked the [Turbulence Modeling Resource (TMR) transcription](https://tmbwg.github.io/turbmodels/NACA0012_validation/CLCD_Ladson_expdata.dat) against the printed tables. The [input](data/wind_tunnel/forces.csv) uses printed lift values of 0.8872 at 8.30° (80 grit) and 0.2113 at 2.00° (180 grit) and includes the tabulated moments.
- **NACA 0012 pressure.** I used [Gregory and O'Reilly, British ARC R&M 3726, Fig. 4](https://reports.aerade.cranfield.ac.uk/bitstream/handle/1826.2/3003/arc-rm-3726.pdf?sequence=1#page=22) for the clean section at a Reynolds number of 2.88 million. The [TMR file](https://tmbwg.github.io/turbmodels/NACA0012_validation/CP_Gregory_expdata.dat) is an approximate digitisation of a photocopy. I kept the [digitised file](data/wind_tunnel/CP_Gregory_expdata.dat) as supplied. Its header attributes R&M 3726 to NASA. The original report identifies the British Aeronautical Research Council ([alternative report record](https://www.abbottaerospace.com/downloads/arc-rm-3726-low-speed-aerodynamic-characteristics-of-naca-0012-aerofoil-section-including-the-effects-of-upper-surface-roughness-simulating-hoar-frost/)).
- **NACA 2412 loads and geometry.** Load readings were taken from [Jacobs and Ward, NACA TN 404, Table IX, test 667](https://ntrs.nasa.gov/api/citations/19930081154/downloads/19930081154.pdf#page=17). The 13 readings at a Reynolds number of 3.02 million use the reported infinite-aspect-ratio correction, and Mach number is left blank. [NACA Report 824, p. 100](https://ntrs.nasa.gov/api/citations/19930090976/downloads/19930090976.pdf#page=103) supplies a separate [geometry check](results/validation/geometry.csv), where the largest ordinate difference at 16 interior stations per side was 0.000184 chord. This checks the nominal section only.
- **WSU NACA 2412.** I digitised [Seetharam, Rodgers and Wentz, NASA CR-197497, Figs. 6a and 6c](https://ntrs.nasa.gov/api/citations/19950002355/downloads/19950002355.pdf#page=25) and [Figs. 7b–d](https://ntrs.nasa.gov/api/citations/19950002355/downloads/19950002355.pdf#page=28) at a Reynolds number of 2.2 million and Mach 0.13, with 80-grit trips at 5% chord on both sides. I used the WSU grit circles only. The values read from these figures are approximate, and extra digits in the fitted quantities and errors allow the calculation to be checked.

<details>
<summary>Check the WSU readings against the scans</summary>

Render the full PDF pages in greyscale at 260 dpi with `pdftoppm`. Pixel coordinates $(u,v)$ start at the upper left. The [force record](data/wind_tunnel/wsu_force.csv) keeps both sets of marker centres. For Fig. 6a, use $\alpha=(u-937)/52.17$ degrees and $C_L=(2018.5-v)/1044$. For Fig. 6c, use $C_L=(u-1863)/522$ and $C_{m,c/4}=(1031-v)/2090$. Pair moments by nearest lift on the same rising or falling branch, where paired lift differs by less than 0.014. Round the angle, lift and moment to 0.1°, 0.01 and 0.001 respectively.

The [pressure record](data/wind_tunnel/wsu_pressure.csv) covers 19 stations per side from 0.05 to 0.90 chord. Because I omitted the crowded ends, these readings cannot establish peak suction or a complete pressure integral. The zero-pressure lines run from (796, 1798) to (1838, 1801.5) in Fig. 7b, from (800, 2063) to (1844, 2066) in Fig. 7c and from (627, 2138) to (1672, 2136) in Fig. 7d. For endpoints $(u_0,v_0)$ and $(u_1,v_1)$, use $s=(u-u_0)/(u_1-u_0)$ and $C_p=[v-v_0-s(v_1-v_0)]/209.4$, and round pressure to 0.01. The largest difference between $s$ and the nominal station was 0.00575 chord or less.

</details>

## Reproduce the comparison

After [installation](README.md#reproduce-the-results), run these commands from the study directory. The comparison uses the saved measurements and XFOIL results offline.

```sh
python -m pytest -q
python -m examples.validation
```

To replace the numerical reference, install XFOIL 6.99 on the command path and run `python -m examples.xfoil_reference` before rebuilding. The [script](examples/xfoil_reference.py) saves only the requested angles, and solver convergence can vary by build.
