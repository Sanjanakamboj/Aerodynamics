# Equal lift, different torsion

At **900 N/m of lift**, the panel solver predicted a nose-up torque of **+51.9 N·m/m** for the NACA 0012 about an elastic axis at 30% chord. At the same lift and axis, the predicted torques were **−66.5 N·m/m** (NACA 2412) and **−183.8 N·m/m** (NACA 4412). Increasing camber shifted the load aft. The centre of pressure passed behind the axis and the torque reversed direction.

![Normal load distribution and torque at equal lift](results/loads/loads.png)

I used an illustrative chord $c=1.5$ m and dynamic pressure $q=1{,}000$ Pa, so $C_L=0.60$ gives $L'=qcC_L=900$ N/m. Primes indicate loads per metre of span. These are aerodynamic loads on a two-dimensional section. The calculation does not predict the twist, stress or strength of a wing.

## Where the load acts

I held thickness at 12% chord, with maximum camber at 40% chord on the two cambered sections. Each section used 1,280 panels and a sharp trailing edge to form a closed surface. I adjusted incidence until the pressure integral gave the target lift for each section. I used the same pressures for the moments and kept circulation lift as an independent check.

| Section | Incidence | Centre of pressure | Normal force ahead of 25% chord | Front spar load (N/m) | Rear spar load (N/m) |
|---|---:|---:|---:|---:|---:|
| NACA 0012 | 4.979° | 26.14% | 59.7% | 774.3 | 122.4 |
| NACA 2412 | 2.826° | 34.93% | 43.3% | 600.7 | 298.2 |
| NACA 4412 | 0.681° | 43.62% | 27.0% | 427.7 | 472.3 |

I represented the pressure loads as two equivalent normal forces at 20% and 65% chord, with the axial force acting along the chord. These forces reproduce the total normal force and moment. The two spar positions are independent of the elastic axis used to report torque. For example, the two NACA 2412 spar loads sum to **898.9 N/m**. Lift acts perpendicular to the freestream, which explains the small difference from 900 N/m. The actual distribution between spars also depends on how the structure transfers load.

## How the torque was calculated

Let $x$ and $y$ denote fractions of the original chord measured aft and upwards from the leading edge. I integrated the gauge pressure over both faces in anticlockwise order, starting at the upper trailing edge. The force coefficients and moment about the leading edge are

$$
dC_x=-C_p\,dy,\qquad dC_y=C_p\,dx,\qquad dC_{m,0}=y\,dC_x-x\,dC_y.
$$

A positive moment raises the nose. For an axis at $(a,b)$, the [load calculation](airfoil_panel/loads.py) gives

$$
C_L=C_y\cos\alpha-C_x\sin\alpha,\qquad
M'_{a,b}=qc^2(C_{m,0}+aC_y-bC_x),\qquad x_{cp}=-C_{m,0}/C_y.
$$

Here $x_{cp}$ is the intercept of the resultant force line with the chord. A force parallel to the chord gives no unique intercept. For loads $F'_f$ and $F'_r$ at the two spars, I solved $F'_f+F'_r=qcC_y$ and $-0.20F'_f-0.65F'_r=qcC_{m,0}$.

For the 12 fine-mesh sharp-edge cases, the [100 strips per case](results/loads/strips.csv) include the small nose offset in the first strip. Each panel has constant midpoint pressure. Where a strip boundary or hinge cut a panel, I divided the panel there and applied each force at the centre of its retained length. The strip forces and moments sum to the whole-section values within $10^{-9}$ N/m and $10^{-9}$ N·m/m respectively.

## How reliable is a low torque prediction?

The [84 cases](results/loads/matched.csv) cover three sections and four lift coefficients (0.20, 0.40, 0.60 and 0.80). Each combination includes thin airfoil theory and both trailing-edge treatments with 320, 640 and 1,280 panels. I used $C_y=C_L$ and $C_x=0$ to first order for thin airfoil theory. The finite-gap model omits base pressure. The pressure drag residual measures numerical imbalance.

I evaluated [ten chord-line axes](results/loads/axes.csv) from 15% to 60% chord. Across these cases, refining from 640 to 1,280 panels changed the torque by 0.242 N·m/m or less. This measures sensitivity to refinement only.

| NACA 2412 at $C_L=0.60$ | Torque at 30% chord (N·m/m) | Torque at 35% chord (N·m/m) |
|---|---:|---:|
| Sharp edge, 1,280 panels | −66.47 | +0.950 |
| Finite gap, 1,280 panels | −67.45 | −0.027 |
| Thin airfoil theory | −52.02 | +15.48 |
| NACA TN 404, inferred | −20.35 | +47.06 |
| Wichita State, approximate | −31.68 | +35.64 |

At 35% chord, the panel result is close to cancellation and changing the trailing-edge treatment reverses the computed sign. The physical sign cannot be established from these two small values. Both tunnel estimates give a positive torque at this axis. Even for the sharp edge alone, the torque at 35% chord shifts from −38.5 N·m/m ($C_L=0.40$) to +40.1 N·m/m ($C_L=0.80$). **A near-zero torque at one lift coefficient is insufficient for choosing the elastic axis.**

I used the [Phase 4 measurements](VALIDATION.md) from [NACA TN 404, Table IX](https://ntrs.nasa.gov/api/citations/19930081154/downloads/19930081154.pdf#page=17), [NASA CR-197497, Fig. 6](https://ntrs.nasa.gov/api/citations/19950002355/downloads/19950002355.pdf#page=25) and [Ladson, NASA TM 4074](https://ntrs.nasa.gov/api/citations/19880019495/downloads/19880019495.pdf#page=21). At 30% chord, the three Ladson runs imply +69.3 to +69.6 N·m/m for the NACA 0012. The [five runs](results/loads/tunnel.csv) support the change in torque direction between the NACA 0012 and 2412 at 30% chord. However, the magnitudes differ considerably.

For each run, I took the measured point or interpolated incidence, quarter-chord moment and available drag between adjacent readings bracketing $C_L=0.60$ within $|\alpha|\le6.5^\circ$. I then evaluated $C_y=C_L\cos\alpha+C_D\sin\alpha$ and $C_m(a)=C_{m,c/4}+(a-0.25)C_y$. Because the digitised Wichita State reading at 4.2° has no paired drag, I used the lift term alone. The runs differ in Reynolds number and test conditions, and these values are estimates rescaled to the illustrative chord and dynamic pressure. These tests provide no direct structural torque or hinge moment measurements for this comparison. The NACA 4412 has no tunnel comparison here.

## Trailing-edge flap loads

![NACA 2412 hinge moments at fixed incidence and fixed lift](results/loads/hinges.png)

The dark portion of each undeformed profile shows the skin included in the hinge load. I compared [three hinge positions and five deflections](results/loads/flaps.csv) at the incidence of the undeflected section (2.826°) and with incidence adjusted to maintain $C_L=0.60$. The highest incidence in the fixed-lift flap cases was 9.52°, outside the Phase 4 fit range. The flap tables omit the centre of pressure when $|C_y|<0.10$ because the intercept becomes sensitive to small force errors. Positive deflection moves the trailing edge down, and a negative hinge moment acts to raise it.

| NACA 2412, hinge at 75% chord | Incidence | $C_L$ | Hinge moment (N·m/m) | Section torque at 30% chord (N·m/m) |
|---|---:|---:|---:|---:|
| Undeflected | 2.826° | 0.600 | −11.16 | −66.47 |
| 10° down, fixed incidence | 2.826° | 1.334 | −30.55 | −260.37 |
| 10° down, fixed lift | −3.322° | 0.600 | −24.05 | −324.71 |

Restoring the original lift reduced the magnitude of the hinge moment. However, the magnitude of the torque on the whole section increased. The two moments act on different parts of the airfoil and about different axes.

The hinge lies on the NACA mean line at $x=h$. I rotated the aft portion rigidly about the hinge and blended the rotation over the preceding 5% chord with $3u^2-2u^3$, where $u$ increases from 0 to 1 across the blend. For the solver, I divided the complex coordinates by the deflected trailing-edge vector $t$ from the leading edge and used incidence $\alpha-\arg(t)$. I then integrated pressure on the deflected geometry in the original frame, selecting the flap by its undeformed coordinates. Only the exterior skin aft of the hinge contributes, and the internal cut has zero gauge pressure. The [flap chord convention](https://ntrs.nasa.gov/api/citations/19930092895/downloads/19930092895.pdf#page=4) gives $C_h=H'/[q c^2(1-h)^2]$.

Across the 30 cases, doubling the panel count from 640 to 1,280 panels changed the hinge moment by less than 0.002 N·m/m. At 10° down and fixed lift with the 75% hinge, changing the [blend width](results/loads/flap_sensitivity.csv) from 3% to 8% chord shifted the hinge moment from −24.22 to −23.76 N·m/m.

I checked the aft pressure integral independently against the exact pressure distribution on the [Joukowski section](VERIFICATION.md) at 5°. At a 75% cut, $C_h$ was −0.040584 (reference) and −0.040304 (1,280 panels). The [absolute error in the hinge coefficient](results/loads/joukowski.csv) decreased at every refinement from 80 to 1,280 panels across all three cuts. This checks only the undeflected integration. The sealed geometry is idealised, and separation, leakage, friction and the control linkage are excluded. These predictions cannot establish actuator sizing or stall behaviour.

## Reproduce the results

After [installation](README.md#reproduce-the-results), run these commands from the study directory. The [study](examples/loads.py) uses the saved Phase 4 measurements offline and rebuilds seven CSV files and two figures.

```sh
python -m pytest -q
python -m examples.loads
```
