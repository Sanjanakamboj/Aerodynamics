# Which comes first, flutter or static divergence?

For the baseline section I modelled, a small pitch disturbance stops decaying at **73.88 m/s** and **4.076 Hz**. Static divergence occurs at **103.92 m/s**. Moving the elastic axis aft from 35% to 42% chord raises the oscillatory crossing to 84.75 m/s. The section then loses static stability at **79.71 m/s**. Checking flutter alone would miss that lower limit.

These speeds apply to an illustrative two-dimensional section with assumed mass, spring and damping properties. I used small motions, linear springs and attached, incompressible potential flow. The model excludes finite-span effects, separation, structural nonlinearities and post-flutter amplitudes, so it cannot establish a flight limit for an aircraft.

![First instability across the elastic-axis and stiffness sweep](results/flutter/design.png)

## How the design changes the first instability

I varied one input at a time relative to the baseline. The table shows the Theodorsen results in m/s. Where divergence occurs first, the oscillatory crossing is a mathematical continuation.

| Change from baseline | Oscillatory crossing | Static divergence | First instability |
|---|---:|---:|---|
| Baseline, elastic axis at 35% chord and centre of mass at 40% | 73.88 | 103.92 | Flutter |
| Centre of mass at 35% chord | 99.23 | 103.92 | Flutter |
| Centre of mass at 34% chord | 109.59 | 103.92 | Divergence |
| Elastic axis at 40% chord | 80.79 | 84.85 | Flutter |
| Elastic axis at 42% chord | 84.75 | 79.71 | Divergence |
| Pitch spring stiffness increased by 25% | 84.87 | 116.19 | Flutter |
| Uncoupled damping ratios increased from 0.5% to 2% | 75.06 | 103.92 | Flutter |

When moving the centre of mass, I held the total mass and inertia about the centre of mass fixed and recalculated the inertia about the elastic axis. Placing the centre of mass on the elastic axis eliminates the structural mass coupling. This idealised change represents mass redistribution, whereas adding a balance weight would also change the mass properties.

The [two boundaries meet](results/flutter/transition.csv) at **40.89% chord and 82.45 m/s** when only the elastic axis is varied. When only the centre of mass is varied, the switch occurs at **34.51% chord**. The [one-parameter sweeps](results/flutter/sensitivity.csv) contain 131 rows. Of the 198 axis and stiffness combinations in the [design map](results/flutter/envelope.csv), 145 reached flutter first and 53 reached divergence first.

In the [sweep table](results/flutter/sensitivity.csv), `U_first` gives the lower of `U_flutter` and `U_divergence` in m/s, and the `first` column identifies the instability. The frequency `freq_Hz` and dynamic pressure `pressure_Pa` refer to the oscillatory crossing. At 42% chord, 4.02 Hz and 4,399 Pa apply to 84.75 m/s. Static divergence occurs at zero frequency and 79.71 m/s.

## How I coupled the structure to the wake

In the [unsteady study](UNSTEADY.md), I prescribed the pitch and plunge amplitudes and phase. Here I solved for the amplitude ratio and relative phase. Because the structure dissipates energy, the air must replace that loss each cycle at flutter.

I chose a semichord $b=0.75$ m, air density $\rho=1.225$ kg/m³ and fixed reference frequency $\omega_0=40$ rad/s. The [baseline parameters](results/flutter/section.csv) give a mass per span of 43.30 kg/m and a mass ratio of $\mu=m/(\pi\rho b^2)=20$. Solving $Kq=\Omega^2 Mq$ gives the [dry natural frequencies and modes](results/flutter/dry_modes.csv), with frequencies of 2.537 and 6.529 Hz. The zero-flow aerodynamic calculation also includes added mass.

I defined $q=(h/b,\alpha)^T$, with plunge positive downwards and pitch positive nose-up in radians. Let $p$ and $g$ be the elastic-axis and centre-of-mass locations as fractions of chord from the leading edge. With $x=2(g-p)$ and time measured in units of $1/\omega_0$, the structural matrices are

$$
M=\begin{bmatrix}1&x\\x&0.23+x^2\end{bmatrix},\quad
K=\operatorname{diag}(\sigma^2,0.24\,k_t),\quad
D_{ii}=2\zeta\sqrt{M_{ii}K_{ii}}.
$$

The value 0.23 is the inertia about the centre of mass divided by $mb^2$. The damping matrix is diagonal. I set $\sigma=\omega_h/\omega_0=0.4$, pitch stiffness multiplier $k_t=1$ and both uncoupled damping ratios $\zeta=0.005$. Holding $\omega_0$ fixed keeps speed comparisons consistent when stiffness changes.

With reduced speed $V=U/(b\omega_0)$ and frequency $\Omega=\omega/\omega_0$, the reduced frequency is $k=\Omega/V$. The [coupled solver](airfoil_panel/flutter.py) calls the Phase 6 model twice, for unit plunge and unit pitch, converts $h/b$ to $h/c$ and assembles $Qq=(-C_L,2C_m)^T$ about the elastic axis. I then solved both the real and imaginary parts of

$$
\det\left[K-\Omega^2M+i\Omega D-\frac{V^2}{\pi\mu}Q(k)\right]=0.
$$

In the static limit, the effective pitch stiffness is $K_{22}-(4p-1)V^2/\mu$. Divergence occurs when it reaches zero. For $p>0.25$, $V_D=\sqrt{\mu K_{22}/(4p-1)}$. At or ahead of quarter chord, there is no finite positive static divergence speed in this model.

## Does the oscillation grow?

| [Baseline model](results/flutter/boundaries.csv) | Flutter speed (m/s) | Frequency (Hz) | Plunge lead |
|---|---:|---:|---:|
| Theodorsen | 73.878 | 4.0757 | 32.45° |
| Discrete wake | 73.887 | 4.0747 | 32.49° |
| Jones approximation to Wagner’s function | 73.198 | 4.0693 | 32.11° |

I used [Theodorsen’s harmonic loads](https://ntrs.nasa.gov/citations/19930090935) for the design sweeps. To check the direction of crossing, I used the [complex-frequency extension](https://elib.dlr.de/185473/1/aerospace-09-00127.pdf#page=20) and followed the [oscillatory pole](results/flutter/poles.csv) near flutter. Its growth rate was −1.599 per second (95% of the critical speed) and +1.211 per second (105% of the critical speed).

![Damping, frequency and the real pole in the six-state model](results/flutter/stability.png)

For the [free responses](results/flutter/traces.csv), I coupled the four structural states to [two aerodynamic lag states](https://flow.byu.edu/Aeroelasticity.jl/dev/models/aerodynamics/wagner/) and tracked both modes using pole proximity and displacement shape. This approximation has its own flutter speed of 73.20 m/s. At this speed, the [initially higher-frequency mode](results/flutter/modes.csv) shows +0.307% structural damping and −0.307% aerodynamic damping.

![Decay, sustained motion and growth after the same release](results/flutter/response.png)

I released the section from 0.5° pitch and zero plunge, with zero initial rates and wake states. Over the final 0.4 s of the two-second run, the peak absolute pitch was 0.030° (69.54 m/s), 0.293° (73.20 m/s) and 2.641° (76.86 m/s).

## Energy at flutter

![Motion and work for the neutral mode](results/flutter/mode.png)

At flutter, $k=0.25998$ and plunge leads pitch by 32.45°. The zero-work crossing at $k=0.54686$ in Phase 6 used a prescribed 90° lead and a different amplitude ratio.

For illustration, I scaled the [Theodorsen mode](results/flutter/cycle.csv) to 1° pitch. Lift did +1.43583 J/m of work and the pitching moment did −1.16607 J/m. The net work of **+0.26975 J/m** matched the structural dissipation per cycle. This amplitude sets only the scale of the example. Linear theory determines the mode shape but cannot predict a limiting amplitude.

## Numerical checks

- For the separate [undamped benchmark](results/flutter/benchmark.csv), I used the [Hodges and Pierce section parameters](https://flow.byu.edu/Aeroelasticity.jl/dev/examples/section-stability/) with $p=0.40$, $g=0.45$ and $\zeta=0$. The [published Peters comparison](https://luizpancini.github.io/AeroBeams.jl/stable/literate/typicalSectionFlutterAndDivergence/) gives $V_f=2.165$ and $\Omega_f=0.6545$. Theodorsen gives 2.18391 and 0.64898, differences of +0.87% and −0.84%. These wake models differ. This numerical comparison provides no experimental validation of flutter.
- The [discrete wake refinement](results/flutter/refinement.csv) varied the chord and time grids separately. With the time grid fixed at 1,024 steps per period, increasing the bound vortex count from 64 to 512 reduced the relative speed difference against Theodorsen from 0.119% to 0.0125%. With 512 vortices, the difference changed from −0.0052% at 256 steps to +0.0075% at 512 steps. Errors in the two grids can partly cancel. The discrete wake also identified the same first instability in [seven additional cases](results/flutter/design_checks.csv).
- I solved a quadratic eigenvalue problem in inverse speed at each trial reduced frequency. I scanned $0.01\le k\le10$ for oscillatory crossings with $0<V\le6$, refined both speed and frequency and checked for decay and growth on either side of each crossing. Doubling the frequency intervals from 240 to 480 changed $V_f$ by less than $10^{-12}$ across both design tables. A finite scan can miss a tangency or a narrow unstable region.

## Reproduce the study

Run these commands from the Thin Airfoil Theory directory after [installation](README.md#reproduce-the-results).

~~~sh
python -m pytest -q
python -m examples.flutter
~~~

The [study script](examples/flutter.py) regenerates all 13 tables and four figures in [results/flutter](results/flutter/).
