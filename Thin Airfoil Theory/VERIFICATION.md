# Joukowski airfoil benchmark

At 5° incidence, the symmetric Joukowski airfoil has an exact lift coefficient of 0.59283166. With 1,280 panels equally spaced in circle angle, circulation gives 0.59283020. Doubling the panel count from 640 to 1,280 reduced the circulation lift error by a factor of four. Over the same step, the largest absolute error in $C_p$ increased **from 0.790 to 4.25** on the lower surface near the cusp.

![Lift and pressure convergence](results/verification/joukowski.png)

## Exact solution

The exact solution was evaluated at unit freestream speed with offset $\epsilon=0.09$, $R=1+\epsilon$, and $h=1+2\epsilon$. The mapping transforms $z=-\epsilon+R\exp(i\theta)$ to $w=z+1/z$ with mapped chord $c=2+h+1/h$. The solver uses $1+(w-2)/c$.

Taking counterclockwise circulation as positive, the Kutta condition gives $\Gamma/(U_\infty c)=-4\pi R\sin\alpha/c$. With positive nose-up moment,

$$
C_L=\frac{8\pi R\sin\alpha}{c},\quad C_D=0,\quad C_{m,c/4}=-\frac{4\pi\epsilon^2(2+\epsilon)\sin(2\alpha)}{hc^2}.
$$

At the cusp, the derivative of the complex potential and the mapping derivative both vanish. Cancelling their common factor gives a finite velocity. Along increasing $\theta$,

$$
\frac{V_t}{U_\infty}=-\frac{2\cos(\theta/2-\alpha)|z|^2}{R|z+1|},\quad C_p=1-(V_t/U_\infty)^2.
$$

Both sides tend to $C_p=0.16471$ at the trailing edge. [Shepherd, §4.10, equations 471, 473 and 474](https://shepherd.caltech.edu/Ae101/old/guide/guide.pdf#page=54) gives the mapping, circulation and lift. For this symmetric case, set $\beta=0$. [Tests](tests/test_joukowski.py) compute pressure from the complex potential derivative and integrate it independently to check all three loads.

## Where pressure is sampled

The total panel count was doubled at each step from 40 to 1,280. On the upper surface, four node distributions were generated from equal increments of $u$ from 0 to 1 using $\theta=\pi u$, $\theta=\pi\sqrt u$, $x/c=(1+\cos\pi u)/2$, and $x/c=1-u$. The nodes were then mirrored about the chord.

| Spacing at 1,280 | Circulation lift | Pressure lift | Maximum midpoint error in $C_p$ | Maximum error at shared stations | Matrix condition number |
|---|---:|---:|---:|---:|---:|
| Uniform θ | 0.592830 | 0.592409 | 4.25 | 0.00834 | 5.89 × 10¹⁰ |
| Square-root θ | 0.592435 | 0.592188 | 0.01474 | 0.00540 | 1.51 × 10⁵ |
| Cosine x | 0.592830 | 0.592382 | 141.18 | 0.00895 | 8.86 × 10¹⁰ |
| Uniform x | 0.592657 | 0.590738 | 22.72 | 0.02612 | 1.02 × 10⁶ |

Each midpoint was compared with the exact pressure at the same x/c on the same face. The midpoint nearest the trailing edge lies at 0.999996 (uniform θ) and 0.997730 (square-root θ). For a common comparison, each face was linearly interpolated to 99 stations from 0.01 to 0.99 in steps of 0.01. If extrapolation is required, the result is left blank. Square-root θ gives the lowest error at these shared stations. These stations exclude the first and last 1% of the chord, so this comparison cannot establish accuracy at the cusp.

![Surface pressure and local error](results/verification/pressure.png)

[Results](results/verification/joukowski.csv) include the system 2-norm condition number, panel-length-weighted mean absolute and RMS errors, and separate interior errors through x/c = 0.97. The [profiles](results/verification/joukowski_profiles.csv) keep every panel. The largest cusp errors can vary with roundoff.

For error $E$, the observed order is $\log_2(E_N/E_{2N})$. On the final doubling, uniform θ gives observed orders of 2.00 (circulation lift) and 1.00 (pressure lift). [Median time](results/verification/timing.csv) for setup and one solve rose from 13.1 to 57.7 ms locally over three runs per mesh, excluding geometry generation and condition estimation.

## Roundoff near the cusp

For the 320-panel uniform-angle case, the full-surface root mean square pressure coefficient errors were 0.00922480824 (macOS) and 0.00922482289 (Linux). On the 1,280-panel cosine grid, the matrix condition number reached 8.86 × 10¹⁰. The last few panels can dominate the full-surface error.

For all 24 meshes, the [reproduction script](examples/reproduce.py) compares circulation lift, pressure lift, quarter-chord moment and the panel-length-weighted mean absolute pressure coefficient error up to 97% chord (`cp_int_l1`) across machines. On the square-root θ and uniform x grids, it also compares the full-surface root mean square error across machines. The uniform θ and cosine x grids cluster panels at the cusp and amplify roundoff there.

For both the stored and regenerated tables, the script independently recomputes the full-surface root mean square and maximum absolute errors, along with the interior root mean square and mean absolute errors, from all 10,080 panel records. Each summary must match its own profiles to a relative tolerance of 1e−12 or an absolute tolerance of 1e−14. The [profiles](results/verification/joukowski_profiles.csv) include both sides of the cusp.

## Other checks

- [Cylinder](results/verification/cylinder.csv) at 7°. Circulation was prescribed on a periodic surface. At 641 panels and $\Gamma/(U_\infty D)=0.5$, pressure gives −0.99784 compared with an exact lift coefficient of −1.
- [Flat plate limit](results/verification/flat_plate.csv) at 5°. At 640 panels and t/c = 0.001, circulation gives 0.548071. The plate gives $2\pi\sin\alpha=0.547616$ and thin airfoil theory gives $2\pi\alpha=0.548311$ with α in radians. A residual drag coefficient of 0.0304 warns that the nose is under-resolved. See [Potential flows](https://open.oregonstate.education/intermediate-fluid-mechanics/chapter/potential-flows/).
- [NACA 0012 and 2412](results/verification/naca.csv) at 5°. With 1,280 panels and finite trailing edges, circulation gives 0.604001 (NACA 0012) and 0.864210 (NACA 2412). Sharp edges change the geometry. The finite-gap model allows flow through the base and omits its pressure force. These runs are inviscid numerical checks and cannot establish viscous drag or experimental accuracy.

## Reproduce

Run these commands from this directory after [installation](README.md#reproduce-the-results).

~~~sh
python3 -m pytest -q
python3 -m examples.verify_panel
~~~
