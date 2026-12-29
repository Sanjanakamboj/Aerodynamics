# Formation flight at equal lift

We calculated the drag of two identical wings and the aileron deflection needed to cancel the rolling moment on the trailing wing. Each wing carried 765,180 N at 11,000 m and 248 m/s. We used Airbus A320 dimensions and Prandtl lifting-line theory for a straight, untwisted, linearly tapered wing.

**The model gives 31.30% lower total drag for the trimmed trailer than for the leader.** Cancelling the rolling moment requires a deflection of **+49.42°** in the linear model. This large extrapolation excludes control travel limits, flow separation and extra profile drag from deflection. The calculation does not establish achievable A320 trim or fuel savings.

[Executed notebook](Formation%20Flight.ipynb) · [Report](Report/Formation%20Flight%20Report.pdf) · [LaTeX source](Report/Formation%20Flight%20Report.tex)

## Position in the wake

The leader flies in undisturbed flow. We represented its fully rolled-up wake by two Burnham–Hallock vortices at the trailer's height. The circulation magnitude was 390.74 m²/s, the spacing $b_0$ was 25.404 m and the core radius was 1.968 m. The leader's span efficiency was 0.97876.

We assumed a lateral centerline separation of $(b_0+b)/2=30.602$ m. This places the nearer wingtip at the center of the nearer vortex. The distance from that vortex to the trailer centerline is $d_s=b/2=17.90$ m.

<p align="center">
  <a href="Figures/extracted/trailer_upwash.png"><img src="Figures/extracted/trailer_upwash.png" width="710" alt="Vertical velocity along the trailing wing with peak upwash near the tip closest to the vortex."></a>
  <br>
  <em>Upwash peaked at 13.54 m/s near ξ = −0.89 and decreased to 2.00 m/s at midspan.</em>
</p>

We evaluated the wake at each station using $Y=(b_0+b)/2+b\xi/2$, where $Y$ is measured from the leader and $\xi=2y/b$ is local to the trailer. The nearer tip is at $\xi=-1$. At equal lift the geometric angle of attack decreased from 7.152° for the leader to 6.427° for the trailer.

## Effect of roll trim

The higher load on the negative side gave $C_M=-0.010731$, using $M=\int y\,dL$. Positive deflection decreases the incidence on that side and increases it on the other. The ailerons extend from 70% to 90% of each semispan. With $\tau=0.050$, the incidence changes by ±2.47° where the aileron function reaches its full magnitude.

<p align="center">
  <a href="Figures/extracted/trailer_span_loading_trim_vs_untrim.png"><img src="Figures/extracted/trailer_span_loading_trim_vs_untrim.png" width="710" alt="The trimmed span loading decreases on the side nearest the vortex and increases on the opposite side."></a>
  <br>
  <em>The rolling moment falls to zero while the span loading remains asymmetric.</em>
</p>

| Quantity | Leader | Trailer before trim | Trailer after trim |
|---|---:|---:|---:|
| Lift (N) | 765,180 | 765,180 | 765,180 |
| Lift coefficient $C_L$ | 0.652950 | 0.652950 | 0.652950 |
| Geometric angle of attack | 7.152° | 6.427° | 6.427° |
| Rolling moment coefficient $C_M$ | 0 | −0.010731 | ≈ 0 |
| Aileron deflection $\delta_a$ | 0° | 0° | +49.42° |
| Self-induced drag coefficient | 0.01326347 | 0.01329638 | 0.01330162 |
| Wake contribution | 0 | −0.00885149 | −0.00834085 |
| Net induced drag coefficient $C_{D_i}$ | 0.01326347 | 0.00444489 | 0.00496077 |
| Total drag coefficient $C_D$ | 0.02652694 | 0.01770836 | 0.01822423 |
| Total drag (N) | 31,086.45 | 20,752.11 | 21,356.66 |
| Total drag reduction relative to leader | — | 33.24% | 31.30% |

Trimming shifted lift away from the strongest upwash and added **604.55 N** of drag. The trimmed trailer's net induced drag was 62.60% lower than the leader's. We assumed the same parasite drag coefficient for both aircraft, equal to the leader's induced drag coefficient. Under that assumption the reduction in total drag is half the reduction in induced drag.

## Reproduce the results

Open [Formation Flight.ipynb](Formation%20Flight.ipynb) in Jupyter with Python 3, NumPy and Matplotlib. Run all cells in order. The notebook displays the results and rewrites the 12 plots in [Figures/extracted](Figures/extracted/).

The notebook compares 51, 101, 201, 401 and 801 modes. Between the last two resolutions the total drag reduction changed from 31.2989% to 31.2991%. The checks compare direct integration with the Fourier coefficients, recover the isolated wing with the wake removed and reverse the formation to check the signs of the rolling moment and aileron deflection.

To rebuild the [PDF report](Report/Formation%20Flight%20Report.pdf) from the [LaTeX source](Report/Formation%20Flight%20Report.tex), run the following commands from this folder with TeX Live installed.

```sh
cd Report
latexmk -pdf "Formation Flight Report.tex"
```

LMECA2323 · Aerodynamics of External Flow · UCLouvain (EPL)<br>
Student — Sanjana Rani<br>
Teachers — G. Winckelmans and J.-B. Crismer
