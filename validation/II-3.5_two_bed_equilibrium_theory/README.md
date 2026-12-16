# Two-bed cycle of Part II, Fig. 1, against equilibrium theory

Verifies a cyclic multicolumn setup against an exact solution: the two-bed cycle that Part II, Fig. 1, draws as an
example and that the two-bed campaign of Part III runs (`ruptura.selfdriving.psa.TwoBedPressureSwingCycle`), with its
valves, check valves, product tank, and equalization stop criterion, in the limit in which equilibrium theory solves
every phase in closed form. Shown in Part II, Section 3.5 (`sec:results_two_bed`, Fig. `fig:two_bed`) and Supplementary
Section S3.5 (`apx:two_bed`), since 2026-12-16. Only features of this code (feature stop, 2026-12-15).

## Case

Two identical columns A and B, $L = 1$ m, internal diameter 25 mm, $\varepsilon = 0.4$, $\rho_p = 1000$ kg m⁻³,
$d_p = 3$ mm, at 298.15 K without the energy balance. The feed is a trace adsorbate A, $y_\mathrm{F} = 10^{-3}$, in a
light gas B, both on Henry isotherms $q_i = K_i p_i$ with the dimensionless capacities
$k_i = (1-\varepsilon)\rho_p K_i R T/\varepsilon$ of $k_\mathrm{A} = 9$ and $k_\mathrm{B} = 1$, so
$\beta_i = 1/(1 + k_i)$ is 0.1 and 0.5 and $\beta = \beta_\mathrm{A}/\beta_\mathrm{B} = 0.2$. The LDF coefficient is
100 s⁻¹ (the fronts smear over about 5 mm), there is no axial dispersion, and the Ergun pressure drop stays below
0.1 % of $P_\mathrm{L}$. $P_\mathrm{H} = 5$ bar, $P_\mathrm{L} = 1$ bar; the columns start at $P_\mathrm{L}$ filled with
helium, which the first cycles flush out.

The phases are those of `TwoBedPressureSwingCycle` (Fig. 1b), shown for bed A; B runs half a cycle behind:

| Phase of the input | Bed A | Bed B | Duration |
|---|---|---|---|
| Pressurization A, blowdown B | feed pressurization (FP), $P_1 \to P_\mathrm{H}$, feed port ramp, $z = L$ closed | counter-current blowdown (BD), $P_2 \to P_\mathrm{L}$ | 60 s |
| Adsorption A, purge B | adsorption (AD), feed at $v_\mathrm{F} = 0.05$ m s⁻¹ (interstitial, at $P_\mathrm{H}$); product valve with check valve to the tank at $P_\mathrm{H}$ | purge (PU) at $P_\mathrm{L}$, from the purge valve of A with check valve | 60 s |
| Equalization A to B (only for $e > 0$) | down to $P_2$ through $z = L$ | up to $P_1$ through $z = L$, until its average pressure reaches $P_\mathrm{L} + e(P_\mathrm{H} - P_\mathrm{L})$ | at most 60 s |

$P_1 = P_\mathrm{L} + e(P_\mathrm{H} - P_\mathrm{L})$ and $P_2 = P_\mathrm{H} - e(P_\mathrm{H} - P_\mathrm{L})$; $e = 0$
(the Skarstrom cycle) and $e = 0.3$. The product valve passes the feed flow at 0.5 % of $P_\mathrm{H}$ over the tank; the
purge valve is sized as a multiple (the purge factor) of the minimum purge of the theory below.

## Equilibrium theory

Assumptions: one temperature, ideal gas, a uniform pressure $P(t)$, local equilibrium, no dispersion, and linear,
independent isotherms; A is a trace (all results to leading order in $y_\mathrm{F}$). With $p$ the partial pressure of
A, the balances of the column (the mass balance of RUPTURA, with the adsorbed amount per gas volume $F q$,
$F = (1-\varepsilon)\rho_p/\varepsilon$) are

$$\frac{1}{\beta_\mathrm{B}}\frac{\partial P}{\partial t} + \frac{\partial (vP)}{\partial z} = 0, \qquad
\frac{1}{\beta_\mathrm{A}}\frac{\partial p}{\partial t} + \frac{\partial (vp)}{\partial z} = 0.$$

The first gives the velocity: $\partial v/\partial z = -\beta_\mathrm{B}^{-1}\,\mathrm{d}\ln P/\mathrm{d}t$, so
$v = (L - z)\,\beta_\mathrm{B}^{-1}\,\mathrm{d}\ln P/\mathrm{d}t$ with $z = L$ closed (FP, BD),
$v = -z\,\beta_\mathrm{B}^{-1}\,\mathrm{d}\ln P/\mathrm{d}t$ with $z = 0$ closed (equalization), and a uniform $v$ at
constant pressure. The second, $\partial p/\partial t + \beta_\mathrm{A} v\,\partial p/\partial z = -\beta_\mathrm{A}
p\,\partial v/\partial z$, has the characteristics $\mathrm{d}z/\mathrm{d}t = \beta_\mathrm{A} v$, along which

$$\mathrm{d}\ln p = \beta\,\mathrm{d}\ln P, \qquad p \propto P^\beta,$$

so the mole fraction $y = p/P \propto P^{\beta - 1}$ of A grows as the pressure falls. Each phase moves the
characteristics in closed form:

- $z = L$ closed (FP, BD): $\mathrm{d}z/\mathrm{d}t = \beta (L - z)\,\mathrm{d}\ln P/\mathrm{d}t$, so $(L - z)P^\beta$ is
  constant;
- $z = 0$ closed (equalization): $z P^\beta$ is constant;
- constant pressure (AD, PU): a shift by $\beta_\mathrm{A} v t$.

Between two characteristics $\int p\,\mathrm{d}z$ is conserved ($p \propto P^\beta$, spacing $\propto P^{-\beta}$), and
so is the amount of A, $g(1 + k_\mathrm{A})\int p\,\mathrm{d}z$ per column cross-section, $g = \varepsilon/(RT)$.

The cycle of bed A, with enough purge that the bed is clean of A after the purge:

1. **Equalization up**, $P_\mathrm{L} \to P_1$: the clean bed takes pure B.
2. **FP**, $P_1 \to P_\mathrm{H}$: a characteristic that enters at $P'$ with $p = y_\mathrm{F} P'$ ends at
   $L - z = L(P'/P_\mathrm{H})^\beta$ with $p = y_\mathrm{F}P'(P_\mathrm{H}/P')^\beta$:
   $$p(z) = y_\mathrm{F}P_\mathrm{H}\,(1 - z/L)^{(1-\beta)/\beta}, \qquad z \le z_1 = L\left[1 - (P_1/P_\mathrm{H})^\beta\right].$$
3. **AD** at $P_\mathrm{H}$: the profile moves by $\Delta = \beta_\mathrm{A} v_\mathrm{F} t_\mathrm{ads}$ behind a plateau
   $y_\mathrm{F}P_\mathrm{H}$; front $z_2 = z_1 + \Delta$. The product is pure B while $z_2 \le L$.
4. **Equalization down**, $P_\mathrm{H} \to P_2$: $z \to z\,s$, $p \to p/s$, $s = (P_\mathrm{H}/P_2)^\beta$; front
   $z_3 = z_2 s$, which must stay below $L$.
5. **BD**, $P_2 \to P_\mathrm{L}$: $L - z \to (L - z)m$, $p \to p/m$, $m = (P_2/P_\mathrm{L})^\beta$; the
   characteristics that start below $z_\mathrm{out} = L(1 - 1/m)$ leave at $z = 0$; front $z_4 = L - (L - z_3)m$.
6. **PU** at $P_\mathrm{L}$: a shift by $-\beta_\mathrm{A} v_\mathrm{PU} t_\mathrm{ads}$; the bed is clean when this
   exceeds $z_4$, i.e. from the minimum purge $n_\mathrm{PU,min} = g P_\mathrm{L} z_4/\beta_\mathrm{A}$ per column
   cross-section.

Amounts per column cross-section ($I = \int p\,\mathrm{d}z$; A in the bed is $g(1 + k_\mathrm{A}) I$):

- end of FP: $I_1 = y_\mathrm{F}\beta L(P_\mathrm{H} - P_1)$, which is $y_\mathrm{F}$ times the feed of the FP,
  $n_\mathrm{FP} = g L (P_\mathrm{H} - P_1)/\beta_\mathrm{B}$;
- end of AD and of the equalization down: $I_2 = I_1 + y_\mathrm{F}P_\mathrm{H}\Delta$, the feed of the AD being
  $n_\mathrm{AD} = g P_\mathrm{H} v_\mathrm{F} t_\mathrm{ads}$;
- A that leaves in the BD: $g(1 + k_\mathrm{A})\int_0^X p_2\,\mathrm{d}x$ with $X = z_\mathrm{out}/s$, i.e.
  $y_\mathrm{F}P_\mathrm{H}\left[\min(X, \Delta) + \beta L\left(1 - (1 - u/L)^{1/\beta}\right)\right]$ with
  $u = \min(\max(X - \Delta, 0), z_1)$; the rest leaves in the PU;
- B: the equalization moves $g L e (P_\mathrm{H} - P_\mathrm{L})/\beta_\mathrm{B}$ from bed to bed, the BD releases
  $g L (P_2 - P_\mathrm{L})/\beta_\mathrm{B}$, and the purge passes $n_\mathrm{PU}$;
- the product is pure B, with the recovery $R = (n_\mathrm{AD} - n_\mathrm{PU})/(n_\mathrm{FP} + n_\mathrm{AD})$.

With $e = 0$, a bed used to its end ($z_2 = L$), and the minimum purge, the recovery of the Skarstrom cycle with feed
pressurization follows, with $P_r = P_\mathrm{H}/P_\mathrm{L}$:

$$R = \frac{P_r^{-\beta} - P_r^{-1}}{\beta(1 - P_r^{-1}) + P_r^{-\beta}}.$$

This is the trace limit of the binary theory of Knaebel and Hill (1985) for this cycle, derived here because their
paper is not at hand; it has not been checked against it. Fakhari-Kisomi et al. (2021) treat equalization steps in the
same framework.

The cases here keep the front inside the bed: with $v_\mathrm{F} t_\mathrm{ads} = 3$ m, $\Delta = 0.3$ m, and

| | $z_1$ | $z_2$ | $z_3$ | $z_4$ (m) | $n_\mathrm{PU,min}$ (mol m⁻²) |
|---|---|---|---|---|---|
| $e = 0$ | 0.2752 | 0.5752 | 0.5752 | 0.4139 | 66.79 |
| $e = 0.3$ | 0.1514 | 0.4514 | 0.4769 | 0.3168 | 51.12 |

## Runs

`generate.py` writes 25 runs to `simulations/eq<e>_purge<factor>_N<cells>[_feed<y_F>]_ends_<last phase>/`; `run.py`
runs them with 8 workers (`python run.py --binary PATH`), in about 25 min on 8 cores. Every run goes to cyclic steady state (`Tolerance` 10⁻⁵ over three cycles,
at most 300 cycles); a run writes only its final state, so the profiles at the ends of the other phases come from runs
whose phase list starts later in the cycle (the cycle and its steady state are the same):

- profiles: purge factor 1.5, 200 cells, ending after each phase of bed B (two runs for $e = 0$, three for $e = 0.3$);
  with A and B the states after all phases of a bed;
- grid: purge factor 1.5, 50, 100, 200, 400 cells;
- purge: purge factor 0.6 to 1.5, 200 cells;
- trace: purge factor 1.5, 200 cells, with $y_\mathrm{F} = 10^{-4}$ (`_feed1e-04`), which shrinks the terms of order
  $y_\mathrm{F}$ that the theory leaves out.

`analysis.ipynb` compares them with the theory and writes `figures/`, and the panels of the paper to
`ruptura-2.0-paper/figures/two_bed/`: the three of main Fig. `fig:two_bed` (profiles with the equalization, A in the
product, and recovery) and the two of Supplementary Fig. `fig:two_bed_grid` (profiles without the equalization, grid).

## Results

Runs of 2026-12-16 with the binary of commit fc97a318; the figures are in `figures/`, the tables in `analysis.ipynb`.

All 25 runs reach cyclic steady state: after 8 to 12 cycles with the purge at 1.1 times the minimum or more, 23
($e = 0$) and 58 ($e = 0.3$) at the minimum, and 10 to 38 below it. The steady-state test weighs each change against
the largest value of its kind, which B dominates, so the A that the purge-starved runs send to the product was checked
separately: it changes by at most $3 \times 10^{-4}$ (relative) over the last cycle.

**Profiles.** RUPTURA follows the theory through every phase (`profiles_e000.pdf`, `profiles_e030.pdf`): the
$(1 - z/L)^{(1-\beta)/\beta}$ profile of the feed pressurization, its shift behind the plateau in the adsorption, the
stretch by $s$ in the equalization down, and the expansion towards the feed end in the blowdown. After the purge the
bed is clean (A below $10^{-10}$ mol m⁻²). The fronts, sharp in the theory, are smeared over a few cells.

**Grid.** The profile error $E_1$ falls from 2.7 % at 50 cells to 0.74 % at 400 ($e = 0$, after the adsorption), and
from 4.8 % to 1.3 % ($e = 0.3$, after the equalization down) (`grid_convergence.pdf`). It goes roughly as $N^{-2/3}$
up to 200 cells and as $N^{-1/2}$ beyond, as expected for a discontinuity under a scheme that drops to low order at the
front. The LDF mass transfer alone would give 0.3 % and 0.5 %, so at 400 cells the error is still mostly numerical.
Purity and recovery do not depend on the grid: 50 to 400 cells give the same recovery to the six digits of `run.log`.

**Amounts.** With the purge at 1.5 times the minimum and 200 cells, the A in bed A at the end of each phase is within
0.1 to 0.7 % of the theory, the A fed in the adsorption is exact, and no A reaches the product end (below
$10^{-29}$ mol m⁻² per cycle). The deviations have three causes, which the runs with $y_\mathrm{F} = 10^{-4}$ separate
(`analysis.ipynb`, Trace limit; A relative to the theory, recovery in percentage points):

| | $e = 0$, $y_\mathrm{F} = 10^{-3}$ | $e = 0$, $10^{-4}$ | $e = 0.3$, $10^{-3}$ | $e = 0.3$, $10^{-4}$ |
|---|---|---|---|---|
| A after FP | +0.29 % | +0.60 % | +0.39 % | +0.61 % |
| A after AD | +0.10 % | +0.21 % | +0.11 % | +0.17 % |
| A after EQ down | | | +0.11 % | +0.17 % |
| A after BD | −0.61 % | −0.14 % | −0.72 % | −0.41 % |
| A out in BD | +0.58 % | +0.46 % | +0.81 % | +0.68 % |
| A/B into FP over the feed ratio | 1.0023 | 1.0061 | 1.0031 | 1.0060 |
| Recovery gap | −0.155 | −0.132 | −0.190 | −0.173 |
| of which the product valve | −0.119 | −0.131 | −0.156 | −0.169 |
| rest | −0.035 | −0.001 | −0.034 | −0.004 |

1. The feed pressurization takes in A at 1.002 to 1.006 times the A/B ratio of the feed (first open point). This is
   the excess after the FP, which the adsorption carries along.
2. The product valve holds the bed 0.29 % ($e = 0$) and 0.34 % ($e = 0.3$) above $P_\mathrm{H}$ at the end of the
   adsorption. The plateau then has a 0.3 % higher partial pressure of A, and the blowdown expands the bed by a larger
   pressure ratio; for $e = 0$ the theory with the actual pressure gives 0.45 % more A out in the blowdown, as found at
   $y_\mathrm{F} = 10^{-4}$ (+0.46 %).
3. The theory keeps only the leading order in $y_\mathrm{F}$. It leaves out the extra uptake of A in the total
   balance, a term of order $(k_\mathrm{A} - k_\mathrm{B})y/(1 + k_\mathrm{B}) = 4y$, with $y$ up to
   $3.6\,y_\mathrm{F}$ in the blowdown. This gives the further 0.12 to 0.14 % of A out in the blowdown at
   $y_\mathrm{F} = 10^{-3}$, and it shrinks with $y_\mathrm{F}$.

**Purge.** The theory puts the threshold for a pure product at the minimum purge; RUPTURA puts it between 0.904 and
1.004 times the minimum (the purge that the valve delivered) (`purge_impurity.pdf`). At 0.904 the product holds A at
0.036 ($e = 0$) and 0.044 ($e = 0.3$) times $y_\mathrm{F}$, rising to 0.18 and 0.22 at 0.6, because A accumulates in
the bed until it reaches the product end. From 1.004 on, the product holds less than $10^{-20}$.

**Recovery.** With the purge at the minimum or above, the product is pure B and the recovery lies 0.15 to 0.21
percentage points below the theory, for both $e$ and over the whole purge range (`purge_recovery.pdf`). At 1.5 times
the minimum it is 37.98 % against 38.13 % ($e = 0$) and 49.46 % against 49.65 % ($e = 0.3$). The B balance accounts
for the gap:

- 0.12 to 0.18 points are the B that the product valve stores in the bed during the adsorption (0.44 to
  0.52 mol m⁻² at purge factor 1.5), which leaves with the blowdown or the equalization;
- the remaining 0.03 points are the trace limit (0.001 to 0.004 points at $y_\mathrm{F} = 10^{-4}$).

Below the minimum the recovery keeps rising as the purge falls, at the cost of purity. The closed form for the
Skarstrom cycle above is not run here, because the cases keep the front at 0.58 $L$.

## Open points

- The feed pressurization through a pressure port takes in A at 1.0023 ($e = 0$) and 1.0031 ($e = 0.3$) times the
  A/B ratio of the feed, and at 1.006 with $y_\mathrm{F} = 10^{-4}$. Node 0 holds the feed composition at every
  output, the adsorption through the velocity port takes in exactly $y_\mathrm{F}$, and the cycle balances close to
  10⁻⁷. The excess shrinks with a tighter tolerance (1.0008 in the second cycle with `ROS34PW2RelativeTolerance`
  10⁻⁷, two-cycle test at 100 cells) and grows as $y_\mathrm{F}$ falls, which points to the integration error of a
  trace component rather than to the physics. Not traced further (feature stop).
- The product valve passes the feed at 0.5 % of $P_\mathrm{H}$ and holds the bed 0.3 % above it, which costs 0.12 to
  0.18 points of recovery against the theory. A wider valve would shrink this share.
- The trace-limit theory has not been checked against the binary theory of Knaebel and Hill (1985).

## References

- K. S. Knaebel, F. B. Hill, Pressure swing adsorption: development of an equilibrium theory for gas separations,
  Chem. Eng. Sci. 40 (1985) 2351, doi:10.1016/0009-2509(85)85139-3 (not at hand).
- B. Fakhari-Kisomi, L. Erden, A. D. Ebner, J. A. Ritter, Equilibrium theory analysis of pressure equalization steps
  in pressure swing adsorption, Ind. Eng. Chem. Res. 60 (2021), doi:10.1021/acs.iecr.1c01144 (not at hand).
- H.-K. Rhee, R. Aris, N. R. Amundson, First-Order Partial Differential Equations, Vol. I, Prentice-Hall (1986).
- C. W. Skarstrom, US Patent 2,944,627 (1960).
