# Unit conversions: the pilot plant of Stadler et al. (2022) in RUPTURA

Reference: T. J. Stadler, L. J. Bender, P. Pfeifer, Front. Chem. Eng. 4 (2022) 1000064
(`../../I-3.2.4_reactions_stadler/stadler/fceng-04-1000064.pdf`), Table 2 and Figs. 9 to 12. The conversions of the
kinetics, the isotherm, and the dispersion are those of the laboratory cases,
`../../I-3.2.4_reactions_stadler/stadler/conversions.md` (sections 1, 4 to 6, and 9); `generate.py` imports their code.
RUPTURA works in SI units: Pa, K, m, s, mol, kg.

```python
R = 8.31446261815324   # J/(mol K)
T_STP = 273.15         # K
P_STP = 101325.0       # Pa
T = 523.15             # K, 250 C
```

## 1. Bed

Table 2: a chamber has seven slits of 4 mm × 50 mm × 300 mm, bed void fraction 0.4, bulk density 1096 kg m⁻³,
particle radius 100 µm, and 5 wt% catalyst in the first quarter. RUPTURA stores the solids through `ParticleDensity`:

```python
rho_p = 1096.0 / (1 - 0.4)             # 1826.7 kg/m3, sorbent zone
rho_p_catalyst_zone = 0.95 * rho_p     # 1735.3 kg/m3: the catalyst takes the place of 5 wt% of the sorbent
rho_cat = 0.05 * 1096.0                # 54.8 kg of catalyst per m3 of bed, for the rate coefficient (laboratory section 9)
```

## 2. Flow at STP to velocity, and the cross-section

$$\dot n = \frac{p_\mathrm{STP}\,\dot V_\mathrm{STP}}{R\,T_\mathrm{STP}},\qquad u = \frac{\dot n\,R\,T}{p\,A},\qquad v = \frac{u}{\varepsilon_b}$$

Table 2 gives 1000 mL min⁻¹ (STP) for the adsorption and 500 mL min⁻¹ for the desorption, without saying through
which cross-section. Two readings, both run with RUPTURA to the cyclic steady state with a regeneration of five times
the adsorption:

| | paper (Figs. 9C, 9E) | one slit, $A$ = 2.0×10⁻⁴ m² | seven slits, $A$ = 1.4×10⁻³ m² |
|---|---|---|---|
| adsorption time on the fresh bed / s | 75 | 58 | 469 |
| adsorption time, cyclic / s | 53 | 38.5 | 361 |
| loading after adsorption / maximum | 0.85 | 0.83 | 0.97 |
| loading after regeneration / maximum | 0.28 | 0.30 | 0.24 |

The flows are therefore taken through one slit. The adsorption times are then 27 % below those of the paper, and the
loadings within 2 points.

```python
A = 1 * 0.004 * 0.050                                 # m2, one slit
n = P_STP * 1000e-6 / 60 / (R * T_STP)                # 1000 mL/min -> 7.436e-4 mol/s
u = n * R * T / (8e5 * A)                             # 0.02021 m/s at 8 bar
v = u / 0.4                                           # 0.05054 m/s, ColumnEntranceVelocity
```

| step | $\dot V_\mathrm{STP}$ / mL min⁻¹ | $p$ / bar | $\dot n$ / mmol s⁻¹ | $u$ / m s⁻¹ | $v$ / m s⁻¹ |
|---|---|---|---|---|---|
| adsorption (M2) | 1000 | 8 | 0.7436 | 0.02021 | 0.05054 |
| desorption (M4), at 1 bar | 500 | 1 | 0.3718 | 0.08086 | 0.20215 |

The adsorption-to-desorption flow ratio of the paper is $\dot V_\mathrm{M2}/\dot V_\mathrm{M4}$; the robot's
purge-to-feed ratio is its inverse, $G = \dot n_\mathrm{M4}/\dot n_\mathrm{M2}$ (0.5 in the base case).

## 3. Pressure of the regeneration

RUPTURA takes the pressure of a phase at the inlet and lowers it along the bed by the Ergun pressure drop. The paper
takes the pressure drop as negligible; for the purge flow of the base case through 200 µm particles it is 0.12 bar.
The robot lets the bed vent at 1 bar: the purge gas enters at $P_\mathrm{in}$ with the molar flow $G$ times that of
the feed, $u = \varepsilon_b G v_F P_H / P_\mathrm{in}$. Both Ergun terms fall as $1/P_\mathrm{in}$ at a given molar
flow:

$$P_\mathrm{in}(P_\mathrm{in} - P_L) = a + b,\qquad
a = \frac{150\,\mu(1-\varepsilon_b)^2}{\varepsilon_b^3 d_p^2}\,u_L L,\qquad
b = \frac{1.75\,(1-\varepsilon_b)}{\varepsilon_b^3 d_p}\,\frac{\bar M}{RT}\,u_L^2 L,\qquad u_L = \varepsilon_b G v_F P_H$$

```python
u_L = 0.4 * 0.5 * 0.05054 * 8e5                                          # 8086 Pa m/s
a = 150 * 2.65e-5 * 0.6 ** 2 / (0.4 ** 3 * 2e-4 ** 2) * u_L * 0.3        # 1.356e9 Pa2
b = 1.75 * 0.6 / (0.4 ** 3 * 2e-4) * 0.024014 / (R * T) * u_L ** 2 * 0.3  # 8.9e6 Pa2
P_in = 0.5 * (1e5 + (1e10 + 4 * (a + b)) ** 0.5)                         # 1.1217e5 Pa
```

`generate.py` writes the base case as the paper states it, with the purge gas at 1 bar at the inlet (the bed then ends
at 0.86 bar); the robot raises the inlet pressure.

## 4. KPIs

RUPTURA's phase records hold what entered at $z = 0$ and left at $z = L$ per component in mol per m² of
cross-section; the solids per cross-section are $\rho_b L$ = 1096 × 0.3 = 328.8 kg m⁻².

$$P_\mathrm{r} = \frac{N_{\mathrm{H_2}}}{\rho_b L\,t_\mathrm{cycle}},\qquad
\frac{N_{\mathrm{H_2}}}{N_\mathrm{purge}},\qquad
\mathrm{yield} = \frac{N_{\mathrm{H_2}}}{N_{F,\mathrm{CO}}},\qquad
y_{\mathrm{CO_2},\mathrm{dry}} = \frac{N_{\mathrm{CO_2}}}{N_{\mathrm{H_2}} + N_{\mathrm{CO}} + N_{\mathrm{CO_2}} + N_{\mathrm{N_2}}}$$

with $N_j$ what left in the adsorption. The productivity is in mol kg⁻¹ s⁻¹; 1 mmol kg⁻¹ s⁻¹ = 10⁻³ mol kg⁻¹ s⁻¹.
The CO₂ fraction that ends the adsorption is the wet mole fraction at the outlet, as in the model of the paper.

## 5. Loading relative to the maximum

Stadler et al. give the loading relative to "the maximum loading (determined after 600 s reactive adsorption)". Here
it is the bed-averaged CO₂ loading of the fresh bed after 600 s of reactive adsorption at the base case, whatever
leaves the bed; the equilibrium loading at the 2.4 bar of CO₂ of a fully converted feed is
$0.177 \times 2.4^{0.22}$ = 0.2146 mol kg⁻¹.

## 6. Digitized Figs. 11A and 12A

`digitize_figures_11_12.py` reads the marker positions from the vector graphics. The axes frames span 45 to 75 s and
80 to 95 % against 0 to 0.25 (Fig. 11A), and 0 to 300 s and 75 to 100 % against 0 to 3.5 (Fig. 12A); the loading is
written as a fraction.
