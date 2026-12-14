# Unit conversions: liquid-phase cases of Slaney (1995), Cremasco et al. (2001), and Bourneuf et al. (2016)

Sources:

- A. J. Slaney, "Adsorption of pentachlorophenol onto activated carbon in a fixed bed", MSc thesis, Massey
  University (1995). Not read: the conditions are those of Section `sec:results_slaney_hsdm` and Table
  `tab:slaney_hsdm` of Part I, written by Shrinjay Sharma, who takes D_ax and k_f from Appendix 3 of the thesis.
- M. A. Cremasco, B. J. Hritzko, Y. Xie, N. H. L. Wang, "Parameters estimation for amino acids adsorption in a fixed
  bed by moment analysis", Braz. J. Chem. Eng. 18 (2001) 181–194, doi:10.1590/S0104-66322001000200006 (Table 1,
  Eqs. 23 to 27, Fig. 6).
- S. Bourneuf, M. Jacob, C. Albasi, S. Sochard, R. Richard, M.-H. Manero, "Desorption experiments and modeling of
  micropollutants on activated carbon in water phase: application to transient concentrations mitigation", Int. J.
  Environ. Sci. Technol. 13 (2016) 1–10, doi:10.1007/s13762-015-0834-x (Tables 1 to 3, Fig. 3a).
- For the last two, the inputs of Shrinjay Sharma (`examples/validation/liquid` of his source of 27 November 2026),
  from which every number below is taken; neither article was read for this directory.

`generate.py` evaluates every expression below; the numbers here are its output. In a liquid run the isotherms take
the concentration in mol m⁻³ and give the loading in mol kg⁻¹; the liquid has a density of 1000 kg m⁻³ and a
viscosity of 10⁻³ Pa s.

## 1. Flow

The experiments give a volume flow Q; `ColumnEntranceVelocity` is the interstitial velocity

$$v = \frac{Q}{\varepsilon_b A},\qquad A = \frac{\pi d^2}{4}$$

| Case | Q / mL min⁻¹ | d / mm | ε_b | v / m s⁻¹ |
|---|---|---|---|---|
| Slaney | 5.07 | 10 | 0.42 | 2.5616×10⁻³ |
| Slaney | 6.15 | 10 | 0.39 | 3.3463×10⁻³ |
| Slaney | 2.80 | 10 | 0.38 | 1.5636×10⁻³ |
| Cremasco | 1.0 | 15 | 0.37 | 2.5490×10⁻⁴ |
| Cremasco | 2.5 | 15 | 0.37 | 6.3726×10⁻⁴ |
| Bourneuf | 4.0 | 15 | 0.40 | 9.4314×10⁻⁴ |

```python
import math
v = 5.07e-6 / 60.0 / (0.42 * math.pi * 0.010**2 / 4)        # 2.5616e-3 m/s
```

## 2. Freundlich isotherms given in mg g⁻¹ and mg L⁻¹

A source isotherm $q' = K' C'^{\,m}$ with $q'$ in mg g⁻¹ and $C'$ in mg L⁻¹ becomes, with the molar mass $M$ in
g mol⁻¹ ($C' = M c$, $q' = M q$),

$$q = K_F\, c^{1/n},\qquad K_F = K' M^{\,m-1},\qquad n = 1/m$$

RUPTURA's `Freundlich` parameters are $[K_F, n]$.

| Case | K′ | m | M / g mol⁻¹ | K_F | n | Feed / mol m⁻³ | q*(feed) / mol kg⁻¹ |
|---|---|---|---|---|---|---|---|
| Slaney, PCP | 95 | 0.18 | 266.34 | 0.97469 | 5.5556 | 0.75092 (200 mg L⁻¹) | 0.9257 (246.6 mg g⁻¹) |
| Bourneuf, MDEA, Table 1 | 2.2 | 0.44 | 119.2 | 0.15125 | 2.2727 | 16.7785 (2 g L⁻¹) | 0.5231 (62.4 mg g⁻¹) |
| Bourneuf, MDEA, quoted capacity | – | 0.44 | 119.2 | 0.11716 | 2.2727 | 16.7785 | 0.4052 (48.3 mg g⁻¹) |

The third row keeps the exponent and passes through the 48.3 mg g⁻¹ that the article quotes at the feed:
$K_F = (0.0483/0.1192)/16.7785^{0.44}$. The feed of the 2.80 mL min⁻¹ run of Slaney is 199 mg L⁻¹, 0.74717 mol m⁻³.

```python
K_F = 95.0 * 266.34 ** (0.18 - 1.0)                          # 0.97469
q_feed = K_F * (200.0 / 266.34) ** 0.18                      # 0.9257 mol/kg
```

## 3. Particle densities

- Slaney: the apparent density of the carbon, 811 kg m⁻³. With the bed volume of 4.948 mL it gives
  $(1-\varepsilon_b)\rho_p V$ = 2.33, 2.45, and 2.49 g for the three void fractions, against the 2.31, 2.44, and
  2.47 g of dry carbon in the table.
- Bourneuf: from the 10 g of carbon and an assumed void fraction of 0.40,
  $\rho_p = m/(A L (1-\varepsilon_b)) = 0.010/(1.7671\times10^{-4}\cdot 0.12\cdot 0.6)$ = 785.95 kg m⁻³.
- Cremasco: a reference value of 1000 kg m⁻³, which cancels (Section 5).

## 4. Surface diffusion as a mass-transfer coefficient

`ParticleTransport` `HSDM` takes the diffusivity in the particle from the linear-driving-force coefficient,
$D/R^2 = k/15$, so `MassTransferCoefficient` is $k = 15 D/R^2$:

- Slaney: D_s = 2.26×10⁻¹³ m² s⁻¹, R = 0.3625 mm, k = 2.5798×10⁻⁵ s⁻¹.
- Cremasco: the pore diffusivity as the radial diffusivity, D_p = 2.27×10⁻⁴ cm² min⁻¹ = 3.7833×10⁻¹⁰ m² s⁻¹,
  R = 0.18 mm, k = 0.17515 s⁻¹.

## 5. Cremasco: salt in the pore water as a loading

NaCl does not adsorb; it is stored in the water of the particle pores, ε_p = 0.55. Per unit particle mass that is
$q = \varepsilon_p c_p/\rho_p$, a `Henry` isotherm with $K_H = \varepsilon_p/\rho_p$ = 5.5×10⁻⁴ m³ kg⁻¹ for
ρ_p = 1000 kg m⁻³. The column holds $(1-\varepsilon_b)\rho_p q = (1-\varepsilon_b)\varepsilon_p c_p$ per bed volume,
in which ρ_p cancels.

- Feed: 3.00 g L⁻¹ / 58.44 g mol⁻¹ = 51.335 mol m⁻³; the pulse of 0.50 mL lasts 0.5 mL / Q = 30 s and 12 s and holds
  1.50 mg of salt.
- Axial dispersion: $D_\mathrm{ax} = (0.157\ \mathrm{cm})\,v$ = 4.0020×10⁻⁷ and 1.0005×10⁻⁶ m² s⁻¹.
- Film: Wilson and Geankoplis, $k_f d_p/D_m = (1.09/\varepsilon_b)(d_p u_s/D_m)^{1/3}$ with the free-liquid
  diffusivity D_m = 9.2×10⁻⁴ cm² min⁻¹ = 1.5333×10⁻⁹ m² s⁻¹ and $u_s = \varepsilon_b v$, gives 3.5235×10⁻⁵ and
  4.7821×10⁻⁵ m s⁻¹, the values of his inputs (Section 6).
- Tracer volume: $V_\mathrm{tr} = Q(\bar t - \tau_\mathrm{inj}/2)$ with the mean elution time $\bar t$; the geometry
  gives $A L[\varepsilon_b + (1-\varepsilon_b)\varepsilon_p]$ = 22.089 mL × 0.7165 = 15.827 mL.

## 6. Film in front of the particle

`"ParticleTransport": {..., "FilmMassTransferCoefficient": {"<component>": k_f}}` takes the film coefficient in
m s⁻¹. The film carries $k_f (c - c_s)$ per surface area of the particle, which the particle takes up:

$$k_f\,(c - c_s) = \rho_p\,\frac{R}{3}\,\frac{\mathrm{d}\bar q}{\mathrm{d}t},\qquad
  \frac{\mathrm{d}\bar q}{\mathrm{d}t} = k\,\bigl(q^*(c_s) - \bar q\bigr)\ \text{(linear driving force)}\quad\text{or}\quad
  \frac{3 D_s}{R}\,\frac{\partial q}{\partial r}\Big|_R\ \text{with}\ q(R) = q^*(c_s)\ \text{(surface diffusion)}$$

| Case | k_f / m s⁻¹ | Behind the film | Biot number |
|---|---|---|---|
| Slaney, 5.07 mL min⁻¹ | 1.699×10⁻⁵ | D_s = 2.26×10⁻¹³ m² s⁻¹ | 27 |
| Slaney, 6.15 mL min⁻¹ | 1.554×10⁻⁵ | the same | 25 |
| Slaney, 5.07 mL min⁻¹, Eq. 6.18 of the thesis | 1.35×10⁻⁵ | the same | 22 |
| Slaney, 2.80 mL min⁻¹ | 1.128×10⁻⁵ | the same | 18 |
| Cremasco, 1.0 mL min⁻¹ | 3.5235×10⁻⁵ | D_p = 3.7833×10⁻¹⁰ m² s⁻¹ | 30 |
| Cremasco, 2.5 mL min⁻¹ | 4.7821×10⁻⁵ | the same | 41 |
| Bourneuf | 5.9×10⁻⁶ | k = 6.4×10⁻⁴ s⁻¹ | – |
| Sphere of Crank | 5×10⁻¹² | D_s/R² = 0.01 s⁻¹, linear isotherm | 1 |

The coefficients of Slaney are those tabulated in Appendix 3 of the thesis, as Part I gives them; those of Bourneuf
are the fits of the article. Biot numbers: $k_f R c_0/(D_s \rho_p q_0)$ for Slaney and $k_f R/(\varepsilon_p D_p)$
for Cremasco. For Bourneuf, the two resistances in series with the chord of the isotherm at the feed would be
$1/k' = 1/k + \rho_p R q_0/(3 k_f c_0)$ = 1562.5 s + 536.2 s (48.3 mg g⁻¹), so the film is a quarter of the
resistance there and more at lower concentrations. Axial dispersion of Bourneuf: 4.2×10⁻⁶ m² s⁻¹; 21 °C = 294.15 K.

The sphere of Crank has a linear isotherm, $q^* = K c$, for which the Biot number is $k_f R/(\rho_p K D_s)$: with
ρ_p = 10⁻³ kg m⁻³, K = 10⁻³ m³ kg⁻¹, D_s/R² = 0.01 s⁻¹ (`MassTransferCoefficient` 0.15 s⁻¹), and R = 0.5 mm,
$k_f = \rho_p K D_s/R$ = 5×10⁻¹² m s⁻¹ gives one. The run of 12 s is $D_s t/R^2$ = 0.12, where the series
$1 - 6\sum_n \exp(-b_n^2 \tau)/b_n^4$, $b_n = (n - \tfrac12)\pi$, gives 0.266189.

```python
u_s = 1.0e-6 / 60.0 / (math.pi * 0.015**2 / 4)               # 9.4314e-5 m/s
D_m, d_p = 9.2e-8 / 60.0, 0.36e-3
k_f = 1.09 / 0.37 * (d_p * u_s / D_m) ** (1 / 3) * D_m / d_p # 3.5235e-5 m/s
```

## 7. Masses of MDEA per cycle

`phases.data` gives the amount of MDEA in the liquid and on the carbon at the start and end of every phase, in mol per
m² of column cross-section. The uptake of a feed and the release of a wash are the change of their sum over the phase,
times A = 1.7671×10⁻⁴ m² and M = 119.2 g mol⁻¹. They include the MDEA in the liquid between the particles, as the
masses of Table 3 of the article do: at the feed concentration the bed holds 483 mg on the carbon and 17.0 mg in that
liquid ($\varepsilon_b A L c_0 M$).

Part I (Fig. `fig:bourneuf_mdea_sensitivity`b and Table `tab:bourneuf_mdea_masses`, since 2026-12-07) gives these
masses, and those of Table 3 of the article, per kilogram of carbon:

$$\frac{n}{m_\mathrm{c}} = \frac{m_\mathrm{MDEA}}{M\,m_\mathrm{c}},\qquad M = 0.1192~\mathrm{kg\,mol^{-1}},\quad
m_\mathrm{c} = 0.010~\mathrm{kg},$$

so 1 mg in the column is 8.389×10⁻⁴ mol kg⁻¹; 500 ± 51 mg is 0.419 ± 0.043 mol kg⁻¹.

```python
per_kilogram = 1.0e-6 / (0.1192 * 0.010)  # mg of MDEA in the column -> mol per kg of carbon
uptake = per_kilogram * 500.0             # 0.4195 mol/kg
```

## 8. Throughput of the Slaney figure

$T = t/(\theta R_f)$ with the interstitial residence time $\theta = L/v$ and the retardation factor at the feed

$$R_f = 1 + \frac{(1-\varepsilon_b)\rho_p}{\varepsilon_b}\,\frac{q_0}{c_0}$$

| Flow / mL min⁻¹ | θ / s | R_f | θ R_f / h | His caption / h |
|---|---|---|---|---|
| 5.07 | 24.59 | 1381.6 | 9.44 | 9.40 |
| 6.15 | 18.83 | 1564.7 | 8.18 | 8.16 |
| 2.80 | 40.29 | 1638.9 | 18.34 | – |

Since 2026-12-07 the notebooks and Part I use this θ R_f of the inputs as the unit of T: the runs are drawn at
t/(θ R_f), and a measured point at throughput T has the time T θ R_f. The points are read from his figure and kept at
their T. They cross 10% and 50% of the feed at T = 0.1980 and 0.5071 (5.07 mL min⁻¹) and at T = 0.1557 and 0.4403
(6.15 mL min⁻¹), which gives the measured times of Table `tab:slaney_hsdm` of Part I:

| Flow / mL min⁻¹ | t₁₀ / h | t₅₀ / h |
|---|---|---|
| 5.07 | 0.1980 × 9.439 = 1.87 | 0.5071 × 9.439 = 4.79 |
| 6.15 | 0.1557 × 8.183 = 1.27 | 0.4403 × 8.183 = 3.60 |

His captions gave 9.40 h and 8.16 h per unit of T, and the measured times of his table (1.87, 4.80, 1.28, and 3.61 h)
follow from the points for about 9.45 h and 8.20 h, so the time of a point is known to about 0.5%.

```python
theta = 0.063 / 2.5616e-3                                    # 24.59 s
R_f = 1 + (1 - 0.42) * 811.0 * 0.9257 / (0.42 * 0.75092)     # 1381.6
unit = theta * R_f / 3600.0                                  # 9.44 h
t50 = 0.5071 * unit                                          # 4.79 h
```
