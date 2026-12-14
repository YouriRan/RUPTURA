# Unit conversions: the adsorption KPIs of Stampi-Bombelli et al. (2024) in RUPTURA

Reference: V. Stampi-Bombelli, A. Storione, Q. Grossmann, M. Mazzotti, Ind. Eng. Chem. Res. 63 (2024) 11637
(`../../I-3.2.2_monoliths_stampi_bombelli/stampi-bombelli/ie4c01392.pdf` and its SI). The conversions of the validated
inputs (isotherm, monolith, mass transfer) are in `../../I-3.2.2_monoliths_stampi_bombelli/stampi-bombelli/generate_runs.py`.
RUPTURA works in SI units: Pa, K, m, s, mol, kg. The code below is that of `ruptura/selfdriving/monolith.py`.

```python
R = 8.31446261815324   # J/(mol K)
T, P = 295.15, 101325.0   # K and Pa, the monolith experiments
```

## 1. Feed flow to velocity

The paper gives the total molar feed flow $F$ in mmol s⁻¹ (Table 5). RUPTURA's `ColumnEntranceVelocity` is the
interstitial velocity in the channels:

$$u = \frac{F\,R\,T}{P\,\varepsilon A},\qquad \varepsilon A = N w_1^2$$

```python
F = 2.0e-3                                 # mol/s (2 mmol/s)
open_area = 144 * 0.002 ** 2               # m2, 144 channels of 2 mm
u = F * R * T / (P * open_area)            # 0.0841 m/s (Table 5: 0.09 m/s)
```

| $F$ / mmol s⁻¹ | 0.18 | 1 | 2 | 3 |
|---|---|---|---|---|
| $u$ / m s⁻¹ | 0.00757 | 0.0420 | 0.0841 | 0.1261 |

## 2. Monolith at a given sorbent mass

The monolith of the paper has $N$ = 144 channels of $w_1$ = 2 mm with walls of $w_\mathrm{wall}$ = 0.4 mm on a frontal
area of 29 mm × 29 mm, $L$ = 0.13 m, and $m_s$ = 57.82 g. Its 144 cells of $w_2 = w_1 + w_\mathrm{wall}$ = 2.4 mm fill
829.4 mm² of the 841 mm²: the share outside the cells is $\varphi$ = 841/829.4 = 1.0139, which every monolith of the
robot keeps. The wall density is $\rho_\mathrm{wall} = m_s / ((1-\varepsilon) A L)$ = 1678.4 kg m⁻³.

$$\varepsilon = \frac{w_1^2}{\varphi\,w_2^2},\qquad A = \frac{m_s}{\rho_\mathrm{wall}(1-\varepsilon)L},\qquad
N = \mathrm{round}\!\left(\frac{A}{\varphi\,w_2^2}\right)$$

```python
phi = 0.029 ** 2 / (144 * 0.0024 ** 2)                       # 1.01394
eps = w1 ** 2 / (phi * (w1 + w_wall) ** 2)                   # 0.6849 for the monolith of the paper
N = round(m_s / (rho_wall * (1 - eps) * L * phi * (w1 + w_wall) ** 2))
```

## 3. Pressure drop

Fig. S3b of the SI gives the pressure drop measured over the monolith and its housing in bar; 1 bar = 10⁵ Pa.

| $F$ / mmol s⁻¹ | 0.18 | 1 | 2 | 3 |
|---|---|---|---|---|
| $\Delta P$ / bar | 0.001 | 0.01 | 0.032 | 0.08 |
| $\Delta P$ / Pa | 100 | 1000 | 3200 | 8000 |
| Hagen–Poiseuille, $32\mu u L/w_1^2$ / Pa | 0.14 | 0.79 | 1.57 | 2.36 |

The robot interpolates the measured values linearly in $\ln F$ and $\ln \Delta P$, and adds the change of the
Hagen–Poiseuille drop ($\mu$ = 1.8×10⁻⁵ Pa s) from that of the monolith of the paper at the same flow. The measured
drop is 700 to 3400 times the Hagen–Poiseuille drop of the channels: it is that of the housing and the gas
distribution.

## 4. KPIs (Eqs. 30–34 of the paper)

The paper gives the productivity in mol kg⁻¹ s⁻¹ and the blower energy in MJ mol⁻¹. RUPTURA's phase record holds the
CO₂ that entered and left, $N_\mathrm{in}$ and $N_\mathrm{out}$, in mol per m² of frontal area; the sorbent per frontal
area is $(1-\varepsilon)\rho_\mathrm{wall}L$ in kg m⁻², and the volume flow per frontal area is the superficial
velocity $\varepsilon u$.

$$q_\mathrm{ads} = \frac{N_\mathrm{in} - N_\mathrm{out} - y_\mathrm{in}P\varepsilon L/(RT)}{(1-\varepsilon)\rho_\mathrm{wall}L},\qquad
P_\mathrm{r} = \frac{q_\mathrm{ads}}{t_\mathrm{ads}},\qquad
W_\mathrm{fan} = \frac{\varepsilon u\,\Delta P\,t_\mathrm{ads}}{\eta_\mathrm{fan}\,q_\mathrm{ads}(1-\varepsilon)\rho_\mathrm{wall}L}$$

with $\eta_\mathrm{fan}$ = 0.5. $W_\mathrm{fan}$ comes out in J mol⁻¹; 1 MJ mol⁻¹ = 10⁶ J mol⁻¹, and
1 µmol kg⁻¹ s⁻¹ = 10⁻⁶ mol kg⁻¹ s⁻¹.

```python
mass = (1 - eps) * rho_wall * L                                  # kg/m2
q_ads = (N_in - N_out - y_in * P * eps * L / (R * T)) / mass     # mol/kg
productivity = q_ads / t_ads                                     # mol/(kg s)
blower_energy = eps * u * dP * t_ads / (0.5 * q_ads * mass)      # J/mol
```

With complete capture, $q_\mathrm{ads}\,m_s = y_\mathrm{in} F\,t_\mathrm{ads}$, so that
$P_\mathrm{r} = y_\mathrm{in}F/m_s$ and $W_\mathrm{fan} = \Delta P\,RT/(\eta_\mathrm{fan}\,y_\mathrm{in}P)$: at 3 mmol/s,
20.75 µmol kg⁻¹ s⁻¹ and 0.969 MJ mol⁻¹.

## 5. Digitized Fig. 8a

`digitize_figure8.py` reads the marker positions from the vector graphics; the axes frame spans 0 to 2×10⁻⁵
mol kg⁻¹ s⁻¹ and 0 to 2.5 MJ mol⁻¹, which it converts to mol kg⁻¹ s⁻¹ and J mol⁻¹.
