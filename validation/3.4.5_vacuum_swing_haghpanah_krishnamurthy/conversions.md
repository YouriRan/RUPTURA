# Unit conversions: vacuum-swing adsorption of Haghpanah et al. (2013) and Krishnamurthy et al. (2014)

Sources:

- R. Haghpanah, A. Majumder, R. Nilam, A. Rajendran, S. Farooq, I. A. Karimi, M. Amanullah, "Multiobjective
  optimization of a four-step adsorption process for postcombustion CO₂ capture via finite volume simulation",
  Ind. Eng. Chem. Res. 52 (2013) 4249–4265, doi:10.1021/ie302658y (Tables 2 to 4, Section 6.1, Fig. 4(a)).
- S. Krishnamurthy, V. R. Rao, S. Guntuka, P. Sharratt, R. Haghpanah, A. Rajendran, M. Amanullah, I. A. Karimi,
  S. Farooq, "CO₂ capture from dry flue gas by vacuum swing adsorption: a pilot plant study", AIChE J. 60 (2014)
  1830–1842, doi:10.1002/aic.14435 (Table 2, Fig. 4).
- The inputs of Shrinjay Sharma, `examples/validation/gas` of his source of 27 November 2026, from which every number
  below is taken; neither article was read for this directory. Where his input holds a derived number (a velocity, a
  density, a heat), the expression below reproduces it.

`generate.py` evaluates every expression below; the numbers here are its output. R = 8.31446261815324 J mol⁻¹ K⁻¹
(`src/utils.h`), T₀ = 298.15 K.

## 1. Isotherm: from concentrations to partial pressures

Both studies use the competitive dual-site Langmuir isotherm in gas concentrations,

$$q_i^* = \frac{q_{sb,i}\, b_i c_i}{1 + \sum_j b_j c_j} + \frac{q_{sd,i}\, d_i c_i}{1 + \sum_j d_j c_j},\qquad
  b_i = b_{0,i}\, e^{-\Delta U_{b,i}/(R T)},\quad d_i = d_{0,i}\, e^{-\Delta U_{d,i}/(R T)}$$

with $c_i = p_i/(R T)$. RUPTURA's Langmuir site takes the partial pressure, $q = q_\mathrm{sat}\, b^p p/(1 + b^p p)$,
and `SCI` makes the sites of one index compete, so the two forms agree with

$$b^p(T) = \frac{b_0\, e^{-\Delta U/(R T)}}{R T}.$$

The `VantHoff` law is $b^p(T) = b^p(T_0)\exp[(Q/R)(1/T - 1/T_0)]$. With $Q = -\Delta U + R T_0$ it has the value and
the slope of the expression above at $T_0$; the factor $T_0/T$ becomes $\exp(T_0/T - 1)$, which is 1.7% high at
360 K, the hottest state of the runs.

| | q_sat / mol kg⁻¹ | b₀ / m³ mol⁻¹ | −ΔU / J mol⁻¹ | b^p(T₀) / Pa⁻¹ | Q / J mol⁻¹ |
|---|---|---|---|---|---|
| CO₂, site b, base case | 3.09 | 8.65×10⁻⁷ | 36641.21 | 9.1624×10⁻⁴ | 39120.17 |
| CO₂, site d, base case | 2.54 | 2.63×10⁻⁸ | 35690.66 | 1.8985×10⁻⁵ | 38169.62 |
| N₂, site b, base case | 5.84 | 2.50×10⁻⁶ | 15800.00 | 5.9117×10⁻⁷ | 18278.96 |
| CO₂, site b, pilot | 2.98345 | 8.65×10⁻⁷ | 36640 | 9.1579×10⁻⁴ | 39118.96 |
| CO₂, site d, pilot | 2.45585 | 2.63×10⁻⁸ | 35700 | 1.9057×10⁻⁵ | 38178.96 |
| N₂, site b, pilot | 5.65455 | 2.50×10⁻⁶ | 15820 | 5.9596×10⁻⁷ | 18298.96 |

N₂ has no second site. The adiabatic breakthrough takes the capacities of his Mocca.jl reference input (3.088,
2.5419, and 5.8527 mol kg⁻¹) with the affinities of the base case.

```python
import math
R, T0 = 8.31446261815324, 298.15
b_p = 8.65e-7 * math.exp(36641.21 / (R * T0)) / (R * T0)   # 9.1624e-4 1/Pa
Q = 36641.21 + R * T0                                       # 39120.17 J/mol
```

## 2. Heat of adsorption

The energy balance takes one heat per component, `HeatOfAdsorption`, which his inputs give as the capacity-weighted
internal energy plus $R T_0$:

$$Q_\mathrm{CO_2} = \frac{q_{sb}(-\Delta U_b) + q_{sd}(-\Delta U_d)}{q_{sb} + q_{sd}} + R T_0
  = \frac{3.09\cdot 36641.21 + 2.54\cdot 35690.66}{5.63} + 2478.82 = 38691.2\ \mathrm{J\,mol^{-1}}$$

and 18278.8 J mol⁻¹ for N₂ (15800 + 2478.82), both with his R = 8.314 J mol⁻¹ K⁻¹. The numbers of his inputs are used as they are:
38691.18 and 18278.82 (base case), 38690.99 and 19002.33 (Mocca.jl input of the breakthrough), 38694.55 and 18298.96
(pilot). They differ from the `Energy` of the affinity laws of Section 1 by up to 520 J mol⁻¹ for CO₂, which the
reader allows (a given `HeatOfAdsorption` is the heat of the energy balance).

## 3. Mass-transfer coefficient

His inputs give the pore-diffusion prefactor $k_0 = 15\,\varepsilon_p D_p/r_p^2$ (`PoreLDFRate`), 28.0 s⁻¹ for the
base case (ε_p = 0.35, D_p = D_m/τ = 1.6×10⁻⁵/3 m² s⁻¹, r_p = 1 mm) and 25.397 s⁻¹ for the pilot, and his code
evaluates

$$k_i = k_0\,\frac{c_i}{\rho_s\, q_i^*}$$

at the local state. RUPTURA has one constant `MassTransferCoefficient` per component, which the runs take at the feed
(15% CO₂, 298.15 K, and the pressure of the adsorption phase):

| Run | P / Pa | q*(CO₂) / mol kg⁻¹ | q*(N₂) / mol kg⁻¹ | k(CO₂) / s⁻¹ | k(N₂) / s⁻¹ |
|---|---|---|---|---|---|
| Haghpanah base case | 10⁵ | 3.434 | 0.0198 | 0.04367 | 42.83 |
| Haghpanah breakthrough | 10⁵ | 3.432 | 0.0199 | 0.04368 | 42.74 |
| Pilot breakthrough | 10⁵ | 3.317 | 0.0194 | 0.03961 | 38.44 |
| Pilot runs 1, 6, 7 | 1.5×10⁵ | 3.572 | 0.0198 | 0.05517 | 56.36 |

In the limit of low coverage the expression gives 0.0035 s⁻¹ for CO₂ in the base case, about a twelfth of the value at
the feed, so the constant coefficient is too fast in the evacuated bed. The rate study of the README brackets it.

```python
p_co2, p_n2 = 0.15 * 1.0e5, 0.85 * 1.0e5
b, d, b_n2 = 9.1624e-4, 1.8985e-5, 5.9117e-7                # 1/Pa at T0, Section 1
q_co2 = 3.09 * b * p_co2 / (1 + b * p_co2 + b_n2 * p_n2) + 2.54 * d * p_co2 / (1 + d * p_co2)   # 3.434 mol/kg
k_co2 = 28.0 * p_co2 / (R * T0) / (1130.0 * q_co2)          # 0.04367 1/s
```

## 4. Bed and flow

Base case: L = 1 m, inner diameter 0.289 m, outer 0.324 m, ε = 0.37, d_p = 2 mm, ρ_s = 1130 kg m⁻³, interstitial feed
velocity 1 m s⁻¹, μ = 1.72×10⁻⁵ Pa s. Axial dispersion as one constant for every component,

$$D_L = 0.7\,D_m + 0.5\,v_0 d_p = 0.7\cdot 1.6\times10^{-5} + 0.5\cdot 1\cdot 0.002 = 1.0112\times10^{-3}\ \mathrm{m^2\,s^{-1}}$$

Pilot: L = 0.867 m, inner diameter 0.300 m, outer 0.340 m, ε = 0.428, d_p = 2.1 mm, 41 kg of adsorbent per column,
D_L = 1.0×10⁻³ m² s⁻¹.

$$\rho_s = \frac{m}{A L (1-\varepsilon)} = \frac{41}{0.070686\cdot 0.867\cdot 0.572} = 1169.60\ \mathrm{kg\,m^{-3}}$$

The feed of the pilot is 1000 standard L min⁻¹ (273.15 K, 101325 Pa), which his reconstruction takes to 298.15 K and
the pressure of the phase:

$$v = \frac{Q_\mathrm{std}}{\varepsilon A}\,\frac{T}{T_\mathrm{std}}\,\frac{P_\mathrm{std}}{P}
  = \frac{(1/60)\,\mathrm{m^3\,s^{-1}}}{0.428\cdot 0.070686}\cdot\frac{298.15}{273.15}\cdot\frac{101325}{P}$$

which is 0.40619 m s⁻¹ at 1.5×10⁵ Pa (cycles) and 0.60929 m s⁻¹ at 10⁵ Pa (breakthrough). A `Velocity` port takes
this interstitial velocity together with the pressure of its gas, so the molar feed is $\varepsilon v P/(R T)$ per
unit cross-section, as in his inputs.

```python
area = math.pi * 0.3**2 / 4                                  # 0.070686 m2
rho_s = 41.0 / (area * 0.867 * (1 - 0.428))                  # 1169.60 kg/m3
v = (1.0 / 60.0) / (0.428 * area) * 298.15 / 273.15 * 101325.0 / 1.5e5   # 0.40619 m/s
```

## 5. Energy balance

- Gas: 30.7 J mol⁻¹ K⁻¹ for CO₂ and N₂ (`GasHeatCapacity`, molar, at constant pressure); helium 20.8.
- Solid 1070 J kg⁻¹ K⁻¹; wall 502 J kg⁻¹ K⁻¹, 7800 kg m⁻³, 16 W m⁻¹ K⁻¹.
- Axial conduction: the articles give $K_z$ per unit bed cross-section, 0.09 W m⁻¹ K⁻¹ (base case) and
  0.0903 W m⁻¹ K⁻¹ (pilot, Mocca.jl input). The gas balance of this code holds
  $\varepsilon\,\lambda\,\partial^2 T/\partial z^2$ per unit bed volume, so `gasThermalConductivity` is
  $\lambda = K_z/\varepsilon$: 0.24324 (base case), 0.24405 (breakthrough), 0.21098 W m⁻¹ K⁻¹ (pilot).
- Wall: 8.6 W m⁻² K⁻¹ inside and 2.5 W m⁻² K⁻¹ outside in the base case; none in the breakthroughs and the pilot
  runs, which his reconstruction takes as adiabatic.
- Gas and solid: 1000 W m⁻² K⁻¹ in place of a common temperature. With the area of the particles per bed volume,
  $6(1-\varepsilon)/d_p$ = 1890 m⁻¹, the solid follows the gas within
  $(1-\varepsilon)\rho_s c_s/(h a)$ = 0.4 s.

## 6. Pressure ramps

Base case: the pressure of the open end follows $P_\mathrm{end} + (P_\mathrm{start} - P_\mathrm{end})\,e^{-0.5\,t}$,
an `Exponential` ramp with `TimeConstant` 1/0.5 = 2 s towards 10⁵, 2×10⁴, and 10⁴ Pa.

Pilot: his blowdown and evacuation ramps are tables of 41 points of

$$P(t) = P_\mathrm{end} + (P_\mathrm{start} - P_\mathrm{end})\,\frac{e^{-t/\tau} - E}{1 - E},\qquad E = e^{-t_\mathrm{phase}/\tau}$$

with τ = 25 s over 150 s and τ = 100 s over 310 s, which reach $P_\mathrm{end}$ at the end of the phase. That is the
exponential ramp of this code towards the lower pressure

$$P_\mathrm{target} = P_\mathrm{end} - (P_\mathrm{start} - P_\mathrm{end})\,\frac{E}{1 - E}$$

| Run | Blowdown: P_end, P_target / Pa | Evacuation: P_end, P_target / Pa |
|---|---|---|
| 1 | 7000, 6644.66 | 2500, 2287.72 |
| 6 | 7100, 6744.91 | 2300, 2073.56 |
| 7 | 5600, 5241.18 | 2200, 2039.61 |

The ramp of this code starts from the pressure of the end cell when the phase begins, not from the nominal
$P_\mathrm{start}$. The feed pressurization of run 1 is a `Linear` ramp over its 20 s.

```python
E = math.exp(-150.0 / 25.0)
target = 7000.0 - (1.5e5 - 7000.0) * E / (1 - E)             # 6644.66 Pa
```

## 7. Performance from `phases.data`

`phases.data` gives, per phase and component, the amounts that entered and left at z = 0 and z = L in mol per m² of
column cross-section (two columns: one file per column, in `A/` and `B/`). For the last cycle:

$$Y = \frac{n^\mathrm{out}_{0,\mathrm{CO_2}}}{\sum_j n^\mathrm{out}_{0,j}}\ \text{(evacuation)},\qquad
  R = \frac{n^\mathrm{out}_{0,\mathrm{CO_2}}\ \text{(evacuation)}}{n^\mathrm{in}_{0,\mathrm{CO_2}}\ \text{(all phases)}},\qquad
  \mathrm{Pr} = \frac{n^\mathrm{out}_{0,\mathrm{CO_2}}}{(1-\varepsilon)\rho_s L\, N_\mathrm{col}\, t_\mathrm{cycle}}$$

Amounts in mol follow with the cross-section: 0.065597 m² (base case), 0.070686 m² (pilot). Part II gives the
productivity in kg of CO₂ per tonne of adsorbent and hour: Pr [mol kg⁻¹ s⁻¹] × 0.04401 × 1000 × 3600. The cycle time
is 100 s (base case), 540 s (run 1), and 1040 s for both columns of runs 6 and 7.
