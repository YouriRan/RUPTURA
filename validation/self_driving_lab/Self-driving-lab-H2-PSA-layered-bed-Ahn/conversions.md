# Unit conversions: the layered two-bed H2 PSA of Ahn et al. (2012) in RUPTURA

References: S. Ahn, Y.-W. You, D.-G. Lee, K.-H. Kim, M. Oh, C.-H. Lee, Chem. Eng. Sci. 68 (2012) 413–423
(`ahn_2012_ces_68_413.pdf`; feed, bed, cycle, isotherms, kinetics, experiments); J. Yang, C.-H. Lee, AIChE J. 44 (1998)
1325–1334 (`yang_lee_1998_aiche_44_1325.pdf`; the same adsorbents: their properties and measured isotherms);
H. Ahn et al., Adsorption 5 (1999) 419–433 (`ahn_1999_adsorption_5_419.pdf`; the same two-bed unit on coke-oven gas).
RUPTURA works in SI units: Pa, K, m, s, mol, kg. The code below is that of `generate.py` and of
`ruptura/selfdriving/psa.py`.

```python
R = 8.31446261815324   # J/(mol K)
```

## 1. Feed flow to velocity

The paper gives the feed in standard litres per minute (SLPM), without the reference state. 293.15 K and 1 atm are
taken: with them the CO₂ front of the breakthrough experiment arrives on time (section 4); with 273.15 K it arrives
8 % early.

$$\dot n = \frac{p_\mathrm{STP}\,\dot V_\mathrm{STP}}{R\,T_\mathrm{STP}},\qquad
v = \frac{\dot n\,R\,T}{P\,\varepsilon\,\pi D^2/4}$$

$v$ is the interstitial velocity in the activated-carbon layer at the feed end ($\varepsilon$ = 0.433, $D$ = 3.5 cm),
RUPTURA's feed velocity.

```python
n = 101325.0 * 5.0e-3 / 60.0 / (R * 293.15)                      # 5 SLPM -> 3.464e-3 mol/s
v = n * R * 298.15 / (6.5e5 * 0.433 * 3.141592653589793 * 0.035 ** 2 / 4)   # 0.03171 m/s at 6.5 bar
```

| Adsorption pressure / bar | 5 | 6.5 | 8 |
|---|---|---|---|
| $v$ at 5 SLPM / m s⁻¹ | 0.04123 | 0.03171 | 0.02577 |

## 2. Isotherms (Table 2 of Ahn et al.)

The loading ratio correlation of the paper is the extended Langmuir isotherm,

$$q_i = \frac{q_{m,i} B_i P_i}{1 + \sum_j B_j P_j},\qquad q_m = k_1 - k_2 T,\qquad B = k_3 e^{k_4/T}$$

with $k_1$ in mol kg⁻¹, $k_2$ in mol kg⁻¹ K⁻¹, $k_3$ in bar⁻¹, and $k_4$ in K. In RUPTURA: `MixturePredictionMethod`
`SCI` on a `Langmuir` site per component (the first of its two sites; the second is the gas in the pellet pores,
section 3), $q = q_m b p/(1 + \sum b_j p_j)$ with $p$ in Pa, a `Linear` law for $q_m$,
and an uncentred `VantHoff` law for $b$.

```python
q_m = {"Value": k1 - k2 * 298.15, "Law": "Linear", "Slope": -k2, "ReferenceTemperature": 298.15}   # mol/kg
b = {"Value": k3 / 1.0e5, "Law": "VantHoff", "Energy": k4 * R}                                     # 1/Pa, J/mol
```

- **Sign of $k_2$.** The paper prints $q_m = k_1 + k_2 T$ with positive $k_2$. With the plus sign, CO₂ on the carbon
  would hold 12 mol kg⁻¹ at 1 bar and 293 K; with the minus sign, 2.1 mol kg⁻¹. The measured isotherms of the same
  adsorbents (Yang and Lee, Fig. 3, 293.15 K) confirm the minus sign: at 10 atm they read about 6 (CO₂), 3.7 (CH₄),
  2.7 (CO), 0.8 (N₂), and 0.4 (H₂) mmol g⁻¹ on the carbon and 4.5, 1.8, 1.6, 1.4, and 0.15 on the zeolite, against
  6.4, 4.8, 3.5, 0.9, 0.4 and 4.4, 1.6, 2.0, 1.5, 0.13 from Table 2 with $q_m = k_1 - k_2 T$ (printed by
  `generate.py`).
- **Mixture method.** `SCI` gives the equation above (checked for the feed at 6.5 bar and 298.15 K on the carbon: the
  five loadings agree with the formula to five digits). `EI` and `SEI` are size-dependent explicit isotherms; with
  them the product held 6 % N₂ instead of 2 %.
- **No exponent.** The earlier papers of the group (Yang and Lee; Ahn et al. 1999) write the correlation with an
  exponent on the pressure, $n = k_5 + k_6/T$; Table 2 of Ahn et al. (2012) and their Eq. 7 have none. With the
  exponents of the same adsorbents (Jee et al., Ind. Eng. Chem. Res. 40 (2001) 868, as tabulated in
  doi:10.3303/CET23100048), CO₂ breaks through the bed of section 4 at 930 s instead of 1000 s (measured 1035 s) and
  N₂ at 340 s instead of 360 s (measured 479 s); the isotherm stays as printed.
- **Heats of adsorption.** Table 2 heads them J mol⁻¹; they are taken as cal mol⁻¹ (× 4.184): 5240 for CO₂ on the
  carbon is 21.9 kJ mol⁻¹ and 9330 on the zeolite 39.0 kJ mol⁻¹, the usual values, and the paper reports a rise of
  55 K at the CO₂ front in the zeolite, which 9.3 kJ mol⁻¹ could not give.

## 3. Bed and adsorbents

| | Activated carbon (Calgon PCB) | Zeolite 5A (W.R. Grace) | Source |
|---|---|---|---|
| Pellet density / kg m⁻³ | 850 | 1160 | Yang and Lee, Table 1 |
| External void fraction | 0.433 | 0.357 | Yang and Lee, Table 1 |
| Mesh, diameter / mm | 6–16, 1.19–3.36 (mean 2.28) | 4–8, 2.38–4.76 (mean 3.57) | Yang and Lee, Table 1 |
| Heat capacity / J kg⁻¹ K⁻¹ | 0.25 cal g⁻¹ K⁻¹ = 1046 | 0.22 cal g⁻¹ K⁻¹ = 920 | Yang and Lee, Table 1 |
| Total void fraction | 0.78 | 0.77 | Yang and Lee, Table 1 |
| Share of the bed length | 0.7 | 0.3 | Ahn et al., Section 2 |

Bed: 100 cm long, 3.5 cm inside diameter, wall of 2.67 mm (Ahn et al.); heat capacity of the wall 0.12 cal g⁻¹ K⁻¹ =
502 J kg⁻¹ K⁻¹ (Yang and Lee). The mass balance of RUPTURA holds the gas in the external void fraction
(`ColumnVoidFraction`) with the pellet density (`ParticleDensity`). A bed holds
$\pi D^2/4 \times [0.7 \times 0.567 \times 850 + 0.3 \times 0.643 \times 1160]$ = 0.540 kg of adsorbent.

**Gas in the pellet pores.** The isotherms hold the adsorbed gas, and the external void fraction the gas between the
pellets. The pellets hold gas in their pores as well, $\varepsilon_p = (\varepsilon_t - \varepsilon)/(1 - \varepsilon)$
of their volume: 0.61 for the carbon and 0.64 for the zeolite. For H₂ that is as much as the gas between the pellets
(per bed: 0.35 L in the pores, 0.39 L between the pellets), and it leaves with the blowdown. RUPTURA has
no pellet porosity, so the pore gas is a second site of every component, linear in its partial pressure,

$$q_{\mathrm{pore},i} = \frac{\varepsilon_p}{\rho_p}\,\frac{p_i}{R T}$$

written as a `Langmuir` site of 10⁶ mol kg⁻¹ ($b p < 10^{-6}$) whose capacity falls linearly with temperature, which
is $1/T$ to first order (1 % off at 30 K from 298.15 K; the laws of RUPTURA have no $1/T$ for a capacity).

```python
eps_p = (eps_t - eps) / (1 - eps)                       # 0.612 (carbon), 0.642 (zeolite)
K = eps_p / (rho_p * R * 298.15)                        # 2.90e-7 and 2.23e-7 mol/(kg Pa)
site = {"Type": "Langmuir", "Parameters": [
    {"Value": 1.0e6, "Law": "Linear", "Slope": -1.0e6 / 298.15, "ReferenceTemperature": 298.15}, K / 1.0e6]}
```

The pore gas follows the linear driving force of its component, and RUPTURA releases the heat of adsorption of the
component for it, which the pore gas does not have: an estimated 2 to 3 K on the temperature swing of a cycle. In the
breakthrough experiment of section 4 the pore gas delays N₂ from 370 to 400 s and CO₂ from 1000 to 1020 s; in the
cycle of Run 8 it lowers the recovery by 4 points.

RUPTURA has one heat capacity for the solids of a column: the mass-weighted mean of the two layers, 996 J kg⁻¹ K⁻¹
at 7:3; the robot takes it again for every layer share.

## 4. What the papers do not give

Three inputs are set from the breakthrough experiment of Figs. 2(c) and 3 of Ahn et al. (layered bed 7:3, 6.5 bar,
5 SLPM, bed at 24 to 26 °C): the temperature at 10, 50, and 80 cm from the feed end, read from the markers of
Fig. 3, and the mole fractions at the outlet (section 7).

| | 10 cm | 50 cm | 80 cm | CO₂ at the outlet, 25 % |
|---|---|---|---|---|
| Measured rise and time of the peak | +22.3 K at 116 s | +20.5 K at 459 s | +55.8 K at 774 s | about 1035 s |
| RUPTURA, `bed.json` | +27.5 K at 90 s | +23.3 K at 420 s | +56.8 K at 770 s | 1020 s |
| RUPTURA, litres at 273.15 K | +27.7 K at 85 s | +23.5 K at 390 s | +57.0 K at 715 s | 940 s |
| RUPTURA, bed-to-wall 38.5 W m⁻² K⁻¹ | +31.8 K at 95 s | +26.9 K at 405 s | +65.2 K at 755 s | 995 s |
| Measured rise at 1900 s | +1.6 K | +8.9 K | +16.9 K | |
| RUPTURA, `bed.json` (wall-to-ambient 14.2 W m⁻² K⁻¹) | +1.8 K | +6.1 K | +20.5 K | |
| RUPTURA, wall-to-ambient 25 W m⁻² K⁻¹ | +0.7 K | +3.0 K | +12.6 K | |

| Quantity | Value | Reason |
|---|---|---|
| Standard litre | 293.15 K, 1 atm | not stated; the fronts of the table above |
| Bed-to-wall heat-transfer coefficient | 65 W m⁻² K⁻¹ | not given; the peak temperatures of the table above |
| Wall-to-ambient coefficient | 14.2 W m⁻² K⁻¹ | not given; the temperatures at 1900 s of the table above |
| Gas-to-solid coefficient | 500 W m⁻² K⁻¹ | the paper has gas and adsorbent at one temperature |
| Wall density | 7830 kg m⁻³ | stainless steel |
| Gas viscosity, conductivity | 1.5×10⁻⁵ Pa s, 0.06 W m⁻¹ K⁻¹ | coal gas at 298 K |
| Molecular diffusivity | 6.5×10⁻⁵ m² s⁻¹ at 1 bar | H₂ in CO₂, for the dispersion below |

The simulated bed starts filled with helium, the measured one with H₂.

**Axial dispersion.** The paper takes the Wakao equation, $D_L = 20 D_m/\varepsilon + u R_p$, at the adsorption
pressure for all phases: 5.0×10⁻⁴ m² s⁻¹ in the carbon. With it the CO + N₂ front of the breakthrough experiment
leaves the bed between 305 s (2 %) and 445 s (18 %); the measured one rises from 1 % to 18 % between 465 and 496 s.
`bed.json` takes the correlation of Edwards and Richardson (Chem. Eng. Sci. 23 (1968) 109) for gases in packed beds,
with the interstitial velocity $u$ of the feed and the pellet diameter $d_p$, also one value for all phases:

$$D_L = 0.73\,D_m + \frac{0.5\,u\,d_p}{1 + 9.7\,D_m/(u\,d_p)}$$

```python
D_m = 6.5e-5 * 1.0e5 / 6.5e5                                # m2/s at 6.5 bar
D_L = 0.73 * D_m + 0.5 * u * d_p / (1 + 9.7 * D_m / (u * d_p))   # 2.3e-5 m2/s (carbon), 4.8e-5 m2/s (zeolite)
```

With it the front leaves between 360 and 430 s. In the cycle of Run 8, a tenth of the Wakao value raises the purity
by 2.5 points.

**What stays off.** CO + N₂ reaches 10 % at the outlet at 400 s, against 479 s measured, and its plateau is 0.25 to
0.30, against 0.21 measured (0.27 in the model of the paper, which has the front on time with the same Table 2; what
differs in it could not be found from the paper).

**Temperatures of the cycle.** Fig. 7 of Ahn et al. shows the bed temperatures of Run 8 at its cyclic steady state
(read by eye from the figure, good to 1 K). The bed-to-wall coefficient that fits the breakthrough peaks gives too
large a swing in the carbon layer; four times the coefficient fits 10 cm and misses 50 cm. Purity and recovery of the
run change little with it, so the coefficient of the breakthrough experiment stays.

| Bed-to-wall coefficient / W m⁻² K⁻¹ | 10 cm / °C | 50 cm / °C | 80 cm / °C | Purity | Recovery |
|---|---|---|---|---|---|
| Measured (Fig. 7; Fig. 9) | 17.5 to 31 | 22.5 to 35 | 23.5 to 28.5 | 0.984 | 0.596 |
| 65 (`bed.json`) | 12.7 to 36.9 | 21.2 to 36.9 | 23.4 to 28.9 | 0.959 | 0.711 |
| 130 | 15.0 to 33.9 | 22.8 to 33.1 | 23.9 to 27.8 | 0.965 | 0.701 |
| 260 | 18.0 to 32.2 | 23.2 to 30.7 | 24.0 to 27.2 | 0.967 | 0.698 |

## 5. Cycle

Fig. 1(a) of Ahn et al.: feed pressurization 15 s, adsorption 200 s, depressurizing pressure equalization 10 s,
blowdown 15 s, purge 200 s, pressurizing pressure equalization 10 s; the two beds are half a cycle apart. On the robot
(`ruptura.selfdriving.LayeredTwoBedPressureSwingCycle`): pressurization of one bed and blowdown of the other over the
ramp time (15 s at 6.5 bar: `reference_ramp_time` = 15 × 9 / ((P_H − P_L)/P_L) = 24.9 s), adsorption and purge for
the adsorption time, and an equalization through a valve until the receiving bed has risen by half of P_H − P_L
(`equalization` = 0.5), at most for the ramp time. The blowdown goes to the atmosphere, 101325 Pa.

**P/F ratio.** The paper does not define it. It is taken as the purge gas over the H₂ fed in pressurization and
adsorption: the measured recovery, on all H₂ fed, falls by 0.98 per unit of P/F (69.4, 59.6, 49.8 % at 0.1, 0.2,
0.3), as it must when the purge is counted against that H₂; counted against the whole feed (38 % H₂), it would fall
by 2.6. The robot's purge-to-feed ratio $G$ is per mole of feed of the adsorption, so that

```python
G = 0.38 * P_over_F * fed          # fed: H2 fed in pressurization and adsorption over that of the adsorption
```

`fed` follows from a run (1.21 at 5 bar, 1.30 at 6.5 bar, 1.38 at 8 bar): `paper_setups` of `analysis.ipynb` starts
from 1.3 and runs the cases again with the value found until it changes by less than 1 %.

```python
# per m2 of bed and cycle of both beds: H2 fed = net product / recovery
fed = (productivity * cycle_time / recovery * 2 * sum((1 - eps_k) * rho_k * L_k)) \
    / (2 * v * eps * P_H / (R * 298.15) * 0.38 * t_ads)
```

## 6. KPIs

As in `ruptura.selfdriving.psa`: the product is what reaches the tank (net through the product ends), the recovery is
the product H₂ over the H₂ fed in adsorption and pressurization, and the productivity is the product H₂ per kg of the
adsorbent of both beds and second of the cycle. The paper reports no productivity; for its runs it follows from the
feed, the recovery, and the cycle: at 5 SLPM, 0.38 × 3.464 mmol s⁻¹ of H₂ enter one bed for 200 of 450 s (plus the
pressurization), on 2 × 0.540 kg.

## 7. Reference values

`digitize_figure9.py` reads the markers (measured purity and recovery) and the vertices of the model lines of Fig. 9
from the vector graphics, with the axes calibrated on their tick labels, and writes them as fractions;
`digitize_figure3.py` does the same for the temperatures of Fig. 3. Fig. 2 is a raster image: `digitize_figure2c.py`
holds the positions of markers of panel (c) read by eye (good to about 5 s and 0.5 % of concentration) and converts
them with the axes. `reference_digitized/table3_carbon_ratio.csv` is Table 3 of the paper (its simulation of the
carbon ratio), typed in.
