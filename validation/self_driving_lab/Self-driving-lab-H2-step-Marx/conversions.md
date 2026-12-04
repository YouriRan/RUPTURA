# Unit conversions: the experiments of Marx et al. (2014) as a purification step

Reference: D. Marx, L. Joss, N. Casas, J. Schell, M. Mazzotti, Adsorption 20 (2014) 493
(`../../3.3.1_energy_balance_marx_ternary/marx2/s10450-013-9593-5-1.pdf`). The conversions of the validated inputs
(isotherms, porosity, heat transfer) are in `../../3.3.1_energy_balance_marx_ternary/marx2/conversions.md`.
RUPTURA works in SI units: Pa, K, m, s, mol, kg. The code below is that of `ruptura/selfdriving/step.py`.

## 1. Flow to velocity

Table 2 of the paper gives the volume flow $Q$ at column conditions. RUPTURA's `ColumnEntranceVelocity` is the
interstitial velocity in the total porosity $\varepsilon_t$ = 0.742096 of the column of $D$ = 25 mm:

$$v = \frac{Q}{\varepsilon_t\,\pi D^2/4}$$

```python
v = 1.0e-5 / (0.742096 * 3.141592653589793 * 0.025 ** 2 / 4)   # 0.02745 m/s
```

| $Q$ / m³ s⁻¹ | 1×10⁻⁵ | 2×10⁻⁵ | 3×10⁻⁵ |
|---|---|---|---|
| $v$ / m s⁻¹ | 0.02745 | 0.05490 | 0.08236 |

The search takes $v$ between 0.0274 and 0.0824 m/s. Pressures: 1 bar = 10⁵ Pa (1, 5, 10, and 20 bar).

## 2. Column at a given sorbent mass

The column of the paper is $L_0$ = 1.2 m long. At another length it keeps its sorbent mass and wall thickness:

$$D = D_0\sqrt{L_0/L},\qquad D_\mathrm{outer} = D + (D_{\mathrm{outer},0} - D_0)$$

## 3. Coefficients that follow the setup

Marx et al. give three coefficients per experiment. The robot scales those of its base input (T15 or T3), so that at
the conditions of an experiment it writes the input of that experiment:

- $k_{\mathrm{CO_2}}$ (Table 6): 0.11 and 0.15 s⁻¹ at 298 and 318 K for the 40/30/30 feed, 0.04 and 0.07 s⁻¹ for the
  15/80/5 feed; linear in $T$ between them.
- Bed-to-wall coefficient (Eq. 3): $h_L \propto Re_0^{0.32}\,e^{-6 d_p/D}/D$, with $Re_0 \propto P v/T$.
- Gas-to-solid coefficient (Wakao, Kaguei, and Funazkri): $Nu = 2 + 1.1\,Pr^{1/3}Re^{0.6}$, with $Re \propto P v/T$ and
  $Pr = (C_g/\bar M)\,\mu/\lambda$ of the feed ($C_g$ = 29.51 J mol⁻¹ K⁻¹, $\mu$ = 1.92×10⁻⁵ Pa s, $\lambda$ = 0.028
  W m⁻¹ K⁻¹).

```python
ratio = (P / T * v) / (P_0 / T_0 * v_0)                                      # Re / Re_0
h_wall = h_wall_0 * ratio ** 0.32 * exp(-6 * d_p * (1 / D - 1 / D_0)) * D_0 / D
h_solid = h_solid_0 * (2 + 1.1 * Pr ** (1 / 3) * (Re_0 * ratio) ** 0.6) / (2 + 1.1 * Pr ** (1 / 3) * Re_0 ** 0.6)
```

## 4. KPIs

RUPTURA's phase record holds what entered at $z = 0$ and left at $z = L$ per component, $N_{F,j}$ and $N_{P,j}$, in
mol per m² of column cross-section; the sorbent per cross-section is $(1-\varepsilon_t)\rho_s L$ in kg m⁻², with
$\rho_s$ = 1946.46 kg m⁻³.

$$\mathrm{purity} = \frac{N_{P,\mathrm{H_2}}}{N_{P,\mathrm{H_2}} + N_{P,\mathrm{N_2}} + N_{P,\mathrm{CO_2}}},\qquad
R = \frac{N_{P,\mathrm{H_2}}}{N_{F,\mathrm{H_2}}},\qquad
P_\mathrm{r} = \frac{N_{P,\mathrm{H_2}}}{(1-\varepsilon_t)\rho_s L\,t_\mathrm{ads}}$$

The helium that fills the column at the start is left out of the purity. The productivity is in mol kg⁻¹ s⁻¹;
1 mmol kg⁻¹ s⁻¹ = 10⁻³ mol kg⁻¹ s⁻¹.
