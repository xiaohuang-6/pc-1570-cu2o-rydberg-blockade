# Certified Analytical and Numerical Proofs for `PC-1570`

**Problem:** Single-photon Rydberg-polariton blockade in cuprous oxide ($\mathrm{Cu}_2\mathrm{O}$) microcavities (`PC-001570`).
**Scope:** Strictly a **partial result**. An experimental demonstration of $g^{(2)}(0) < 1$ from the $\mathrm{Cu}_2\mathrm{O}$ Rydberg-polariton channel with verified Rydberg-interaction attribution at mean occupation $\bar{n} \le 1$ remains strictly **open** and requires new measurements. This document presents five certified analytical/numerical theorems (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb intervals, `mpmath 1.4.1` 80-dps), an independent zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`), and a dynamic primary-source printed-PDF audit (`scripts/audit_literature.py`).

---

## Theorem 1 — Dissipative Polariton Rabi Splitting, $\beta_n$ Jacobian, and Rydberg-vs-Pauli Scaling

**Source script:** `scripts/prove_theorem_1.py` $\to$ `data/results_t1.json`.
**Primary equations:** Makhonin et al. (`arXiv:2401.02868v2`), Eqs. (S7)–(S20), (S22)–(S26), Fig. 3b, Fig. S11.

### 1.1 Exact Transmission Doublet Splitting and Spectral-vs-EP Threshold

For zero Fano asymmetry ($Q_n = 0$) and resonant bare modes, Eq. (S7) has transmission denominator (setting $x = \Delta_n^2 \ge 0$):
$$|D(x)|^2 = \left(\frac{\kappa}{2} + \frac{G_n^2 \gamma_n/2}{\gamma_n^2/4 + x}\right)^2 + x\left(1 - \frac{G_n^2}{\gamma_n^2/4 + x}\right)^2.$$
SymPy differentiation gives
$$\frac{d|D|^2}{dx} = \frac{16 x^2 + 8 \gamma_n^2 x + \gamma_n^4 - 8 G_n^2 \gamma_n(\kappa + \gamma_n) - 16 G_n^4}{(\gamma_n^2 + 4x)^2}.$$
Setting $x = (\Omega_n/2)^2 = G_n \Lambda_n - \gamma_n^2/4$ with $\Lambda_n = \sqrt{\frac{1}{2}\gamma_n(\kappa + \gamma_n) + G_n^2}$ annihilates the numerator identically (`stationarity_res_zero = "0"`, `num_factor_zero = "0"`, 80-dps Arb residual $4.55\times 10^{-80}$ at $G=0.5$, $\kappa=1.8$, $\gamma=0.05\,\mathrm{meV}$), confirming Eq. (S8):
$$\Omega_n = 2\sqrt{G_n \Lambda_n - \tfrac{1}{4}\gamma_n^2}.$$

The transmission doublet collapses ($\Omega_n = 0$) at the exact critical coupling obtained from $G_n^4 + \frac{1}{2}\gamma_n(\kappa+\gamma_n)G_n^2 - \frac{1}{16}\gamma_n^4 = 0$:
$$G_n^{\mathrm{crit}}(\kappa,\gamma_n) = \frac{1}{2}\sqrt{\gamma_n\left(\sqrt{\gamma_n^2 + (\kappa+\gamma_n)^2} - (\kappa+\gamma_n)\right)}.$$
This differs strictly from the non-Hermitian Hamiltonian exceptional point $G_n^{\mathrm{EP}} = |\kappa - \gamma_n|/4$: at equal linewidths $\kappa = \gamma$, $G_n^{\mathrm{EP}} = 0$ whereas
$$G_n^{\mathrm{crit}}(\gamma,\gamma) = \frac{\sqrt{\sqrt{5}-2}}{2}\,\gamma \approx 0.2429341358783228\,\gamma$$
(80-dps Arb error $< 5\times 10^{-81}$).

### 1.2 Exact $\beta_n$ Jacobian and Audit of SI Eq. (S11)

Differentiating Eq. (S8) yields
$$\frac{\partial \Omega_n}{\partial G_n} = \frac{2(\Lambda_n^2 + G_n^2)}{\Omega_n \Lambda_n} = 2\eta_n, \qquad \frac{\partial \Omega_n}{\partial \gamma_n} = \frac{G_n(\tfrac{1}{2}\kappa + \gamma_n) - \gamma_n \Lambda_n}{\Omega_n \Lambda_n}.$$
- SymPy confirms `s11_dG_res_zero = "0"` and 80-dps finite difference confirms $|\partial_G \Omega_n - 2\eta_n| = 1.80\times 10^{-51}$. As $G_n \to \infty$ ($\varepsilon = 1/G_n$), $\eta_n = 1 - \frac{1}{8}\gamma_n\kappa \varepsilon^2 + \mathcal{O}(\varepsilon^4)$, while $\eta_n \to +\infty$ as $G_n \to G_n^{\mathrm{crit}+}$ (collapse amplification).
- By contrast, printed Eq. (S11) in `arXiv:2401.02868v2` writes $\partial_{\gamma_n}\Omega_n = 2G_n(\tfrac{1}{2}\kappa+\gamma_n)/(\Omega_n\Lambda_n)$, carrying both a **factor-of-2 error** and omitting $-\gamma_n/\Omega_n$. Our exact expression agrees with 80-dps finite difference to $1.13\times 10^{-50}$, whereas the printed term deviates by $0.8854$ ($>2\times$) at $(G,\kappa,\gamma)=(0.5, 1.8, 0.05)\,\mathrm{meV}$ (unused in Makhonin et al.'s blockade-only fit, which drops $d\gamma_n/d\rho$).

### 1.3 Pauli Blockade Integral, Bohr Radius Audit, and Scaling Slopes

1. **Wavefunction normalization & Gegenbauer integral:** SymPy confirms unit norm (`1`) for Eq. (S16) at $(n,l)=(2,1)$ and $(3,1)$. Direct 80-dps `mpmath` integration of Eq. (S20),
   $$f_n = \frac{9\cdot 2^{20} n^3}{10(n^2-1)^2}\int_0^\infty \frac{\xi^6 \bigl[C_{n-2}^{(2)}\!\bigl(\frac{\xi^2-1}{\xi^2+1}\bigr)\bigr]^4}{(1+\xi^2)^{12}}\,d\xi,$$
   reproduces `arXiv:2401.02868v2` Fig. S11(c) across the entire series: $f_n/n^4 = 70.2146$ ($n=3$), $93.8802$ ($n=4$), $108.668$ ($n=5$), $118.669$ ($n=6$), $125.854$ ($n=7$), $138.827$ ($n=10$), $148.908$ ($n=15$), $153.933$ ($n=20$), $156.941$ ($n=25$), and $158.942$ ($n=30$).
2. **Bohr radius audit (`AUD-04`):** From $a_0 = e^2/(8\pi\varepsilon_0\varepsilon_r \mathrm{Ry}^*)$ with $\varepsilon_r = 7.5$, the stated $a_0 = 0.83\,\mathrm{nm}$ implies $\mathrm{Ry}^* = 115.66\,\mathrm{meV}$, whereas $\mathrm{Cu}_2\mathrm{O}$ yellow-series values $\mathrm{Ry}^* \approx 86\text{–}97\,\mathrm{meV}$ give $a_0 = 1.116\text{–}0.990\,\mathrm{nm}$ (raising the Pauli volume $B_n V = f_n a_0^3$ by $2.43\times$ at $\mathrm{Ry}^*=86\,\mathrm{meV}$ or $1.99\times$ at $92\,\mathrm{meV}$).
3. **Power-law slopes** (with $G_n^{(0)} = 2.29\sqrt{(n^2-1)/n^5}\,\mathrm{meV}$ and $C_6 \propto n^{11}$):
   - Radiative linewidth $\gamma_n \propto n^{-3}$: bare $\beta_{\mathrm{Rydberg}}$ slope $= 5.557$ ($n=3\text{–}7$), $5.503$ ($n=15\text{–}25$) $\to n^{5.5}$.
   - Constant phonon/disorder floor $\gamma_0 = 50\,\mu\mathrm{eV}$: bare $\beta_{\mathrm{Rydberg}}$ slope $= 4.057$ ($n=3\text{–}7$), $4.003$ ($n=15\text{–}25$) $\to n^{4.0}$.
   - Pauli saturation: bare $\beta_{\mathrm{Pauli}}$ slope $= 3.240$ ($n=3\text{–}7$), $2.606$ ($n=15\text{–}25$) $\to n^{2.5}$.
   - Extrapolating Makhonin et al.'s fit $n^{4.4\pm 1.8}$ (90% CL) from $n=7$ to $n=25$ yields $(25/7)^{4.4} = 270.71$ (matching Ohadi et al. `~270` to $0.26\%$), with full 90% CL span $[27.4,\ 2676.8]$ ($97.8\times$).
4. **Dispersion peak of $n_2(\omega)$:** Differentiating $\delta/(\delta^2 + \gamma_n^2/4)$ locates extrema at $\delta = \pm\gamma_n/2$ with magnitude $1/\gamma_n$.

---

## Theorem 2 — Exact Lindblad Kerr Blockade with Pure Dephasing and Unconventional-Blockade Discriminator

**Source script:** `scripts/prove_theorem_2.py` $\to$ `data/results_t2.json`.

Using the explicit single-mode Kerr Lindblad master equation
$$H = \Delta a^\dagger a + \frac{U}{2} a^\dagger a^\dagger a a + F(a + a^\dagger), \qquad \mathcal{L}\rho = -i[H,\rho] + \kappa \mathcal{D}[a]\rho + 2\gamma_\phi \mathcal{D}[a^\dagger a]\rho,$$
where the optical coherence FWHM is $\Gamma_{\mathrm{tot}} = \kappa + 2\gamma_\phi$:

1. **Coherent weak-drive limit ($\gamma_\phi = 0$):** SymPy solves the truncated hierarchy to $\mathcal{O}(F^4)$ exactly, yielding
   $$g^{(2)}(0) = \frac{\Delta^2 + \kappa^2/4}{(\Delta + U/2)^2 + \kappa^2/4}$$
   (`kerr_g2_coh_residual_zero = "0"`). Thus:
   - Resonant ($\Delta = 0$): $g^{(2)}(0) = 1/(1 + (U/\kappa)^2)$, requiring $|U|/\kappa = 1.0$ for $g^{(2)}(0) = 0.5$ and $|U|/\kappa = 3.0$ for $g^{(2)}(0) = 0.1$. At the current $\mathrm{Cu}_2\mathrm{O}$ benchmark $U/\gamma \approx 10^{-3}$ (Ohadi et al. 2026), ideal resonant $g^{(2)}(0) = 0.99999900$, a $1000\times$ gap to the resonant $g^{(2)}(0) = 0.5$ threshold.
   - Optimal detuning: $\Delta^* = \frac{1}{4}\bigl(\sqrt{U^2 + 4\kappa^2} - U\bigr)$ gives $g^{(2)}_{\min}(0) = \bigl(\sqrt{(u/2)^2+1}-u/2\bigr)^2$ ($u = |U|/\kappa$), lowering the thresholds to $1/\sqrt{2} = 0.70711$ ($g^{(2)}=0.5$) and $2.84605$ ($g^{(2)}=0.1$). At $u = 10^{-3}$, $\Delta^* = +0.49975\,\kappa$ gives $g^{(2)}_{\min}(0) = 0.99900050$ (a $707.1\times$ gap to $g^{(2)}=0.5$, with single-photon transmission ratio $T(\Delta^*)/T(0) = 0.50025$).
2. **Pure-dephasing scaling ($\gamma_\phi > 0$):** Because $2\gamma_\phi \mathcal{D}[a^\dagger a]\rho$ commutes with $H_{\mathrm{Kerr}}$ and does not pump $|1\rangle \to |2\rangle$, the $U \to \infty$ limit vanishes identically for all detunings $\Delta$ (`dephasing_floor_zero_exact = true`, `kerr_g2_dephasing_floor_indep_of_D = true`). At resonance ($\Delta = 0$), the exact weak-drive Lindblad formula is
   $$g^{(2)}(0) = \frac{(\kappa + 2\gamma_\phi)\bigl(4 U^2(\kappa + \gamma_\phi) + 64\gamma_\phi^3 + 136\gamma_\phi^2\kappa + 66\gamma_\phi\kappa^2 + 9\kappa^3\bigr)}{\bigl(U^2 + (\kappa + 4\gamma_\phi)^2\bigr)\bigl(4U^2 + (3\kappa + 2\gamma_\phi)^2\bigr)}.$$
   In the **asymptotic large-$U$ tail only** ($|U| \gg \kappa, \gamma_\phi$; verified to $<10^{-4}$ relative error at $|U|/\kappa = 1000$), this simplifies to $g^{(2)}(0) \sim (\kappa + 2\gamma_\phi)(\kappa + \gamma_\phi)/U^2$ (`dephasing_asymp_exact = true`), with asymptotic penalty factor $\sqrt{(1 + 2\gamma_\phi/\kappa)(1 + \gamma_\phi/\kappa)}$. *(Revision-2 correction: scaling $U_0 = 1$ by that large-$U$ factor understates the finite-$U$ $g^{(2)}(0) = 0.5$ threshold.)* Solving the exact finite-$U$ equation at $\Delta = 0$ (verified against full Fock-truncated Lindblad matrix solves to $\le 8.05\times 10^{-9}$ and ISO C++17) yields:

| $\gamma_\phi/\kappa$ | Asymptotic factor $\sqrt{(1+2\gamma_\phi/\kappa)(1+\gamma_\phi/\kappa)}$ | Exact $|U|/\kappa$ at $g^{(2)}(0)=0.5$ | Asymptotic tail $\sqrt{2}\times\text{factor}$ | Exact $|U|/\kappa$ at $g^{(2)}(0)=0.1$ | Asymptotic tail $\sqrt{10}\times\text{factor}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `0.00` | `1.0000` | `1.0000` | `1.4142` | `3.0000` | `3.1623` |
| `0.10` | `1.1489` | `1.2353` | `1.6248` | `3.5207` | `3.6332` |
| `0.25` | `1.3693` | `1.5606` | `1.9365` | `4.2684` | `4.3301` |
| `0.50` | `1.7321` | `2.0645` | `2.4495` | `5.4644` | `5.4772` |
| `1.00` | `2.4495` | `3.0089` | `3.4641` | `7.7680` | `7.7460` |
| `2.00` | `3.8730` | `4.8115` | `5.4772` | `12.2446` | `12.2474` |
3. **Full numerical Lindblad verification:** Exact Fock-truncated matrix solves ($N_{\mathrm{cut}}=5$, $F/\kappa = 10^{-4}$) agree with the 80-dps analytic formula across five coherent and dephased regimes with maximum error $6.11\times 10^{-8}$. At $U/\kappa = 5$, $\Delta = 0$, $F/\kappa = 0.8$ (finite $\bar{n}$), exact Lindblad gives $g^{(2)}(0) = 0.18563340$ (cross-checked in ISO C++17).
4. **Two-mode unconventional photon blockade (UPB) discriminator:** Solving the coupled cavity–exciton weak-drive system ($G=2.0$, $\kappa=\gamma=1.0$, $\Delta_c=\Delta_x=\Delta_r$) reveals an exact destructive-interference zero $c_{20} = 0$ at $\Delta_{\mathrm{UPB}} = 0.25812$ and **sub-linewidth** $U_x^{\mathrm{UPB}} = 0.19420$ giving $g^{(2)}(0) = 1.13\times 10^{-29}$ (width $0.299$ where $g^{(2)} < 0.5$), while at the lower-polariton resonance $\Delta_r = -G$ the same parameters produce $g^{(2)}(0) = 0.93032$. This quantifies why $g^{(2)}(0) < 0.5$ alone does not prove conventional Rydberg blockade without detuning/polariton-resonance spectroscopy and $n$-scaling.
5. **GaAs fiber-cavity pulsed benchmark (`arXiv:1805.04020v2`):** Delteil et al. (2019) report $U_{\mathrm{LP}} = 13\pm 6\,\mu\mathrm{eV}$, $\kappa = 28\,\mu\mathrm{eV}$, $\gamma_x = 40\,\mu\mathrm{eV}$, $|c_x|^2 \approx 0.6$, $\tau_{\mathrm{LP}} = \hbar/\Gamma_p \approx 11\,\mathrm{ps}$ (total $\Gamma_p = 59.84\,\mu\mathrm{eV}$, consistent with Fig. 2b; homogeneous weighted width $0.4\kappa + 0.6\gamma_x = 35.2\,\mu\mathrm{eV}$), a $20\,\mu\mathrm{eV}$ monochromator prolonging pulses to $\tau_L \approx 3\tau_{\mathrm{LP}} = 33.0\,\mathrm{ps}$, and pulsed integrated correlations $\tilde{g}^{(2)}[0] = 0.95\pm 0.02$ at $\Delta = \hbar\omega_{L0} - E_{\mathrm{LP}} = -0.75\,\Gamma_p$ (with bunching $\tilde{g}^{(2)}[0] > 1$ at $\Delta = 0$ and $+0.5\,\Gamma_p$). *(Revision-1 retraction: our initial zero-detuning CW evaluation with an added $20\,\mu\mathrm{eV}$ cavity width, $0.9452$, is retracted because the monochromator sets the pulse width rather than cavity broadening, and the experiment sits at $\Delta = -0.75\,\Gamma_p$.)* Integrating the exact weak-drive pulsed single-mode Kerr equations in the rotating frame ($\Delta_{\mathrm{rot}} = E_{\mathrm{LP}} - \hbar\omega_{L0} = -\Delta$),
   $$\dot{c}_1 = -i\tilde{\Delta}\,c_1 - iF(t), \qquad \dot{c}_2 = -i(2\tilde{\Delta}+U)\,c_2 - i\sqrt{2}\,F(t)\,c_1, \qquad \tilde{\Delta} = (\Delta_{\mathrm{rot}} - i\Gamma_p/2)/\hbar,$$
   gives the exact integrated HBT correlation via $\delta c_2(t) = \sqrt{2}\,c_2(t) - c_1(t)^2$ and $I(t) = \int_t^\infty c_1^*(s)\,e^{-i\tilde{\Delta}(s-t)}\,ds$:
   $$\tilde{g}^{(2)}[0] = 1 + \frac{\frac{2\hbar}{\Gamma_p}\int |\delta c_2(t)|^2\,dt + 4\,\mathrm{Re}\int c_1^*(t)\,\delta c_2(t)\,I(t)\,dt}{\left(\int |c_1(t)|^2\,dt\right)^2},$$
   verified to $\tilde{g}^{(2)}[0] - 1 = 3.60\times 10^{-11}$ at $U = 0$ and to $6.01\times 10^{-5}$ against direct 2D quadrature of $G^{(2)}(t_1, t_2)$. At $\Gamma_p = 59.84\,\mu\mathrm{eV}$ and $U_{\mathrm{LP}} = 13\pm 6\,\mu\mathrm{eV}$:
   - With a Gaussian pulse of FWHM $\tau_L = 3\tau_{\mathrm{LP}} = 33.0\,\mathrm{ps}$: $\tilde{g}^{(2)}[0] = 0.8833$ (`[0.8378, 0.9340]` across $U_{\mathrm{LP}} = 19\text{–}7\,\mu\mathrm{eV}$) at $\Delta = -0.75\,\Gamma_p$ (minimum near $-0.75\,\Gamma_p$), $0.9852$ at $\Delta = 0$, and $1.1152$ at $\Delta = +0.5\,\Gamma_p$ (vs. CW $0.8230$, $0.9549$, $1.2402$).
   - With a transform-limited Gaussian pulse of spectral FWHM $20\,\mu\mathrm{eV}$ ($\tau_L = 4\ln 2\,\hbar / 20\,\mu\mathrm{eV} = 91.25\,\mathrm{ps}$): $\tilde{g}^{(2)}[0] = 0.9621$ (`[0.9487, 0.9779]`, bracketing $0.95\pm 0.02$) at $\Delta = -0.75\,\Gamma_p$, $0.9849$ at $\Delta = 0$, and $1.0812$ at $\Delta = +0.5\,\Gamma_p$.
   - Sensitivity with the homogeneous width $\Gamma_p = 35.2\,\mu\mathrm{eV}$ ($\tau_L = 3\tau_{\mathrm{LP}} = 56.10\,\mathrm{ps}$, $U_{\mathrm{LP}}=13\,\mu\mathrm{eV}$): $\tilde{g}^{(2)}[0] = 0.8162$ at $-0.75\,\Gamma_p$, $0.9585$ at $0$, and $1.1916$ at $+0.5\,\Gamma_p$.
   Thus the pulsed single-mode Kerr model reproduces the red-detuned antibunching and blue-detuned bunching sign (with quantitative amplitude sensitive to the unreported temporal pulse shape/chirp), while predicting $\tilde{g}^{(2)}[0] < 1$ at $\Delta = 0$ — confirming Delteil et al.'s attribution of the observed $\Delta = 0$ bunching ($>1$) to an external thermal localized-exciton bath outside the pure Kerr Hamiltonian.

---

## Theorem 3 — Finite-Volume Blockade Integral, Exciton-Size Wall, and $(n, V_{\mathrm{mode}}, \gamma)$ Feasibility Atlas

**Source script:** `scripts/prove_theorem_3.py` $\to$ `data/results_t3.json`.

### 3.1 Exact Sphere Pair-Distance Average

For two excitons uniformly distributed in a sphere of radius $R$ ($s = r/R \in [0, 2]$), the exact pair-distance PDF is
$$p(s) = 3s^2 - \frac{9}{4}s^3 + \frac{3}{16}s^5,$$
with SymPy-verified normalization $\int_0^2 p(s)\,ds = 1$, mean $\langle s \rangle = 36/35$, and $\langle s^2 \rangle = 6/5$. Defining $\alpha = r_b / R$ with $r_b = (C_6/\gamma_{\mathrm{eff}})^{1/6}$ (matching the resonant weak-drive amplitude $A_2(s) = 1/(1 + i(\alpha/s)^6)$ and $|A_2(s)|^2 = s^{12}/(s^{12}+\alpha^{12})$), the resulting finite-volume blockade thresholds are **model-dependent**, bounded by two physical averaging prescriptions and the worst-case pole separation:
1. **Incoherent pair-position average** (conservative; appropriate when exciton pair positions vary quasi-statically from shot to shot or spatially dephase before emission, giving $\langle |A_2|^2 \rangle = |\langle A_2\rangle|^2 + \mathrm{Var}(A_2)$):
   $$\langle g^{(2)}(0)\rangle_{\mathrm{incoh}}(\alpha) = \int_0^2 \frac{s^{12}}{s^{12} + \alpha^{12}}\,p(s)\,ds.$$
   At naive $R = r_b$ ($\alpha = 1$): $\langle g^{(2)}(0)\rangle_{\mathrm{incoh}} = 0.52040733$ ($> 0.5$). Thresholds: $\alpha_{0.5}^{\mathrm{incoh}} = 1.02255374$ ($V_{\max} = 0.9353\,V_b$) and $\alpha_{0.1}^{\mathrm{incoh}} = 1.58973342$ ($V_{\max} = 0.2489\,V_b$, i.e., $4.02\times$ smaller than $V_b$).
2. **Coherent single-mode amplitude average** (optimistic lower bound; appropriate in the weak-drive limit when both excitons remain phase-coherent in a single spatially uniform mode and project onto the symmetric cavity-polariton state without dephasing or recoil):
   $$g^{(2)}_{\mathrm{coh\text{-}amp}}(0;\,\alpha) = \left|\int_0^2 \frac{p(s)}{1 + i(\alpha/s)^6}\,ds\right|^2 = \left(\int_0^2 \frac{s^{12}\,p(s)}{s^{12}+\alpha^{12}}\,ds\right)^2 + \left(\int_0^2 \frac{\alpha^6 s^6\,p(s)}{s^{12}+\alpha^{12}}\,ds\right)^2.$$
   By Cauchy–Schwarz, $g^{(2)}_{\mathrm{coh\text{-}amp}} \le \langle g^{(2)}\rangle_{\mathrm{incoh}}$ strictly. At naive $R = r_b$ ($\alpha = 1$): $g^{(2)}_{\mathrm{coh\text{-}amp}}(0) = 0.31871416$. Thresholds: $\alpha_{0.5}^{\mathrm{coh}} = 0.81465571$ ($V_{\max} = 1.8496\,V_b$) and $\alpha_{0.1}^{\mathrm{coh}} = 1.34511100$ ($V_{\max} = 0.4109\,V_b$).
3. **Strict worst-case opposite-pole bound** ($s = 2$): at $R = r_b$, $g^{(2)}(0) = 4096/4097 = 0.99975592$; enforcing $g^{(2)}(0) \le 0.5$ even at $s = 2$ requires $\alpha_{\mathrm{strict}} = 2.0$ ($V_{\max} = V_b/8 = 0.125\,V_b$).

### 3.2 Microscopic $C_6(n)$ vs. Empirical Scaling and the Exciton-Size Wall

Using Walther, Krüger, Scheel, and Pohl (`arXiv:1807.05896`, Table I, valid for $12 \le n \le 25$, avoiding the $n=11$ Förster resonance), the $np\text{–}np$ $|M|=2$ channel gives $C_6(n) = 1.434\times 10^{-3}$ ($n=12$), $0.01867$ ($n=15$), $0.4976$ ($n=20$), $3.876$ ($n=24$), and $6.110\,\mathrm{meV}\cdot\mu\mathrm{m}^6$ ($n=25$) — exceeding the rule of thumb $10^{-15} n^{11}\,\mathrm{meV}\cdot\mu\mathrm{m}^6$ by $1.93\times$ to $2.56\times$.

Comparing the blockade radius $r_b$ to the mean exciton radius $r_n = \frac{1}{2}a_0(3n^2 - 2)$ ($a_0 = 1.1034\,\mathrm{nm}$ at $\mathrm{Ry}^*=86\,\mathrm{meV}$) proves two structural laws:
1. **Exciton-size wall, unified blockade-sphere volume, and $30\,\mu\mathrm{m}^3$ cavity implication (`AUD-02`):** Throughout Theorem 3 and `AUD-02`, we adopt **one unified volume definition**: the sphere volume $V = \frac{4\pi}{3} R^3$ and blockade sphere $V_b = \frac{4\pi}{3} r_b^3$ (matching $p(s)$ on $[0, 2]$; Ohadi et al. write the order-of-magnitude shorthand "$r_b^3$" without the $4\pi/3 \approx 4.189$ factor). At $n=25$, $r_{25} = 1.033\,\mu\mathrm{m}$ ($2r_{25} = 2.067\,\mu\mathrm{m}$, exciton sphere $V(r_{25}) = 4.622\,\mu\mathrm{m}^3$), exceeding the diameter $1.241\,\mu\mathrm{m}$ of a $1\,\mu\mathrm{m}^3$ sphere, though Ohadi et al. (2026, p. 4) explicitly bound their $V_{\mathrm{mode}}$ gain below by the blockade volume and do not propose confining $n=25$ in $1\,\mu\mathrm{m}^3$. *(Revision-2 reconciliation: we retract Revision 1's mixed-definition $2.71\times$ cap, which divided $30\,\mu\mathrm{m}^3$ by $r_b^3 = 11.055\,\mu\mathrm{m}^3$ while Theorem 3 used sphere volumes.)* Under the unified sphere definition with Table I $|M|=2$ $C_6(25)$ at $\gamma = 50\,\mu\mathrm{eV}$, $r_b = 2.2277\,\mu\mathrm{m}$ gives $V_b = \frac{4\pi}{3} r_b^3 = 46.306\,\mu\mathrm{m}^3 > V(r_{25}) = 4.622\,\mu\mathrm{m}^3$ — **already exceeding $30\,\mu\mathrm{m}^3$** ($30/V_b = 0.648$, saturation gain cap $1.00\times$), as do both $g^{(2)} = 0.5$ thresholds ($V_{\max}^{\mathrm{incoh}} = 43.309\,\mu\mathrm{m}^3$, $V_{\max}^{\mathrm{coh}} = 85.648\,\mu\mathrm{m}^3$). Consequently, for a **spherical** $30\,\mu\mathrm{m}^3$ cavity ($R_{30} = 1.9276\,\mu\mathrm{m}$, $\alpha = 1.1557$) at $(n=25, \gamma=50\,\mu\mathrm{eV}$, $|M|=2)$, our model already predicts $g^{(2)}(0) < 0.5$: $\langle g^{(2)}(0)\rangle_{\mathrm{incoh}} = 0.3822$ and $g^{(2)}_{\mathrm{coh\text{-}amp}}(0) = 0.1990$. Reducing $V_{\mathrm{mode}}$ below $30\,\mu\mathrm{m}^3$ still yields gain for: (a) stricter targets ($g^{(2)} = 0.1$: $V_{\max}^{\mathrm{incoh}} = 11.526\,\mu\mathrm{m}^3$ [$2.60\times$], $V_{\max}^{\mathrm{coh}} = 19.027\,\mu\mathrm{m}^3$ [$1.58\times$]; strict $s=2$ pole bound $V_b/8 = 5.788\,\mu\mathrm{m}^3$ [$5.18\times$]); (b) broader linewidth or lower $n$ (at $n=25, \gamma=500\,\mu\mathrm{eV}$: $V_b = 14.643\,\mu\mathrm{m}^3$ [$2.05\times$], $g^{(2)}_{\mathrm{incoh}} = 0.7076$, $g^{(2)}_{\mathrm{coh}} = 0.5289$; at $n=20, \gamma=50\,\mu\mathrm{eV}$: $V_b = 13.214\,\mu\mathrm{m}^3$ [$2.27\times$], $0.7292/0.5573$; weakest $n=25$ channel at $50\,\mu\mathrm{eV}$: $V_b = 31.535\,\mu\mathrm{m}^3$, $0.5052/0.3042$; $n=25, \gamma=100\,\mu\mathrm{eV}$: $V_b = 32.743\,\mu\mathrm{m}^3$, $0.4936/0.2933$); (c) the empirical Makhonin extrapolation ($V_{\max}^{\mathrm{emp}} = 0.5414\,\mu\mathrm{m}^3$, $55.4\times$ below $30\,\mu\mathrm{m}^3$); and (d) **elongated planar cavities** — Ohadi et al.'s $30\,\mu\mathrm{m}^3$ planar cavity is a cylinder ($L \approx 30\,\mu\mathrm{m} \gg r_b = 2.23\,\mu\mathrm{m}$, area $\sim 1\,\mu\mathrm{m}^2$), not a sphere of radius $1.93\,\mu\mathrm{m}$, so longitudinal pair separations up to $30\,\mu\mathrm{m}$ defeat blockade and thinning along $z$ still provides genuine geometric gain even when $V_{\mathrm{mode}} < V_b$.
2. **Opposite $n$-scaling for fixed vs. radiative linewidth (model-dependent ceilings):**
   - Fixed phonon/disorder linewidth $\gamma_0$: $r_b \propto n^{11/6} \implies r_b/r_n \propto n^{-1/6}$ **shrinks** with $n$, monotonically tightening $\gamma_{\max}(n)$ permitting $R_{\max}(g^{(2)}<0.5) \ge 2r_n$ under **both** averaging models: from $110.0\,\mu\mathrm{eV}$ ($n=12$, $Q \ge 1.97\times 10^4$) down to $97.4\,\mu\mathrm{eV}$ ($n=15$, $Q \ge 2.23\times 10^4$), $81.6\,\mu\mathrm{eV}$ ($n=20$, $Q \ge 2.66\times 10^4$), and $68.6\,\mu\mathrm{eV}$ ($n=25$, $Q \ge 3.16\times 10^4$) for the incoherent pair-position average; and from $430.1\,\mu\mathrm{eV}$ ($n=12$, $Q \ge 5.05\times 10^3$) down to $381.0\,\mu\mathrm{eV}$ ($n=15$), $319.1\,\mu\mathrm{eV}$ ($n=20$), and $268.3\,\mu\mathrm{eV}$ ($n=25$, $Q \ge 8.09\times 10^3$) for the coherent single-mode amplitude average.
   - Radiative-limited linewidth $\gamma_n \propto n^{-3}$: $r_b \propto n^{7/3} \implies r_b/r_n \propto n^{+1/3}$ **grows** with $n$ (and $r_n^3/V_b \propto n^{-1}$, clarifying Khazali et al.'s volume-ratio statement).
3. **Empirical Makhonin cavity-volume estimate ($U_1 = \beta_n/(4V_{\mathrm{mode}}) \ge \gamma$ at $|X|^2 = 0.5$):** At $\gamma = 50\,\mu\mathrm{eV}$, $V_{\max} = \beta_n/(4\gamma)$ requires $0.002\,\mu\mathrm{m}^3$ at $n=7$, $0.0096\,\mu\mathrm{m}^3$ at $n=10$, $0.0214\,\mu\mathrm{m}^3$ at $n=12$, $0.0572\,\mu\mathrm{m}^3$ ($[0.0145, 0.226]$) at $n=15$, and $0.5414\,\mu\mathrm{m}^3$ ($[0.0548, 5.35]$) at $n=25$. For comparison, microscopic vdW $V_{\max}^{\mathrm{vdW}}(g^{(2)}<0.5)$ (incoherent / coherent-amplitude) gives $0.0246 / 0.0487\,\mu\mathrm{m}^3$ ($n=7$, **$10^{-15} n^{11}$ rule of thumb**), $0.175 / 0.346\,\mu\mathrm{m}^3$ ($n=10$, **$10^{-15} n^{11}$ rule of thumb**), $0.664 / 1.312\,\mu\mathrm{m}^3$ ($n=12$, Table I $|M|=2$), $2.394 / 4.735\,\mu\mathrm{m}^3$ ($n=15$, Table I $|M|=2$), and $43.31 / 85.65\,\mu\mathrm{m}^3$ ($n=25$, Table I $|M|=2$). The $n=7$ and $n=10$ entries explicitly use the $10^{-15} n^{11}\,\mathrm{meV}\cdot\mu\mathrm{m}^6$ rule of thumb (`c6_source = "rule_of_thumb_1e-15_n11"`) because they lie below Table I's $12 \le n \le 25$ validity range ($n=11$ Förster resonance).

---

## Theorem 4 — Fano–EIT Phonon-Continuum Suppression and THz-Ladder Blockade Transfer

**Source script:** `scripts/prove_theorem_4.py` $\to$ `data/results_t4.json`.

1. **Exact Fano–EIT susceptibility (`arXiv:2007.07076`, Eq. (11)):** On two-photon resonance ($\delta_s = 0$), writing $b = g_p\Omega/(g\Omega_s)$, SymPy proves:
   - No-EIT limit ($\Omega=\Omega_s=0$): $\alpha_0 = g_p^2/\gamma_p + D_{g^2}$ (`no_eit_residual_zero = "0"`).
   - Congruent EIT ($b=1$, $\Gamma_s = 0$): $\alpha \equiv 0$ identically (`alpha_b1_gs0_zero = "0"`).
   - Finite $\Gamma_s > 0$ at $b=1$: $\alpha/\alpha_0 = \Gamma_s / \bigl[\Gamma_s + \Omega_s^2(1/\gamma_p + D_{g^2}/g_p^2)\bigr]$ (80-dps error $1.48\times 10^{-82}$).
   - Asymmetric limits ($\Gamma_s = 0$): $\alpha \to D_{g^2}$ as $b\to 0$ (discrete exciton suppressed, phonon continuum remains) and $\alpha \to g_p^2/\gamma_p$ as $b\to\infty$ (phonon continuum suppressed, discrete line remains). At equal baseline weights ($g_p=\gamma_p=D_{g^2}=1$, $\Omega_s=0.5$, $\Gamma_s=0.01$), $\alpha/\alpha_0$ drops from $0.516$ ($b=1/300$) to $0.0196$ ($b=1$) and rises back to $0.497$ ($b=300$).
2. **3-mode cavity–$e$–$r$ dark-state polariton optimum:** For $H_3$ with couplings $(G, W=\Omega_s/2)$, SymPy confirms the exact dark state $|{\rm DSP}\rangle = (W, 0, -G)/\sqrt{G^2+W^2}$ with zero intermediate population ($H_3 v_{\mathrm{dark}} = 0$). Adding pulse-bandwidth leakage into the intermediate state $e$ with $A_{\mathrm{bw}} = \delta_{\mathrm{bw}}^2 \Gamma_e / G^2$ and $x = W^2/G^2$ yields a unique positive optimum (Descartes' rule: 1 sign change) solving
   $$2\kappa x^3 + (\kappa + \gamma_r) x^2 - A_{\mathrm{bw}} = 0.$$
   For $(G, \kappa, \Gamma_e, \gamma_r) = (0.5, 0.2, 0.5, 0.005)\,\mathrm{meV}$ and $\delta_{\mathrm{bw}} = 20\,\mu\mathrm{eV}$, the unique global maximum occurs at $x^* = 0.05915$ ($\Omega_s^* = 0.2432\,\mathrm{meV}$, $|X_r|^2 = 0.9442$), inheriting $15.55\%$ of the bare Rydberg $U_{rr}/\gamma_r$. At fixed THz power ($\Omega_s \propto n^{-3/2}$), the EIT window shrinks from $250.0\,\mu\mathrm{eV}$ ($n=7$) to $5.49\,\mu\mathrm{eV}$ ($n=25$), pulling $\Gamma_{\mathrm{eff}}$ back up from $0.0290\,\mathrm{meV}$ ($n=10$) to $0.1510\,\mathrm{meV}$ ($n=25$).

---

## Theorem 5 — Experimental Attribution: $1s$/Plasma Pileup, Exponent Identifiability, and HBT Sample Size

**Source script:** `scripts/prove_theorem_5.py` $\to$ `data/results_t5.json`.

1. **Pulse-train $1s$ paraexciton pileup ($\tau_{1s} = 13\,\mu\mathrm{s}$, `arXiv:2401.02868v2` Ref. [43]):** Exact geometric summation gives $\rho_{\mathrm{bg}}/\rho_0 = \eta_{\mathrm{rel}} / \mathrm{expm1}(1/(f_{\mathrm{rep}}\tau_{1s}))$. Keeping pileup $\le 1\%$ requires $f_{\mathrm{rep}} \le 32.08\,\mathrm{kHz}$ ($\eta_{\mathrm{rel}}=0.1$) or $16.67\,\mathrm{kHz}$ ($\eta_{\mathrm{rel}}=1.0$). At $f_{\mathrm{rep}} = 1\,\mathrm{kHz}$ (Makhonin et al.), the carryover factor is $3.92\times 10^{-34}$ (cleanly isolated), whereas at $80\,\mathrm{MHz}$ (typical Ti:sapphire, Delteil et al.), the carryover factor reaches $1039.5\times$!
2. **Power-law exponent identifiability (`AUD-11`):** For $n \in \{3,4,5,6,7\}$ ($\mathrm{df}=3$), the exact two-sided 90% Student-$t$ quantile is $t_{0.95,3} = 2.3534$, so Makhonin et al.'s $\alpha = 4.4\pm 1.8$ corresponds to $\mathrm{SE}(\hat\alpha) = 0.7649$. Separation from Pauli scaling $\alpha = 2.5$ is only $t = 2.484$ ($p = 0.0889$), and from $\alpha = 3.5$ is $t = 1.177$. Extending to $n=3\text{–}15$ (step 2, 7 points) increases leverage $S_{xx}$ to $1.947$, separating $\alpha=5.5$ vs $3.5$ at $13.95\sigma$ given $20\%$ per-point $\beta_n$ uncertainty.
3. **HBT background contamination and required counts:** For an independent Poisson background ($\mathrm{SBR} = I_s/I_b$), SymPy confirms
   $$g^{(2)}_{\mathrm{meas}}(0) = 1 - \left(\frac{\mathrm{SBR}}{1+\mathrm{SBR}}\right)^2\bigl(1 - g^{(2)}_{\mathrm{sig}}(0)\bigr).$$
   Even an ideal single-photon emitter ($g^{(2)}_{\mathrm{sig}}=0$) fails $g^{(2)}_{\mathrm{meas}}(0) < 0.5$ whenever $\mathrm{SBR} < 1 + \sqrt{2} \approx 2.4142$, and fails $g^{(2)}_{\mathrm{meas}}(0) < 0.1$ whenever $\mathrm{SBR} < 18.4868$. Certifying a dip at $5\sigma$ (conservative two-bin ratio $N_c = 25\,g^{(2)}(1+g^{(2)})/(1-g^{(2)})^2$; known-baseline value in brackets) depends strongly on detuning at current $\mathrm{Cu}_2\mathrm{O}$ ($|U|/\kappa = 10^{-3}$):
   - **Resonant $\Delta = 0$** ($g^{(2)}(0) = 0.99999900$): $N_c = 5.000\times 10^{13}$ (`[2.500e13]`) coincidences.
   - **Theorem 2 optimal detuning $\Delta^* = +0.49975\,\kappa$** ($g^{(2)}_{\min}(0) = 0.99900050$): $N_c = 4.998\times 10^{7}$ (`[2.500e7]`) coincidences — a $1.0005\times 10^6\times$ reduction in required detected coincidences (and integration time at fixed $\bar{n}$). At fixed incident photon flux, single-photon transmission falls to $T(\Delta^*)/T(0) = 0.50025$ (pair rate $\times 0.2503$), leaving a $2.504\times 10^5\times$ integration-time speedup.
   - Reference targets: $18{,}525$ (`[9,500]`) at Delteil 2019 ($g^{(2)}=0.95$, $\Delta = -0.75\,\Gamma_p$), $4{,}275$ (`[2,250]`) at $0.90$, $75$ (`[50]`) at $0.50$, and $3.4$ (`[3.1]`) at $0.10$.

---

## Independent Zero-Dependency ISO C++17 Cross-Check

`cpp/crosscheck.cpp` compiles cleanly under `g++ -std=c++17 -O2 -Wall -Wextra -Werror` and independently reproduces T1 (Eq. S8, $\eta$, $G_{\mathrm{crit}}$, 64-point Gauss–Legendre Pauli $f_3$), T2 (complex Gaussian-elimination Lindblad steady state for weak-drive dephased and finite-$\bar{n}$ regimes, bisection for finite-$U$ dephased $g^{(2)}(0)=0.5$ thresholds at $\gamma_\phi/\kappa = 0.5, 1, 2$, plus RK4 + backward-ODE weak-drive pulsed Delteil 2019 checks at $\tau_L = 33.0$ and $91.25\,\mathrm{ps}$), T3 (composite GL-64 sphere integrals and bisections for both incoherent and coherent-amplitude models, plus the $30\,\mu\mathrm{m}^3$ sphere at $n=25, \gamma=50\,\mu\mathrm{eV}$), T4 (Eq. 11 and DSP cubic optimum), and T5 (geometric pileup, $\mathrm{SBR}_{\min}$, HBT counts at $g^{(2)}=0.95$ and optimal-detuning $|U|/\kappa = 10^{-3}$). Exact residuals are reported in `check_output.txt` and `summary.json`.

---

## Dynamic Primary-Source Audit Summary

`scripts/audit_literature.py` evaluates `12` `checked_by_calculation` entries (`8` programmatically flagged, `4` unflagged, zero hardcoded booleans) and catalogs `17` `manual_reading_only` entries across `11` opened PDFs and `6` Crossref-verified DOIs (`sources.md`). Flagged items: `AUD-03` ($5495.6$ vs $5700\,\mu\mathrm{m}^{-3}$, $3.59\%$), `AUD-04` ($a_0=0.83$ vs $1.116\,\mathrm{nm}$ at $\mathrm{Ry}^*=86\,\mathrm{meV}$), `AUD-05` (Eq. S11 $d\gamma_n/d\rho$ error), `AUD-07` (Table I $C_6$ is $2.43\times$ above $10^{-15}n^{11}$ at $n=20$), `AUD-08` (FSR $8.706$ vs $9\,\mathrm{meV}$), `AUD-09` ($\tau_p = 1.505$ vs $1.57\,\mathrm{ps}$, $4.12\%$), `AUD-11` ($n=3\text{–}7$ slope $t=2.48$, $p=0.089$ vs Pauli), and `AUD-12` (Eq. S22 passive-susceptibility sign convention vs Fig. 4). Unflagged items: `AUD-01` ($270.71$ vs $270$, $0.26\%$), `AUD-02` (reconciled in Revision 2 to Theorem 3's single sphere volume definition, retracting Rev-1's mixed-definition $2.71\times$ cap: Ohadi et al. p. 4 state $30\to 1\,\mu\mathrm{m}^3$ gives up to $\sim 30\times$ gain *bounded below by the blockade volume*, written $r_b^3$ without $4\pi/3$, and do not propose confining $n=25$ in $1\,\mu\mathrm{m}^3$; at $n=25, \gamma=50\,\mu\mathrm{eV}$, $V_b = \frac{4\pi}{3}r_b^3 = 46.306\,\mu\mathrm{m}^3 > V(r_{25}) = 4.622\,\mu\mathrm{m}^3$ and $> 30\,\mu\mathrm{m}^3$, so the spherical gain cap is $1.00\times$ and a $30\,\mu\mathrm{m}^3$ sphere already yields $g^{(2)}_{\mathrm{incoh}} = 0.3822$, $g^{(2)}_{\mathrm{coh}} = 0.1990$, while thinning still helps for $g^{(2)}=0.1$, strict $s=2$, lower $n$/broader $\gamma$, or elongated planar cavities), `AUD-06` ($f_{25}/25^4 = 156.94$ vs $157$, $0.04\%$), and `AUD-10` ($\Gamma(24) = 2.025$ vs $2\,\mathrm{GHz}$, $1.27\%$).
