# PC-1570: Single-Photon Rydberg-Polariton Blockade in Cuprous Oxide Microcavities

This repository provides a **partial result** toward OpenRSI Physics Commons problem **[PC-1570](https://openrsi.foundation/openrsi-physics/commons/p/PC-001570/)** (*"Can a $\mathrm{Cu}_2\mathrm{O}$ crystal or film in a small optical cavity yield blockade when the mean number of excitations is at most of order one? Under weak coherent excitation, measure sub-Poissonian photon statistics $g^{(2)}(0) < 1$ from the Rydberg-polariton channel and establish that the suppression of two-photon events comes from the Rydberg interaction."*).

Full experimental resolution of `PC-1570` remains **open** and requires new photon-correlation measurements. Here we deliver:

- **Theorem 1 (`scripts/prove_theorem_1.py`)** — Exact dissipative polariton Rabi splitting Eq. (S8), spectral-doublet vs. exceptional-point threshold ($G_{\mathrm{crit}} = \frac{\sqrt{\sqrt{5}-2}}{2}\gamma \approx 0.242934\,\gamma$ at $\kappa=\gamma$), exact $\beta_n$ Jacobian (catching a factor-of-2 and missing $-\gamma_n/\Omega_n$ error in printed SI Eq. (S11) of `arXiv:2401.02868v2`), exact 80-dps Pauli Gegenbauer integral matching Fig. S11(c), and Bohr-radius audit (`0.83 nm` vs. `1.116 nm` at $\mathrm{Ry}^*=86\,\mathrm{meV}$).
- **Theorem 2 (`scripts/prove_theorem_2.py`)** — Exact Lindblad single-polariton Kerr $g^{(2)}(0)$ under loss and pure dephasing (resonant $|U|/\kappa = 1.0$ for $g^{(2)}=0.5$, $1000\times$ gap from $U/\gamma \approx 10^{-3}$; optimal-detuning $1/\sqrt{2} = 0.70711$, $707.1\times$ gap; vanishing $U\to\infty$ floor, large-$U$ tail $(\kappa+2\gamma_\phi)(\kappa+\gamma_\phi)/U^2$, and exact finite-$U$ dephased $g^{(2)}(0)=0.5$ thresholds $|U|/\kappa = 2.0645, 3.0089, 4.8115$ at $\gamma_\phi/\kappa = 0.5, 1, 2$), finite-$\bar{n}$ breakdown, weak-drive pulsed GaAs benchmark (`arXiv:1805.04020v2` at $\Delta=-0.75\,\Gamma_p$: `0.8833` at $3\tau_{\mathrm{LP}}=33.0\,\mathrm{ps}$ and `0.9621` at $91.25\,\mathrm{ps}$ vs. `0.95±0.02` measured; Rev-0 zero-detuning CW+20$\,\mu$eV retracted), and exact two-mode unconventional photon blockade (UPB) root ($U_x = 0.1942\,\kappa \implies g^{(2)}(0) = 1.13\times 10^{-29}$ away from LP resonance).
- **Theorem 3 (`scripts/prove_theorem_3.py`)** — Model-dependent sphere blockade integrals comparing incoherent pair-position averaging ($g^{(2)}=0.5204$ at $R=r_b$, $\alpha_{0.5}=1.0226$, $\alpha_{0.1}=1.5897$), coherent single-mode amplitude averaging ($g^{(2)}=0.3187$ at $R=r_b$, $\alpha_{0.5}=0.8147$, $\alpha_{0.1}=1.3451$), and opposite-pole corner bound ($\alpha_{\mathrm{strict}}=2.0$); microscopic `arXiv:1807.05896` Table I $C_6(n)$ for $12\le n\le 25$ (with $n=7,10$ explicitly labeled as $10^{-15}n^{11}$ rule of thumb); unified sphere volume $V_b = \frac{4\pi}{3}r_b^3 = 46.306\,\mu\mathrm{m}^3$ at $(n=25, \gamma=50\,\mu\mathrm{eV})$ (already $> 30\,\mu\mathrm{m}^3$ and $> V(r_{25})=4.622\,\mu\mathrm{m}^3$, giving $g^{(2)}_{\mathrm{incoh}}=0.3822$ and $g^{(2)}_{\mathrm{coh}}=0.1990$ in a $30\,\mu\mathrm{m}^3$ sphere; Rev-1 mixed-definition `2.71x` cap retracted); and linewidth ceilings $\gamma_{\max}(n)$ ($110.0\to 68.6\,\mu\mathrm{eV}$ incoherent, $430.1\to 268.3\,\mu\mathrm{eV}$ coherent-amplitude for $n=12\to 25$) proving $r_b/r_n \propto n^{-1/6}$ shrinks at fixed phonon floor.
- **Theorem 4 (`scripts/prove_theorem_4.py`)** — Exact Fano–EIT phonon-continuum suppression (`arXiv:2007.07076` Eq. (11)) vs. pathway ratio $b$, exact 3-mode dark-state polariton bandwidth-constrained optimum ($\Omega_s^* = 0.2432\,\mathrm{meV}$ at $\delta_{\mathrm{bw}}=20\,\mu\mathrm{eV}$), and fixed-THz-power scaling penalty ($W^2 \propto n^{-3}$).
- **Theorem 5 (`scripts/prove_theorem_5.py`)** — Exact $1s$-paraexciton pulse-train pileup bound ($f_{\mathrm{rep}} \le 32.1\,\mathrm{kHz}$ for $1\%$ pileup at $\eta_{\mathrm{rel}}=0.1$; $1\,\mathrm{kHz}$ isolated vs. $1039.5\times$ carryover at $80\,\mathrm{MHz}$), Student-$t$ identifiability of `arXiv:2401.02868v2`'s $n^{4.4\pm 1.8}$ slope ($t=2.48$, $p=0.089$ vs. Pauli $n^{2.5}$), HBT $\mathrm{SBR}_{\min}(g^{(2)}<0.5) = 1+\sqrt{2} \approx 2.4142$, and $5\sigma$ coincidence counts at both $\Delta=0$ (`5.00e13` two-bin at $|U|/\kappa=10^{-3}$) and optimal detuning $\Delta^*=+0.49975\,\kappa$ (`4.998e7` two-bin).
- **Dynamic printed-PDF audit (`scripts/audit_literature.py`)** — `12` calculation-checked entries (`8` flagged, `4` unflagged; zero hardcoded booleans) and `17` manual-reading entries across `11` opened PDFs and `6` Crossref-verified DOIs.
- **Independent ISO C++17 cross-check (`cpp/crosscheck.cpp`)** — Zero-dependency, zero-warning (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check covering T1–T5.

## Quick Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

`verify.py` refuses optimized Python (`-O` / `PYTHONOPTIMIZE=1`), validates SHA-256 checksums in `manifest.json`, checks all theorem identities and audit invariants dynamically, and compiles and executes `cpp/crosscheck.cpp` live.

## Repository Layout

- `proof.md` — Complete mathematical statements, equations, and numerical results.
- `sources.md` — Primary sources opened and Crossref-verified DOIs (zero redistributed PDFs or `.tex`).
- `log.md` — Chronological log of caught bugs, audit findings, and verification checks.
- `scripts/` — `prove_theorem_1.py` through `prove_theorem_5.py` and `audit_literature.py`.
- `cpp/crosscheck.cpp` — Independent zero-dependency ISO C++17 cross-check.
- `data/` — Deterministic JSON outputs (`results_t1.json`–`results_t5.json`, `audit_report.json`, `cpp_results.json`).
- `verify.py`, `verify.sh`, `tamper_test.py` — Self-contained verification and 38-test adversarial tamper suite.
- `manifest.json`, `summary.json`, `check_output.txt` — SHA-256 manifest and deterministic verification output.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.

## License

Text and data: **CC BY 4.0**. Code: **Apache-2.0**.
