# Foliation-Free Relativistic Bohm–Dirac Dynamics, Born Relaxation, and Continuous Entanglement on Lorentz-Invariant Causal Sets

**Author:** Nicolas Adamini  
**Paper PDF:** [`paper/causal-set-bohm-dirac.pdf`](paper/causal-set-bohm-dirac.pdf)  
**LaTeX Source:** [`paper/main.tex`](paper/main.tex)

## Overview

This repository contains the manuscript and complete, dependency-free C99 / Python 3 reproduction suite for a foliation-free synthesis of relativistic Bohm–Dirac pilot-wave dynamics and Lorentz-invariant Causal Set Theory (CST).

### Key Verified Results

| Benchmark | Script | Headline Result |
| :--- | :--- | :--- |
| **Grade-2 Born Uniqueness** | `src/grade2_uniqueness.py` | $p = 2$ ($P = |\mathcal{A}_{\mathrm{4D}}|^2$) is the unique survivor under no-signaling + Bell ($S = 2.828$) + Sorkin ($|\kappa| = 0$). |
| **Forward QSG Covariance** | `src/quantum_sequential_growth_bell.py` | Exact birth-order covariance ($\le 2.8 \times 10^{-17}$) across Bell, GHZ ($0.00$), and delayed-choice swapping; exposes Sorkin's $0/64$ GHZ truth wall. |
| **Continuous EPR & Ghost Slit** | `src/causal_set_epr_hq.c` | EPR–Reid product $0.2960 < 0.5000$ ($1.69\times$ violation); ghost fringe $V = 0.740$; marginal no-signaling $V = 0.025$. |
| **Bohm–Dirac Causal-Link Slit** | `src/dirac_bohm_causal_slit.c` | $0$ superluminal hops across $874{,}565$ discrete causal transitions; Born match $r = 0.9281$ (discrete) / $0.9843$ (continuum); Lorentz boost match $1.24 \times 10^{-16}$. |
| **Valentini $H$-Theorem** | `src/valentini_dirac_relaxation.c` | Chaotic 16-mode Dirac relaxes non-Born quadrant into $|\psi|^2$ ($H: 1.3561 \to 0.0161$, $r = +0.9715$); integrable & wrong-velocity controls fail as predicted. |
| **Zero Fermion Doubling** | `src/fermion_doubling_test.c` | $0.0\%$ chiral back-reflection on random Poisson causal sets up to $k\ell/\pi = 4.0$ (vs. $100.0\%$ lattice doubling at $k\ell/\pi = 1.0$). |
| **Combinatorial 3+1D Johnston** | `src/johnston_3p1d.c` | Pure binary 0/1 link matrix ($283{,}085$ links, zero coordinates) reproduces $-\frac{m}{4\pi\tau}J_1(m\tau)$ sign flip across $m\tau = 3.832$. |

## Quickstart Reproduction

Requirements: any C99 compiler (`cc`, `clang`, or `gcc`) and `python3` (standard library only, zero `pip` packages).

```bash
./reproduce.sh
```

Or via `Makefile`:

```bash
make reproduce   # Compile and run all 7 benchmarks, writing logs to results/
make pdf         # Rebuild paper/causal-set-bohm-dirac.pdf via xelatex
```

Exact reference outputs from the paper are archived in [`results/`](results/).

## Citation

```bibtex
@misc{adamini2026bohm_dirac_cst,
  author       = {Nicolas Adamini},
  title        = {Foliation-Free Relativistic Bohm-Dirac Dynamics, Born Relaxation, and Continuous Entanglement on Lorentz-Invariant Causal Sets},
  year         = {2026},
  howpublished = {\url{https://github.com/nicolasadamini/causal-set-bohm-dirac}}
}
```

## License

Code is released under the **MIT License**; manuscript text and PDF are released under **CC BY 4.0**. See [`LICENSE`](LICENSE).
