# PC-5945: 3–2–3 Finite-Energy Foliations for All Mass Ratios in the Supercritical Planar Restricted Three-Body Problem

This repository contains a self-contained computer-assisted mathematical proof, Lean 4.35.0 companion formalization, and pure standard-library exact integer-interval Python verifier resolving OpenRSI Physics Commons problem **PC-5945** (*Finite-energy foliation bound by the neck Lyapunov orbit in the supercritical restricted three-body problem*, posed in Albers–Fish–Frauenfelder–Hofer–van Koert, `arXiv:1103.3881`, and restated in `arXiv:1712.01925`, `arXiv:2409.00445`).

## Main Result and Scope

Consider the planar circular restricted three-body problem with primary mass fractions $\mu$ and $1 - \mu$ ($0 < \mu \le 1/2$) and first two collinear critical rotating-frame energies $E_1(\mu) < E_2(\mu)$. We prove that for **every** mass ratio $0 < \mu \le 1/2$, there exists $\delta(\mu) > 0$ such that for every energy $E_1(\mu) < E < \min(E_1(\mu) + \delta(\mu), E_2(\mu))$, the collision-regularized bounded energy component $\mathbb R P^3 \# \mathbb R P^3$ admits a **3–2–3 finite-energy foliation** arising from finite-energy pseudoholomorphic curves in its symplectization, with:
- Binding consisting of the index-2 hyperbolic neck Lyapunov orbit and one retrograde periodic orbit around each primary;
- Projected nonbinding leaves transverse to the flow: planes asymptotic to the double covers of the retrograde orbits, cylinders joining those double covers to the neck orbit, and disk leaves at the neck.

**Proof highlights:**
1. **Universal two-primary coverage (`PROOF.md` §§1–2, 5):** Parameterizing each primary by its distance $d \in (0, 1)$ to $L_1$ covers both the light primary ($d \in (0, 1/2]$, reaching Hill's limit $d \downarrow 0$) and the heavy primary ($d \in [1/2, 1)$, reaching the rotating Kepler limit $d \uparrow 1$) uniformly across 1,024 exact contiguous closed parameter boxes.
2. **Global winding coordinate and Liu–Salomão criterion without dynamical convexity (`PROOF.md` §§2–4, 6, `PC5945.lean`, `verify_pc5945.py`):** Subtracting the velocity of a validated symmetric retrograde graph in regularized Levi-Civita coordinates produces a normal coordinate whose argument increases strictly along every disjoint trajectory on each critical double cover (certified by exact integer-interval arithmetic across all 1,024 parameter boxes: 2,332 inner leaves with minimum lower bound `0.01802974064412` and 6,485 outer rectangles with minimum lower bound `0.00001097878208`). This proves positive linking with all other closed lifts and transverse disk rotation strictly in $(1, 2)$ for the doubled retrograde orbit, verifying all hypotheses of Liu–Salomão (`arXiv:2506.17867v2`, Theorem 1.9) in both chambers simultaneously without assuming dynamical convexity.
3. **Self-contained local contact interpolation (`PROOF.md` §7):** Supplies a direct two-stage physical-coordinate Liouville-field interpolation around $L_1$ valid for every $\mu \in (0, 1)$ and small $\epsilon = E - E_1(\mu) > 0$ (replacing the cutoff argument in Proposition 6.7(ii) of `arXiv:2506.17867v2` while using their §6.1 (pp. 36–38) for the local planes inside the unchanged core).

**Scope boundaries stated transparently:**
- The energy width $\delta(\mu) > 0$ depends on $\mu$; no claim is made about the entire interval $(E_1(\mu), E_2(\mu))$ or uniqueness of the retrograde orbit.

## Verification Artifacts

- `PROOF.md`: Complete self-contained mathematical proof (§§1–7).
- `PC5945.lean`: Lean 4.35.0 / Mathlib formalization of 7 supporting angular-identity and positivity theorems (`outer_expansion`, `binding_subtraction`, `secant`, `dot_lower`, `outer_positive`, `inner_loss`, `inner_positive`) verified with `-DwarningAsError=true` and only standard axioms `[propext, Classical.choice, Quot.sound]`. Note that `PC5945.lean` formalizes the algebraic core rather than a `Challenge.lean`/`Solution.lean` comparator interface; the validated interval arithmetic (`verify_pc5945.py`), contact geometry, and application of Liu–Salomão Theorem 1.9 rest on `PROOF.md`.
- `verify_pc5945.py`: Pure Python 3 standard-library exact integer-interval verifier certifying all 1,024 closed parameter boxes (shooting, variational angle bounds, 2,332 inner leaves, 6,485 outer rectangles, plus an explicit regression assertion on witness `i = 1023`, `R = [0.92, 1.84]`).
- `outputs/verification_output.txt`, `trace/session_trace.jsonl`, `AI_TRAJECTORY.md`, `SHA256SUMS.txt`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc5945.py
shasum -a 256 -c SHA256SUMS.txt
```
