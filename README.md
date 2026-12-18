# PC-90206 · A subquadratic information cone for static lattice bosons

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2178) · [Proof PDF](proof.pdf) · [Full text and sources](submission/proof.md) · [Log](log.md) · [Selected UTC technical actions, drafts and outputs](trace/actions.jsonl)

**Partial result.** For the static nearest-neighbor model with quadratic repulsion and the state and probes in the question, the commutator expectation for 0 ≤ t ≤ T is at most T⁻ᵖ in absolute value beyond distance Cₚ T^(5/3) log T, for every p > 0 and T ≥ 2. The bound is uniform in total particle number and volume, with no physical cutoff or initial spatial symmetry. The requested linear scale remains open.

The proof controls high powers of a localized energy, isolates rare regions of high occupation inside each short commutator, and expands over paths that do not revisit a contracted block. Two Duhamel steps put the unbounded factors only on states where the moment estimates apply.

### Optional finite diagnostics

Python 3.12.3 and NumPy 2.5.5, assertions enabled:

```sh
python3 -m pip install numpy==2.5.5
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/series.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/energy.py
python3 -IBS submission/blocks.py
```

[Recorded output](check_output.txt). The first compares integer series coefficients of the direct evolution and iterated integral; the second checks energy cancellation numerically with and without a deleted seam; the third examines distances after contracting marked regions. These checks test signs, conventions and geometry, not the asymptotic statement. The analytic proof has no dependence on program output.

Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation, checks, code and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
