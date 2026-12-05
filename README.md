# Sharp bounds for Brownian search with renewal resetting

A Brownian particle searches for a fixed target. On each attempt it draws an independent timeout from the same law and returns home instantaneously after a failure. How small can the worst-case mean search time be when the target distance is unknown?

**On the line, a single clock can guarantee $M(x)\le 4x^2/D$ for every $x\ge L>0$. The constant 4 is sharp.** For a disk of radius $a$ in the plane, the corresponding sharp guarantee is $4r^2\log^2(r/a)/D$ beyond any fixed center distance $r_0>a$. The manuscript also treats transient dimensions and gives a global optimality criterion for target priors.

[Read the manuscript (PDF)](output/pdf/robust_resetting.pdf) · [LaTeX source](paper/robust_resetting.tex) · [Alternative proofs and numerical cross-checks](PROOF_CHECKS.md)

## Model and status

The generator is $D\Delta$, so each Cartesian coordinate has variance $2Dt$. The clock may depend on a lower distance bound and the target radius. The target stays fixed throughout the search. The proposed clocks draw a fresh random rate for each attempt. For the one-dimensional guarantee, a concrete choice is $\ell=L/2$, then $\lambda\sim\mathrm{Gamma}(3/2,\mathrm{rate}=\ell)$ and $\tau\mid\lambda\sim\mathrm{Exp}(D\lambda^2)$.

This is an AI-assisted working manuscript. The derivations, manuscript and code were developed with OpenAI Codex. The accompanying technical checks are internal analytic rederivations and numerical comparisons. The claims concern renewal clocks. Protocols based on absolute elapsed time form a different comparison class.

## Reproduce the results

From the repository root, using Python 3.12 in a virtual environment, run

~~~sh
python -m pip install -r requirements.txt
python verify_resetting.py
~~~

The script checks the finite-window lower-bound integral and compares search times computed from waiting-time laws with the spatial kernel. It includes an infinite-mean Pareto clock, a three-dimensional boundary test and a published periodic-reset benchmark for Gaussian targets. Successful execution ends with **All numerical checks passed.**

The PDF and its vector figure are included. To regenerate both with Python and Tectonic, run

~~~sh
python verify_resetting.py --figure
tectonic --outdir output/pdf paper/robust_resetting.tex
~~~

The bibliography identifies which results and comparison models were already known. In particular, Evans and Ray derived the conjugate target density, Kuśmierz and Toyoizumi studied absolute-time resetting, and Pinsky computed Gaussian-target benchmarks for specified reset models. [Evans and Ray](https://arxiv.org/html/2410.01941v2) · [Kuśmierz and Toyoizumi](https://arxiv.org/abs/1812.11577) · [Pinsky](https://arxiv.org/abs/2205.02063)

## Citation and automated verification

[![Reproduce paper](https://github.com/R1kieL/brownian-renewal-resetting/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/R1kieL/brownian-renewal-resetting/actions/workflows/reproduce.yml?query=branch%3Amain)

**Manuscript.** *Sharp bounds for Brownian search with renewal resetting* (2026). AI-assisted working manuscript, v0.1. The manuscript has no author byline. [Versioned PDF](https://github.com/R1kieL/brownian-renewal-resetting/blob/v0.1/output/pdf/robust_resetting.pdf) · [Manuscript BibTeX](CITATION.bib)

**Code.** GitHub’s **Cite this repository** exports the citation for the v0.1 verification code, credited to R1kieL. The manuscript and figures carry CC BY 4.0 and the Python code carries MIT. [Machine-readable citation](CITATION.cff) · [License](LICENSE)

On pushes to `main` and on pull requests, Actions runs the numerical checks, regenerates the vector figure, and compiles the paper from source. It compares the extracted text and every page rendered at 96 dpi with the committed PDF. A successful run provides the rebuilt manuscript, its SHA-256 checksum and the build environment for 30 days. The versioned PDF above remains available independently of these runs.
