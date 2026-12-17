# Exact Toeplitz Tridiagonal Decomposition and Uniform Uncommonness of $a x_1 + b x_2 - a x_3 - b x_4 = 0$

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25338528.svg)](https://doi.org/10.5281/zenodo.25338528)


Manuscript (`main.pdf`, `main.tex`, 10 pp.) and zero-float pure-stdlib rational verifier (`anc/certify_wave108c.py`, 0.07s) proving that $a x_1 + b x_2 - a x_3 - b x_4 = 0$ is uncommon over $\{1, \dots, n\}$ for all $1 < b/a < 2 + \sqrt{3}$ via an exact Toeplitz tridiagonal cosine decomposition, with a sharp spectral phase transition at $\rho^* = 2 + \sqrt{3}$.

## Quick Replay

```bash
python3 -W error anc/certify_wave108c.py
```
