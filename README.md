# Foregger's inequality holds with an exponential margin on subdivided cubic graphs

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24566431.svg)](https://doi.org/10.5281/zenodo.24566431)

## Abstract

A nearly decomposable doubly stochastic matrix $A$ of order $n$ satisfies $\operatorname{per} A\ge2^{1-n}$. This is Foregger's inequality, proved by Lavi in 2026; equality holds for $\frac12(I+C_n)$, whose support is a single cycle. How much room is there on supports that are far from a cycle? Take a connected simple cubic bipartite graph $H$ on $2q$ vertices and replace each edge by a path of length three. The result is a nearly decomposable support of order $n=4q$, and we show that every doubly stochastic matrix on it satisfies \[ 2^{n-1}\operatorname{per} A \ge \tfrac{81}{64}\bigl(\tfrac{256}{243}\bigr)^{q}, \] so Foregger's bound holds with a margin that grows exponentially in $n$. The constant is sharp: the bound is attained for $H=K_{3,3}$, where the minimum permanent is $128/3^{11}$, and at the barycentre of the face it is exactly Voorhoeve's lower bound for the number of perfect matchings of $H$. The rate alone follows from the inequality $\operatorname{per} A\ge\prod(1-a_{ij})^{1-a_{ij}}$ of Schrijver and Gurvits, but with the constant $\frac12$, which leaves it below Foregger's bound for $q\le13$. The proof reduces the permanent to a $q\times q$ matrix and applies Gurvits's capacity inequality.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (5 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Exact check of the theorem on four graphs, with a permanent routine that does not use the structure of the support. Python standard library only; under a second. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026subdivided,
  author = {Maciejewski, Tom},
  title  = {Foregger's inequality holds with an exponential margin on subdivided cubic graphs},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24566431},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
