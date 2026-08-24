# 2-Adic Valuations of a Sandpile Group Invariant on Wired Rectangular Grids

Computational experiments and algebraic results for the denominator invariant arising from the discrete Poisson equation on wired rectangular grids.

**Author:** Hankun He (何韩坤)  
**Institution:** Guangdong Technion-Israel Institute of Technology

## Overview

Let \(A_{m,n}\) be the reduced Laplacian of the wired \(m \times n\) rectangular grid. For the all-ones vector \(\mathbf{1}\), consider the exact rational solution

$$
w^{(m,n)} = A_{m,n}^{-1}\mathbf{1}.
$$

Write every coordinate of \(w^{(m,n)}\) in lowest terms and define

$$
L(m,n)
= \operatorname{lcm}\left\{
\operatorname{den}\left(w_x^{(m,n)}\right)
: x \in V_{m,n}
\right\}.
$$

Equivalently, \(L(m,n)\) is the order of the class \([\mathbf{1}]\) in the sandpile group

$$
\mathcal{S}(G_{m,n})
\cong
\mathbb{Z}^{mn}/A_{m,n}\mathbb{Z}^{mn}.
$$

This repository studies the 2-adic valuation \(\nu_2(L(m,n))\), with particular emphasis on grids whose side lengths are odd. It contains exact Mathematica computations, experimental Python tools for 2-adic calculations, generated data and visualizations, and a report presenting the main conjectures and proofs.

## Mathematical Setup

The non-sink vertices are

$$
V_{m,n}=\{1,\ldots,m\}\times\{1,\ldots,n\}.
$$

Every non-sink vertex has total degree four. Missing boundary neighbors are replaced by edges to a single sink vertex. After deleting the sink row and column, the reduced Laplacian is

$$
A_{m,n}=4I-D_{m,n},
$$

where \(D_{m,n}\) is the adjacency matrix of the ordinary \(m \times n\) grid.

The matrix \(A_{m,n}\) has integer entries, but the solution of

$$
A_{m,n}w=\mathbf{1}
$$

is generally rational. The invariant \(L(m,n)\) measures the common denominator required to make the entire solution integral.

## Main Results and Experimental Findings

### 1. Odd square grids

For the computed odd square grids, the data agrees with the experimental law

$$
\nu_2(L(n,n))=\nu_2(n+1)+2.
$$

This identity is used as a consistency check for the exact computations.

### 2. Conjecture for odd rectangular grids

For odd \(m,n\), define

$$
v_m=\nu_2(m+1),
\qquad
v_n=\nu_2(n+1).
$$

The computational data supports the following conjecture:

$$
\nu_2(L(m,n))=
\begin{cases}
1, & v_m\ne v_n,\\[4pt]
2, & v_m=v_n=1 \text{ and } m\ne n,\\[4pt]
v_m+2, & v_m=v_n\ge 2.
\end{cases}
$$

The last case includes odd squares. The square law may also be stated separately as
\(\nu_2(L(n,n))=\nu_2(n+1)+2\).

This formula is presented as a **conjecture supported by exact small-grid data and larger 2-adic computational checks**, not as a complete theorem for all odd rectangles.

### 3. A Fibonacci formula for \(2 \times n\) grids

For even \(n\), the report proves

$$
L(2,n)=F_{n+1},
$$

where \(F_k\) is the \(k\)-th Fibonacci number. The proof reduces the two-row system to a one-dimensional recurrence and then rewrites the resulting expressions using Fibonacci and Lucas identities.

### 4. The \(m=3\) spike case

For odd \(n\), the exact data displays spikes when \(n\equiv3\pmod 8\). The report proves the implication

$$
n\equiv3\pmod 8
\quad\Longrightarrow\quad
\nu_2(L(3,n))=4.
$$

The argument uses:

- symmetry reduction of the \(3\times n\) system;
- an encoding in \(\mathbb{Q}(\sqrt{2})\);
- continuant and Chebyshev polynomials;
- valuation calculations in \(\mathbb{Q}_2(\sqrt{2})\); and
- matching upper and lower bounds for the required power of two.

## Computational Approaches

### Exact rational computation

The Mathematica notebooks construct \(A_{m,n}\), solve \(A_{m,n}w=\mathbf{1}\) exactly over \(\mathbb{Q}\), extract the reduced denominators, and compute

$$
L(m,n)=\operatorname{lcm}(q_1,\ldots,q_{mn}).
$$

This is the primary method used for the reported small-grid values.

### 2-adic modular experiments

The Python scripts work modulo \(2^K\), with \(K=4096\) in the current implementation. They track odd unit parts and powers of two separately, allowing larger cases to be explored without constructing the full exact rational solution.

These modular computations are intended as **experimental consistency checks and visualization tools**. Because a matrix can fail to be invertible modulo \(2^K\), modular output should not be treated automatically as a proof of an exact rational denominator valuation.

## Repository Structure

```text
Sandpile-Group-2Adic-Invariant/
├── README.md
├── docs/
│   ├── 01_Assignment_Prompt.pdf
│   └── 02_Final_Research_Report.pdf
├── src/
│   ├── mathematica/
│   │   ├── 01_laplacian_exact_solver.nb
│   │   ├── 02_example_3x5_grid.nb
│   │   ├── 03_invariant_valuation_analysis.nb
│   │   └── 04_valuation_data_tables.nb
│   └── python/
│       ├── padic_modular_solver.py
│       └── heatmap_generator.py
└── data/
    └── heatmaps/
```

### File guide

- `01_laplacian_exact_solver.nb`: interactively constructs the reduced Laplacian and solves the system exactly.
- `02_example_3x5_grid.nb`: provides a compact \(3\times5\) worked example.
- `03_invariant_valuation_analysis.nb`: computes \(L(m,n)\), extracts \(\nu_2(L)\), and checks square cases.
- `04_valuation_data_tables.nb`: evaluates all ordered odd pairs from \(\{3,5,7,9,11,13,15\}\) and produces a formatted data table.
- `padic_modular_solver.py`: performs experimental 2-adic modular calculations and data export.
- `heatmap_generator.py`: generates spatial heatmaps of local denominator valuations.
- `02_Final_Research_Report.pdf`: contains the definitions, computed tables, conjecture, proofs, and methodological discussion.

## Requirements

### Mathematica

A Wolfram Language environment with support for:

- `GridGraph`
- `AdjacencyMatrix`
- `LinearSolve`
- exact rational arithmetic

### Python

The Python scripts use:

```text
numpy
matplotlib
pandas
```

Install the dependencies with:

```bash
python -m pip install numpy matplotlib pandas
```

## Usage

### Mathematica workflow

1. Open a notebook from `src/mathematica/`.
2. Evaluate the cells from top to bottom.
3. Use `02_example_3x5_grid.nb` for a small reproducible example.
4. Use `04_valuation_data_tables.nb` to regenerate the table for odd side lengths from 3 to 15.

The interactive notebook requests values of \(m\) and \(n\). Canceling an input dialog leaves `$Canceled` in the symbolic expression, so numerical dimensions should be entered before the remaining cells are evaluated.

### Python workflow

From the repository root, run:

```bash
python src/python/padic_modular_solver.py
```

or

```bash
python src/python/heatmap_generator.py
```

Generated CSV or image files should be stored under `data/` as appropriate. Check the configuration variables near the top of each script before running a large grid.

## Reproducibility Notes

- Exact rational arithmetic is required when determining \(L(m,n)\). Floating-point solutions do not reliably preserve denominator information.
- The exact method becomes expensive as \(mn\) grows because intermediate integers can become very large.
- The modular solver is useful for testing predicted 2-adic behavior, but its results should be cross-checked against exact arithmetic whenever feasible.
- The reported rectangular formula remains conjectural outside the cases established in the report.

## Documentation

The full mathematical discussion is available in:

- [`docs/01_Assignment_Prompt.pdf`](docs/01_Assignment_Prompt.pdf)
- [`docs/02_Final_Research_Report.pdf`](docs/02_Final_Research_Report.pdf)

The final report includes the principal data table, verification of the odd-square pattern, the proposed rectangular formula, the Fibonacci proof for \(2\times n\), the proof of the \(m=3\) spike case, and heatmap-based computational observations.

## Citation

If this repository is useful in academic work, please cite the accompanying report:

```bibtex
@misc{he_sandpile_2adic,
  author       = {Hankun He},
  title        = {2-Adic Valuations of a Sandpile Group Invariant on Wired Rectangular Grids},
  institution  = {Guangdong Technion-Israel Institute of Technology},
  note         = {Research project and accompanying software}
}
```

