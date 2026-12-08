# 2-Adic Valuations of a Sandpile Group Invariant on Wired Rectangular Grids

Computational and algebraic study of a denominator invariant arising from the discrete Poisson equation on wired rectangular grids.

**Author:** Hankun He (何韩坤)  
**Institution:** Guangdong Technion-Israel Institute of Technology

> **Status (December 2026).** This repository records the project as it stood in spring 2026, and the statements below describe that stage. The work has since been extended in a manuscript. A link to the preprint will be added once it is publicly available.

## Overview

Let $A_{m,n}$ denote the reduced Laplacian of the wired $m \times n$ rectangular grid. For the all-ones vector $\mathbf{1}$, consider the exact rational solution

$$
w^{(m,n)} = A_{m,n}^{-1}\mathbf{1}.
$$

Write each coordinate of $w^{(m,n)}$ in lowest terms. The denominator invariant is defined by

$$
L(m,n)
=
\mathrm{lcm}\left\{
\mathrm{den}\left(w_x^{(m,n)}\right)
:\ x \in V_{m,n}
\right\}.
$$

Equivalently, $L(m,n)$ is the order of the class $[\mathbf{1}]$ in the sandpile group

$$
\mathcal{S}(G_{m,n})
\cong
\mathbb{Z}^{mn}/A_{m,n}\mathbb{Z}^{mn}.
$$

This repository studies the 2-adic valuation $\nu_2(L(m,n))$, with particular emphasis on grids whose side lengths are odd. It contains:

- exact rational computations in Mathematica;
- experimental 2-adic modular calculations in Python;
- generated valuation tables and heatmaps;
- algebraic proofs for selected families; and
- a conjectural formula for general odd rectangles.

## Mathematical Setup

The non-sink vertices of the grid are

$$
V_{m,n}
=
\{1,\ldots,m\}\times\{1,\ldots,n\}.
$$

Every non-sink vertex has total degree four. At the boundary, each missing neighbor is replaced by an edge to a single sink vertex. After deleting the row and column corresponding to the sink, the reduced Laplacian is

$$
A_{m,n}=4I-D_{m,n},
$$

where $D_{m,n}$ is the adjacency matrix of the ordinary $m \times n$ grid.

Although $A_{m,n}$ has integer entries, the solution of

$$
A_{m,n}w=\mathbf{1}
$$

is generally rational. The invariant $L(m,n)$ is the smallest positive integer for which $L(m,n)w$ is an integer vector.

## Main Results and Findings

### 1. Odd square grids

For the computed odd square grids, the data agrees with the experimental law

$$
\nu_2(L(n,n))=\nu_2(n+1)+2.
$$

This relation is used as a consistency check for the exact computations.

### 2. Conjecture for odd rectangular grids

For odd positive integers $m$ and $n$, define

$$
v_m=\nu_2(m+1),
\qquad
v_n=\nu_2(n+1).
$$

The computational evidence supports the following conjecture:

$$
\nu_2(L(m,n))=
\begin{cases}
1, & v_m \ne v_n, \\
2, & v_m=v_n=1 \text{ and } m\ne n, \\
v_m+2, & v_m=v_n\ge 2.
\end{cases}
$$

The third case includes odd square grids. Equivalently, the square case can be stated separately as

$$
\nu_2(L(n,n))=\nu_2(n+1)+2.
$$

This rectangular formula is a **conjecture supported by exact small-grid data and larger 2-adic computational checks**. It is not claimed as a complete theorem for all odd rectangles.

### 3. Fibonacci formula for $2 \times n$ grids

For even $n$, the report proves

$$
L(2,n)=F_{n+1},
$$

where $F_k$ is the $k$-th Fibonacci number. The proof reduces the two-row system to a one-dimensional recurrence and rewrites the resulting expressions using Fibonacci and Lucas identities.

### 4. The $m=3$ spike case

For odd $n$, the exact data displays spikes when $n\equiv3\pmod 8$. The report proves

$$
n\equiv3\pmod 8
\quad\Longrightarrow\quad
\nu_2(L(3,n))=4.
$$

The proof uses:

- symmetry reduction of the $3\times n$ system;
- an encoding in the field $\mathbb{Q}(\sqrt{2})$;
- continuant and Chebyshev polynomials;
- valuation calculations in $\mathbb{Q}_2(\sqrt{2})$; and
- matching upper and lower bounds for the required power of two.

## Computational Methods

### Exact rational computation

The Mathematica notebooks construct $A_{m,n}$ and solve

$$
A_{m,n}w=\mathbf{1}
$$

exactly over $\mathbb{Q}$. If the reduced denominators of the coordinates are $q_1,\ldots,q_{mn}$, then

$$
L(m,n)=\mathrm{lcm}(q_1,\ldots,q_{mn}).
$$

The value $\nu_2(L(m,n))$ is then extracted from the exact integer $L(m,n)$. This exact method is the primary source of the values reported for the smaller grids.

### 2-adic modular experiments

The Python scripts perform calculations modulo $2^K$, with $K=4096$ in the current implementation. The scripts track odd unit parts and powers of two separately, allowing larger cases to be explored without constructing the complete rational solution.

The modular programs are intended as **experimental consistency checks and visualization tools**. A matrix may fail to be invertible modulo $2^K$, so modular output should not automatically be interpreted as a proof of an exact rational denominator valuation.

## Repository Structure

```text
Sandpile-Group-2Adic-Invariant/
├── README.md
├── LICENSE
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

## File Guide

### Documentation

- `docs/01_Assignment_Prompt.pdf` contains the original project statement.
- `docs/02_Final_Research_Report.pdf` contains the definitions, computed tables, conjecture, proofs, and computational methodology.

### Mathematica notebooks

- `01_laplacian_exact_solver.nb` interactively constructs the reduced Laplacian and solves the system exactly.
- `02_example_3x5_grid.nb` provides a compact worked example for the $3\times5$ grid.
- `03_invariant_valuation_analysis.nb` computes $L(m,n)$, extracts $\nu_2(L(m,n))$, and checks the odd-square formula.
- `04_valuation_data_tables.nb` evaluates all ordered odd pairs from $\{3,5,7,9,11,13,15\}$ and produces a formatted table.

### Python scripts

- `padic_modular_solver.py` performs experimental 2-adic modular calculations and data extraction.
- `heatmap_generator.py` generates heatmaps of local 2-adic denominator valuations.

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

The interactive notebook requests numerical values of $m$ and $n$. Canceling an input dialog leaves `$Canceled` in the symbolic expression, so both dimensions should be entered before the remaining cells are evaluated.

### Python workflow

From the repository root, run:

```bash
python src/python/padic_modular_solver.py
```

To generate a heatmap, run:

```bash
python src/python/heatmap_generator.py
```

Check the configuration variables near the beginning of each script before running a large grid. Generated CSV files and images should be stored under `data/` in the appropriate subdirectory.

## Reproducibility Notes

- Exact rational arithmetic is required to determine $L(m,n)$. Floating-point solutions do not reliably preserve denominator information.
- Exact computation becomes expensive as $mn$ grows because intermediate numerators and denominators can become very large.
- The modular solver is useful for testing predicted 2-adic behavior, but its output should be compared with exact arithmetic whenever feasible.
- The general rectangular formula remains conjectural outside the cases proved in the report.

## Documentation

The complete mathematical discussion is available in:

- [`docs/01_Assignment_Prompt.pdf`](docs/01_Assignment_Prompt.pdf)
- [`docs/02_Final_Research_Report.pdf`](docs/02_Final_Research_Report.pdf)

The final report includes the main data table, verification of the odd-square pattern, the conjectural rectangular formula, the Fibonacci proof for $2\times n$, the proof of the $m=3$ spike case, and heatmap-based computational observations.

## Citation

If this repository is useful in academic work, please cite the accompanying report:

```bibtex
@misc{he_sandpile_2adic,
  author      = {Hankun He},
  title       = {2-Adic Valuations of a Sandpile Group Invariant on Wired Rectangular Grids},
  institution = {Guangdong Technion-Israel Institute of Technology},
  note        = {Research project and accompanying software}
}
```

## License

See the [`LICENSE`](LICENSE) file for the license applied to this repository.

## Project Status

This repository records a completed student research project together with its supporting computational materials. The general odd-rectangle formula is an experimentally supported conjecture, while the specific proofs described above are presented in the final research report.
