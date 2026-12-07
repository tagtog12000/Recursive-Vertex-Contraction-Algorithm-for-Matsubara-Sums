# Recursive Vertex-Contraction Algorithm for Matsubara Sums

This repository provides a C++ implementation of the recursive vertex-contraction algorithm for evaluating Matsubara sums arising in finite-temperature many-body perturbation theory.

## Requirements

- C++ compiler supporting C++17.
- GCC compiler.
- GNU Quad-Precision Math Library (`libquadmath`) for quadruple-precision calculations.

## Compilation

Compile the source code using:

```bash
g++ -std=c++17 -O2 contract_numeric.cpp -lquadmath -o contract_numeric
```

## Input format

The program reads its input from standard input using the following format:

```text
mode precision beta n
L1 L2 ... Ln
R1 R2 ... Rn
eps1 eps2 ... eps(2n)
[auto]
```

Where:

- `mode`: calculation mode:
  - `r`: recursive evaluation of individual contraction paths.
  - `s`: evaluation with merging of equivalent contraction states.
  - `t`: analytic term generation.
- `precision`: numerical precision:
  - `d`: double precision.
  - `l`: long double precision.
  - `q`: quadruple precision.
- `beta`: inverse temperature.
- `n`: number of vertices.
- `L` and `R`: diagram connectivity lists.
- `eps`: energy values associated with the diagram lines.
- `auto`: optional automatic handling of vanishing denominators.

## Example

Consider the following input:

```text
s q 1.0 2
2 1
2 1
0.5 -0.5 0.3 -0.3
auto
```

This example uses the merged-state recursive mode, quadruple precision, inverse temperature \(\beta=1\), and a two-vertex diagram.

## Execution

Save the input in a file named `input.txt`, then run:

```bash
./contract_numeric < input.txt
```

On Windows:

```powershell
.\contract_numeric.exe < input.txt
```

## Scientific context

The implementation is designed to evaluate finite-temperature Matsubara sums using recursive contractions of neighboring vertices in vacuum Feynman diagrams.

The algorithm is intended for applications in finite-temperature many-body perturbation theory and diagrammatic calculations of interacting quantum systems.

## Citation

If you use this code in scientific work, please cite the associated article:

*A recursive symbolic algorithm for evaluating imaginary-time integrals in many-body perturbation theory.*

## Author

Tag Mohamed Amine

Université Echahid Cheikh Larbi Tebessi, Tébessa, Algeria.
