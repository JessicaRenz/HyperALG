# HyperALG
[![Tests](https://github.com/JessicaRenz/HyperALG/actions/workflows/tests.yml/badge.svg)](https://github.com/JessicaRenz/HyperALG/actions/workflows/tests.yml)

Code for the paper *An Algebraic Approach to Evolutionary Accumulation Models* (Renz, Witt and Johnston, [arXiv:2511.06999](https://arxiv.org/abs/2511.06999)).

An Algebraic Approach to Evolutionary Accumulation Models: Creating a set of polynomial equations for given cross-sectional data, whose solution set describes all possible transition parameters to that system. 

<img width="774" height="543" alt="overview" src="https://github.com/user-attachments/assets/83fc42f2-4593-4756-b530-1432266eaf0f" />


## Requirements
HyperALG is written in Julia. It was tested with **Julia 1.13** (the versions of all dependencies are pinned in `Manifest.toml`); Julia can be installed from https://julialang.org/downloads/. 

The dependencies (`Oscar.jl`, `DelimitedFiles.jl`) are declared in `Project.toml`. Install them once from the repository folder:
```
git clone https://github.com/JessicaRenz/HyperALG.git
cd HyperALG
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```
The first installation and the first run take several minutes, because `Oscar.jl` is large and has to be precompiled. 

## Running HyperALG
Run HyperALG from the command line and pass the path to your data set:
```
julia --project=. run_HyperALG.jl input/toy.txt
```
- `--project=.` makes Julia use the dependencies of this repository. If you call the script from another folder, point it to the repository instead, e.g. `julia --project=path/to/HyperALG path/to/HyperALG/run_HyperALG.jl my_data.txt`.
- The data set can be stored anywhere; relative paths are interpreted relative to the folder you call the command from.
- Optionally, an output directory can be given as second argument: `julia --project=. run_HyperALG.jl input/toy.txt results/`; By default, the results are written to `output/` in the current folder.

The example data sets `toy.txt` and `ovarian.txt` used in the paper are stored in the folder `input/`.

### Input format
 The input is a text file containing cross-sectional data as a list of binary strings, one sample per line, for example:
 ```
001
001
100
101
```
- All lines must have the same length `L` (the number of features); `L` is inferred from the first non-empty line. At least `L=2` is required.
- Only the characters `0` and `1` are allowed. Empty lines and surrounding whitespace are ignored; Windows line endings are fine.
- If a line does not satisfy these rules, HyperALG stops with an error message that names the line.
  
 Some functions in this code originally come from HyperHMM https://github.com/StochasticBiology/hypercube-hmm/tree/main and were transferred to Julia. The functions to which this applies are marked in the source code.
 ## Output
HyperALG writes the three text files `polynomials_[dataset.txt]`, `a_variables_[dataset.txt]` and `b_variables_[dataset.txt]` to the output directory (default:`output/`).
- **polynomials_[...].txt** In this output you can find the final set of polynomials describing the evolutionary process given the data. Setting all of them `= 0` gives you the set of polynomial equations that the transition parameters need to fulfill. The variables `a[i]` describe the forward transitions and the variables `b[i]` the backwards proportions.
- **a_variables_[...].txt** This file contains a table that shows the assignment of the `a[i]` to the edges in the hypercube. The first line is a header. The first column contains the name of the variable, the second and third contain the start node and the end node of the corresponding edge as binary strings (e.g. `0011`), respectively.
- **b_variables_[...].txt** This file contains a table that shows the assignment of the `b[i]` to the edges in the hypercube. The first line is a header. The first column contains the name of the variable, the second and third contain the start node and the end node of the corresponding edge as binary strings (e.g. `0011`), respectively. 

## Runtime and memory
The number of terms in the polynomials grows by a factor of about 15 with every additional feature. The following values were measured for data sets that contain every node of the hypercube (on a laptop, without the time for loading `Oscar.jl`):

| L | polynomials | variables | terms | runtime | memory | size of the output file |
|---|---|---|---|---|---|---|
| 3 | 9 | 18 | 149 | < 1 s | ~2 GB | < 1 KB |
| 4 | 28 | 56 | 2 306 | < 1 s | ~2 GB | 50 KB |
| 5 | 75 | 150 | 31 963 | < 1 s | ~2 GB | 1 MB |
| 6 | 186 | 372 | 465 073 | 4 s | ~2 GB | 18 MB |
| 7 | 441 | 882 | 7 444 798 | 2 min | ~13 GB | 340 MB |

About 2 GB of memory are needed for `Oscar.jl` itself. For `L = 8`, the polynomials would need more than 100 GB of memory, so HyperALG is currently limited to `L ≤ 7`.

## Tests
Run the tests from the repository folder with `julia --project=. test/runtests.jl`. They are also run automatically on GitHub for every push.

## Case Studies
The folder `Case Studies` contains the code we used for the case studies in the corresponding paper. It has its own Julia environment (`Case Studies/Project.toml` and `Manifest.toml`), because it needs additional packages (`Optim.jl`, `CSV.jl`, `DataFrames.jl`). Install them once from the repository folder:
```
julia --project="Case Studies" -e 'using Pkg; Pkg.instantiate()'
```
The results in the paper were computed with `Optim.jl` 1.x. Version 2.x gives different results for the same starting values, so please use this environment. 

### Data sets

- `input/toy.txt` contains the data to the small toy example for `L=3` in the paper.
- `input/ovarian.txt` contains the data we used for the cancer case study for `L=4` in the paper. The features describe the presence or absence of chromosomal aberrations in 87 samples of ovarian cancer patients: Feature 1: `8q+`, Feature 2: `3q+`, Feature 3: `5q-` and Feature 4: `4q-`. These labels indicate the index of the chromosome where the mutation occurs, as well as the chromosomal arm (p or q). A + indicates addition while - denotes a loss.

### Ovarian_L4.jl
Creates the 28 HyperALG polynomials for `input/ovarian.txt` and substitutes the transition parameters estimated by HyperLAU (https://github.com/JessicaRenz/HyperLAU), HyperTraPS (https://github.com/StochasticBiology/hypertraps-ct) and HyperHMM (https://github.com/StochasticBiology/hypercube-hmm) (Table 1 of the paper). It prints the values of all polynomials at these parameters, i.e. the deviations from zero in Table 3 of the paper. Run it from the repository folder:
```
julia --project="Case Studies" "Case Studies/Ovarian_L4.jl"
```

### optimizing_a_b.jl and run_optimizations.sh
`optimizing_a_b.jl` contains the 28 polynomials for `ovarian.txt` and minimizes the sum of their squares with BFGS (`Optim.jl`, default settings, no bounds on the variables). Starting values for `a[1..28]` and `b[1..28]` are passed as two comma-separated lists. Each run appends one line to `results_optimization.csv` in the current folder, with the columns `a0[1..28], b0[1..28]` (starting values), `converged`, `minimum_value`, `iterations`, `a[1..28], b[1..28]` (result).

Example (start at 0.5 for all variables), run inside `Case Studies`:
```
cd "Case Studies"
v=$(printf '0.5,%.0s' {1..27})0.5
julia --project=. optimizing_a_b.jl $v $v
```
`run_optimizations.sh` calls `optimizing_a_b.jl` for 373 different starting values (a uniform grid, "random" values and linear ranges). Run it inside `Case Studies` with `JULIA_PROJECT=. bash run_optimizations.sh`. Note that the "random" starting values all use the same value for every variable. Running the script appends to the existing `results_optimization.csv`; rename or move that file first if you want to keep it unchanged. 

### results_optimization.csv
The results of the optimization used in the paper. Line 1 is the header. Lines 2-253 come from earlier runs of `run_optimizations.sh` that were stopped early and repeat lines 254-626 (line 254 onwards is the complete run with 373 starting values). The values in the paper are taken from:

| Paper | Line | Starting values |
| --- | --- | --- | 
| HyperALG1 | 62 | `a0 = b0 = 0.5` |
| HyperALG2 | 63 | `a0 = 0.5`, `b0 = 0.6` |
| HyperALG3 | 2 | `a0 = b0 = 0` |

Because the optimization is unbounded, the resulting `a[i]` and `b[i]` can lie outside of `[0,1]`. For the paper, they were clipped to `[0,1]`.

### evaluation_optim.jl
Clips the optimized values in `results_optimization.csv` to `[0,1]`, substitutes them into the polynomials and writes the values of all 28 polynomials to `deviations.csv` and `deviations_rounded_8digits.csv` (one line per line of `results_optimization.csv`). It expects the polynomials in a file `polynomials.txt` in the current folder. Create it from the repository folder and then run the script inside `Case Studies`: 
```
julia --project=. run_HyperALG.jl input/ovarian.txt
cp output/polynomials_ovarian.txt "Case Studies/polynomials.txt"
cd "Case Studies"
julia --project=. evaluation_optim.jl
```
## Citation
If you use HyperALG, please cite:

Renz, J., Witt, F., and Johnston, I.G., 2025. An Algebraic Approach to Evolutionary Accumulation Models. arXiv:2511.06999.

## References
Data source:

Knutsen, T., Gobu, V., Knaus, R., Padilla‐Nash, H., Augustus, M., Strausberg, R.L., Kirsch, I.R., Sirotkin, K. and Ried, T., 2005. The interactive online SKY/M‐FISH & CGH database and the Entrez cancer chromosomes search database: linkage of chromosomal aberrations with the genome sequence. Genes, Chromosomes and Cancer, 44(1), pp.52-64.
