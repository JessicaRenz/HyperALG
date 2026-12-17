# HyperALG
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
- `--project=.` makes Julia use the dependencies of this repository. If you call the script rom another folder, point it to the repository instead, e.g. `julia --project=path/to/HyperALG path/to/HyperALG/run_HyperALG.jl my_data.txt`.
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
- **a_variables_[...].txt** This file contains a table that shows the assignment of the `a[i]` to the edges in the hypercube. The first column contains the name of the variable, the second and third contain the start node and the end node of the corresponding edge, respectively.
- **b_variables_[...].txt** This file contains a table that shows the assignment of the `b[i]` to the edges in the hypercube. The first column contains the name of the variable, the second and third contain the start node and the end node of the corresponding edge, respectively. 

## Case Studies
The folder `Case Studies` contains the code we used for the case studies in the corresponding paper. Is has its own Julia environment (`Case Studies/Project.toml` and `Manifest.toml`), because it needs additional packages (`Optim.jl`, `CSV.jl`, `DataFrames.jl`). Install them once from the repository folder:
```
julia --project="Case Studies" -e 'using Pkg; Pkg.instantiate()'
```
The results in the paper were computed with `Optim.jl` 1.x. Version 2.x gives different results for the same starting values, so please use this environment. 

### Data sets

- `input/toy.txt` contains the data to the small toy example for `L=3` in the paper.
- `input/ovarian.txt` contains the data we used for the cancer case study for `L=4` in the paper. The features describe the presence or absence of chromosomal abberations in 87 samples of ovarian cancer patients: Feature 1: `8q+`, Feature 2: `3q+`, Feature 3: `5q-` and Feature 4: `4q-`. These labels indicate the index of the chromosome where the mutation occurs, as well as the chromosomal arm (p or q). A + indicates addition while - denotes a loss.

- ### Ovarian_L4.jl
Creates the 28 HyperALG polynomials for `input/ovarian.txt` and substitutes the transition parameters estimated by HyperLAU (https://github.com/JessicaRenz/HyperLAU), HyperTraPS (https://github.com/StochasticBiology/hypertraps-ct) and HyperHMM (https://github.com/StochasticBiology/hypercube-hmm) (Table 1 of the paper). It prints the values of all polynomials at these parameters, i.e. the deviations from zero in Table 3 of the paper. Run it from the depository folder:
```
julia --project="Case Studies" "Case Studies/Ovarian_L4.jl"
```

### optimizing_a_b.jl
For running this Julia code, the package `Optim.jl` needs to be installed. It takes the 28 polynomials we get when running `HyperALG.jl` on the dataset `ovarian.txt` and creates the sum of the squares of these. Minimizing the obtained function delivers us an estimated value for all veriables `a[i]` and `b[i]`. 



## References
Data source:

Knutsen, T., Gobu, V., Knaus, R., Padilla‐Nash, H., Augustus, M., Strausberg, R.L., Kirsch, I.R., Sirotkin, K. and Ried, T., 2005. The interactive online SKY/M‐FISH & CGH database and the Entrez cancer chromosomes search database: linkage of chromosomal aberrations with the genome sequence. Genes, Chromosomes and Cancer, 44(1), pp.52-64.
