# Documentation

A complete [doc](https://ljw20180420.github.io/rearr/) is available. See the [Get started](https://ljw20180420.github.io/rearr/get_started.html) part of the [doc](https://ljw20180420.github.io/rearr/) to be familiar with `rearr` quickly.

# Install

```shell
$ pip install rearr
```

```shell
$ conda install bioconda::rearr
```

# Container

- https://quay.io/repository/biocontainers/rearr
- https://depot.galaxyproject.org/singularity

# TODO

```
- Can we realize chiemric wavefront?
- Output index starting from 0
- c++ built-in parallel
- c++ built-in microhomology correction
- Reusable scripts
  - Wrapper reusable script in vscode tasks.json
- Use SemVer
  - Add SemVer statements in README and documents
  - Use 2.0.0 as stable version

- [ ] deploy to 交我算生信平台
- [ ] deploy to galaxy
- [ ] improve BWT-SW and apply it to the sgRNA library demultiplex and genome-wide CRISPR
    - [ ] regex DFA and NFA
    - [ ] SIMD
    - [ ] prune resembling repeat alignment
    - [ ] statistic algorithm
    - [ ] decrease memory usage by record DNA in 2bit
    - [ ] load suffix array into memory
- [ ] list bad examples in benchmark
- [ ] Write core functions in c++
- [ ] Add assumption check for gap penalty.
- [ ] Resemble outputs of previous software
- [ ] Use small genome data to recover genome test.
- [ ] compare with divide-and-conquer
- [ ] modulerize demultiplex
- [ ] add manim to show the core algorithm of rearr
- [ ] add method to search genome-wide off-target for sequences not found in sgRNA libraries
- [ ] add benchmark to demultiplex
- [ ] add github wiki
- [ ] other CDCI support by github (git -> github cli -> github docs|skills|support|community)
- [ ] convert alg to sam
```
