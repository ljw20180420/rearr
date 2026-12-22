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
- 从deploy_bioconda.sh去掉rm recipes/rearr/LICENSE.md recipes/rearr/run_test.sh || true
- can we realize chiemric wavefront?
- 匹配结果的index输出从0开始
- 内置并行
- 内置微同源矫正
- 用vscode task编写项目脚本
- 使用SemVer
  - README和文档加入SemVer说明
  - README和文档加入关于2.0.0才是稳定版本的说明(或者删除现有版本重新编号)
- 把json-schema加入vueflow
- 发布pypi包，再从pypi包发布bioconda包
- Use GNU autotools to install Rearrangement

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
