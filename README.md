# Alpha-Beta Pruning on Random Game Trees with Imperfect Move Ordering

Experimental data and code for the paper *"Alpha-Beta Pruning on Random
Game Trees with Imperfect Move Ordering"*.

The paper parameterises the move order in alpha-beta search on the uniform
`b`-ary game tree and shows how the asymptotic leaf-count exponent depends
on ordering quality, on two scales: absolute value noise and rank (Mallows)
noise. It settles, on the absolute scale and at both ends of the rank scale,
the question left open in the 1982 note on the alpha-beta branching factor.

## Layout

```
paper/    LaTeX sources (main.tex, sections, the appendices A_proofs.tex
          and 05_experiments.tex, references.bib), figdata/*.tex (TikZ
          figures generated from the data), and the compiled main.pdf
data/     canonical experiment CSVs (E1, E1x, E2, E3, E4, E4d, E5), the
          per-machine halves used to build the merged E1/E2 files
          (e1_host02.csv, e2_host02.csv, host01/), and per-experiment
          summaries (summary_E*.md)
code/     run_experiments.py (data generation), ordering.py (ordering
          models), make_figdata.py (summaries and figures), merge_hosts.py
          (E1/E2 merge), e2_consistent.py, e4d_e5_analysis.py,
          test_experiments.py
common/   searchlib: the small search library the code imports
```

## Reproducing

Python 3 with numpy. From the repository root:

```
cd code
python3 -m pytest -q          # tests
python3 run_experiments.py --help
```

The full experimental grids are expensive (the largest tree has about 134
million nodes); the paper, Appendix H, describes the grids, the pre-registered
criteria and the base seed. All random streams derive from the base seed
4600000 (see the `csvlog.seed` column in the CSV headers). The TikZ figures
in `paper/figdata` are generated from `data/` by `make_figdata.py` and are
not hand-edited.

## Note on the code

This repository is a self-contained copy of the project: the `sys.path`
adjustments in `code/*.py` point at `common/` one level above `code/` (in the
original project tree the library sat two levels up). The byte tag
`P46-order-v2` in `ordering.py` is part of the random-stream provenance and
must not be changed; it is an internal project identifier, not a reference to
any external system.

## Citation

Cite the paper (reference to be added on acceptance).

## License

Data and code: CC BY 4.0 (see LICENSE).
