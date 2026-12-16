# Finite alignment frontiers for the binary edit distance constant

**Jiarui Xu · Working paper · 16 December 2026**

[Paper](paper/main.pdf) · [Source](paper/main.tex) · [Parameters](replay/edit91/full66.json) · [Final integer check](replay/edit91/evidence/candidate66/summary.json) · [Second checker](replay/editaudit/rectangle/certificate66.json)

For independent uniform binary strings, with unit insertion, deletion and substitution costs, the proposed bound is $C_{91}>27503791/100000000$. It builds on the canonical frontier of [Kawane](https://doi.org/10.5281/zenodo.25249430). See Theorem 1 for the claim, Sections 2–4 for the mathematical argument and Sections 5–6 for the computation and the exact scope of the formal checks.

## Replay

Use a fresh output directory for each run. The commands below start in this directory. The full computation uses little-endian Linux, Python 3.11 or later and a C++20 compiler with OpenMP. The small checks do not read the large graph.

~~~sh
python3 -B replay/edit91/tiny.py
python3 -B replay/edit91/parameters.py
python3 -B replay/editaudit/validate.py
python3 -B replay/edit91/replay.py 66 "$HOME/c91-sample" --smoke
~~~

The main proof uses the exact integers in the parameter file. Exploratory floating-point runs and the unsuccessful case in the candidate5 folder are separate from this proof. Allow 60 GiB of free storage and 64 GiB of host memory for the large replay. First run the generator, then the second checker.

~~~sh
D="$HOME/c91-square"
python3 -B replay/edit91/replay.py 66 "$D" --threads 12
OMP_NUM_THREADS=4 python3 -B replay/editaudit/rectangle/check.py "$D/graph" 6 \
  --solution "$D/weights" --vector generated.bin \
  --parameters replay/edit91/full66.json
~~~

For CUDA generation, add `--cuda` to the first command and change `generated.bin` to `cuda.bin` in the second. The accelerated run used a 32 GiB RTX 5090, NumPy 2.2.6, cuda-bindings 12.9.4 and NVRTC 12.8. [CPU](replay/edit91/evidence/replays/66cpu/pass.json) and [GPU](replay/edit91/evidence/replays/66/pass.json) results agree byte for byte. The CPU run used an existing graph and independently generated the potential. Both paths use CPU row checks.

## Formal scope

[Result.lean](replay/edit91/Result.lean) proves a conditional implication, including a strict integer power comparison. Its hypotheses require a tree with the appropriate leaves, budgets and product identity. See the [exported statements](replay/edit91/evidence/kernel/terms.txt). Use Lean 4.36.0. The second command additionally uses leanchecker, leanexport 3.1.0 and Nanoda 0.4.17.

~~~sh
python3 -B replay/edit91/prove.py "$HOME/c91-lean"
python3 -B replay/edit91/prove.py "$HOME/c91-checkers" --fresh --external
~~~

The negative controls deliberately alter an exponent. The surrounding checks should succeed by rejecting those inputs. No external confirmation is claimed. The [AI statement](paper/main.pdf#page=15) covers the proof development, search, computation and preparation of the paper. The large graph and vector are regenerated locally.

To typeset the paper, run pdfLaTeX on `main.tex` in `paper/`, then BibTeX on `main` and pdfLaTeX three more times.
