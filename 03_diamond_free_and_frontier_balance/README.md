# Balanced pairs in diamond-free incomparability graphs and at their boundaries

The paper proves balance for diamond-free incomparability graphs and for
matched central edges with at most three asymmetric singletons. It includes
local guarantees for maximal antichains and width-two components of pairs.

## Build and verify

From this directory, run the following with Tectonic and Python 3.9 or later.

```sh
tectonic --keep-logs --color never diamond_free_and_frontier_balance.tex
python3 verify_diamond_free_and_frontier_balance.py
```

Tectonic may need to download the LaTeX bundle on the first build. The
standalone Python verifier uses exact integers and fractions. It checks
the diamond in Figure 1, the examples with 1,374 and 345 extensions, and
the finite inequalities used in the proof. Run Python without `-O`.
