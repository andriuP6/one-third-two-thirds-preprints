# Insertion slots and couplings for linear extensions

The paper studies insertion and deletion, interval contraction, and
Schützenberger promotion for uniform linear extensions.

## Build and verify

From this directory, run the following with Tectonic and Python 3.9 or later.

```sh
tectonic --keep-logs --color never couplings_convex_order_promotion.tex
python3 verify_couplings_convex_order_promotion.py
```

Tectonic may need to download the LaTeX bundle on the first build. The
standalone Python verifier uses exact integers and fractions. It checks
the witnesses, the rational comparison bounds, the promotion figure,
and the finite minimality claims. Run Python without `-O` to enable the
certificate assertions.
