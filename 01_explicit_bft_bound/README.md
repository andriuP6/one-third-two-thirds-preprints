# An explicit improvement of the Brightwell–Felsner–Trotter bound

This paper proves that every finite poset that is not a chain has balance
constant strictly larger than `(5 - sqrt(5))/10 + 530/10^6`.

## Build and verify

From this directory, run the following commands with Tectonic and Python 3.9 or later.

```sh
tectonic --keep-logs --color never explicit_bft_bound.tex
python3 verify_explicit_bft_bound.py
```

Tectonic may need to download the LaTeX bundle on the first build. The
verifier uses only the Python standard library and runs independently of the
LaTeX build. Run Python without `-O` to enable the certificate assertions.

The verifier checks the 3,500 one-step intervals and their two residual
endpoints, all 71,021 antichain cells, and the final strict comparisons with
137. It uses exact `fractions.Fraction` arithmetic throughout.
