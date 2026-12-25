# Exact Linear Systems and Certified Enclosures for the Escape Probability of One-Dimensional Excited Random Walks

Zenodo: [doi:10.5281/zenodo.25627150](https://doi.org/10.5281/zenodo.25627150) (all versions).

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Table of notation](main.pdf#page=17)

## Abstract

We compute the probability that a one-dimensional excited random walk never returns to its starting point. The cookie stacks are independent and identically distributed across sites, with expected total drift δ > 1. If all cookies after the first M are fair, the probability is given by an invertible M × M linear system. We express its entries by hypergeometric functions and give a series with truncation error O(N^(−1−δ)). With nonnegative drifts and possibly infinitely many biased cookies, a finite exit problem using 2K − 2 cookies gives two-sided bounds with error O(K^(−α)) for 0 < α < δ − 1. Swapping the last two cookies in (19/20, 9/10, 17/20) lowers the escape probability by more than 0.003188 at fixed total drift.

## Checking the six examples

Run this command from the repository root with Python 3.9 or later and assertions enabled.

```sh
python code/verify_erw.py
```

[The program](code/verify_erw.py) uses only the Python standard library and takes no inputs. Its [saved output](code/verify_output.txt) gives outward-rounded bounds for each of the six rows of Table 1.

For the first five rows, the program sums the series with interval arithmetic and checks the truncation error. The first two rows use the same cookies in different orders. The program verifies that the difference lies between 0.00318817923 and 0.00318817927.

The last row uses a finite exit problem at height 512. Floating-point arithmetic supplies candidate vectors. Interval arithmetic checks their residuals. The reported solve error concerns the lower exit probability. The full enclosure also allows for a return after the chain crosses the upper boundary.

## Building the paper

Keep [the glyph map](glyphtounicode.tex) beside the source. With Tectonic and its TeX resources installed locally, run

```sh
tectonic -C --untrusted --keep-logs -k --reruns 3 main.tex
```
