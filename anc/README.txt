Linear combinations of translations on Collatz block paths
Computational supplement | Zhouzhen Xie | 13 December 2026

In this directory use Python 3.11 or later, with assertions enabled.

    python3 -B verify.py

The driver runs all 12 check_*.py scripts and compares their concatenated
output to results.txt. Only the standard library is required. The paper is
self-contained and does not import these files at compile time.

Section 2
---------
check_onebreak.py computes legal starts by congruences, checks individual
parity steps, integer kernels, slopes and translations for 189 finite words
and 567 starts. Of those 189 words, 45 give the target in (0,1). The rest
include shorter lengths outside the stated sufficient bound.
check_random.py counts 12,800 small rank tests and checks the rescaled
Cramer construction on legal words with L=36 n^2. It tests both fair
words and independent letters with B probability 1/3. The latter law
conditions on legality at the specified finite length. Samples do not
establish a probability limit.

Sections 3-5
------------
check_ladder.py uses the true factor 8 between columns, with a scaled
base and shorter lengths. It includes an all-B control. check_same.py
uses smaller positions as a second algebra check. check_windows.py tests
the three-interval assembly, the valuation tests and Bezout arithmetic.
These high-start tests do not verify the low-height hypotheses or the
conclusion about target size for every large length. check_lengths.py
tests the edge identities, interpolation and counting estimates. The
additional shifted-edge tests are cross-checks of the algebra.

Sections 6-8 and Appendices A-C
-------------------------------
check_partition.py stresses the finite partition. check_kernels.py tests
recurrences and transport. check_lower.py checks constants and unions.
check_primecost.py, check_prefixmass.py and check_repeat.py test finite
identities and selected inequalities. They do not prove the Subspace
Theorem estimates or asymptotics. Nothing in this supplement establishes
an infinite positive path. See the paper for the role of AI.
