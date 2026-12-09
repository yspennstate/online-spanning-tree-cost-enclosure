# Programs for "The limiting cost of an online spanning tree lies in [1.8939, 1.8959] ..."

All commands are run from the directory containing `main.tex`. Python 3.8+ standard library and g++ (C++17); `identity_check.py` also needs python-flint.

| Claim in the paper | Program | Output | Time |
|---|---|---|---|
| Prop. 3.5 (four-size inequality), Remark 3.6 | `g++ -O3 -std=c++17 code/hu23_quartet.cpp -o quartet && ./quartet 100000 33575 cov 14765 5170 2000 > data/hu23_cubic.txt` | `data/hu23_cubic.txt` | 35 s |
| Remark 3.3 (P > 0), U(delta_1), exact values of the slack | `python3 code/cubic_independent.py 600 20261209 data/cubic_points.txt > data/cubic_independent.txt` | `data/cubic_independent.txt`, `data/cubic_points.txt` | 10 s |
| Remark 3.6 (the C++ expression equals z_2^2 S as a rational function of (x,y,z)) | `cd code && python3 identity_check.py > ../data/identity_check.txt` (needs python-flint: `pip install python-flint`; tested with 0.9.0) | `data/identity_check.txt` | 10 s |
| Remark 3.6 (exact values inside the C++ enclosures) | `g++ -O2 -std=c++17 -Icode code/cubic_harness.cpp -o harness && ./harness data/cubic_points.txt > data/cubic_harness.txt` | `data/cubic_harness.txt` | 1 s |
| Theorem 1.2, Remark 4.4 (prefix) | `g++ -O3 -std=c++17 code/hu23_policy_prefix.cpp -o prefix && ./prefix data/hu23_policy768.tsv 6 56 > data/hu23_policy768.prefix` | `data/hu23_policy768.prefix` | 8 s |
| Theorem 1.2, Remark 4.4 (completion and total) | `cd code && python3 hu23_policy_tail.py ../data/hu23_policy768.prefix > ../data/hu23_policy768.txt` (imports `hu23_policy.py`) | `data/hu23_policy768.txt` | 1 s |
| Remark 4.4 (independent floating-point check) | `g++ -O2 -std=c++17 code/policy_float.cpp -o pf && ./pf data/hu23_policy768.tsv 6 56 > data/policy_float_768.txt` | `data/policy_float_768.txt` | 25 s |
| Remark 5.3, Thm 1.3(b),(c) (0.9175, unconditional 0.897, constant 27, v, kappa) | `python3 code/constants.py > data/constants.txt` | `data/constants.txt` | 1 s |
| Remark 5.3 (exact C_n^P, C_n^R for small n; check of Thm 1.1) | `python3 code/finite_values.py 22 6 > data/finite_values.txt` | `data/finite_values.txt` | 4 s |
| Remark 5.3 (exact C_n^P for n <= 86) | `g++ -O3 -std=c++17 code/cp_exact.cpp -o cp_exact && ./cp_exact 2 86 1 > data/cp_exact.txt` | `data/cp_exact.txt` | 9 min |
| Remark 5.3 (extrapolation; numerical evidence only) | `python3 code/cp_extrapolate.py data/cp_exact.txt > data/cp_extrapolation.txt` | `data/cp_extrapolation.txt` | 1 s |

`hu23_*` are the certificate programs; the other programs are independent cross-checks written from the formulas in the paper.

Input: `data/hu23_policy768.tsv` (40 rows of 768 integer scores in units of 1e-7), SHA-256
`494b67f465cc30606e47039c195f3932e8b4171eacefeb912d9aa19ff594b56d`. It is the only input of the certificate of
Theorem 1.2; every other file in `data/` is an output of a command above.
