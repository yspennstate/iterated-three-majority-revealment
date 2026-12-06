# Bounds for the revealment of iterated three-majority

Yitzchak Shmalo

Let C_h be the least expected number of queries made by a zero-error randomized algorithm that computes iterated three-majority on 3^h independent fair bits. The paper proves

    (57/25)^h <= C_h <= K (2.4577)^h,

so the Garban–Steif revealment exponent sigma of iterated three-majority satisfies 0.1814892637 <= sigma <= 0.2498031822; in particular sigma < 1/4. The previous bounds were (9/4)^h and O(2.469731^h).

`main.tex` and `main.pdf` are the paper. The upper bound is certified by 806 integer weights and a finite dynamic program; the lower bound by a degree-twenty polynomial inequality checked in exact arithmetic (a degree-ten inequality with the smaller ratio 41/18 is checked the same way).

## Checks

Each command prints the lines stored under `expected/`.

```sh
g++ -O2 -std=c++17 code/lookahead.cpp -o lookahead
./lookahead 3 24577 10000 0 data/cluster_weights.txt - cluster       # expected/cluster_cpp.txt
python3 code/verify_window.py data/cluster_weights.txt 2.4577 --allow-hint 3 --cluster   # expected/cluster_python.txt
python3 code/ordered_lower.py --decic                                 # expected/ordered_lower_41.txt
python3 code/scalar_lower.py --c 18/41 --cross 19/60 --core 1/64 --phi 61/60,12/60,110/60,-213/60,90/60   # expected/scalar_lower_41.txt
PHI=$(sed -n 's/^phi=//p' data/cert_57_25.txt); CR=$(sed -n 's/^c=.* cross=//p' data/cert_57_25.txt)
python3 code/verify_deep.py 57/25 $CR $PHI                            # expected/verify1_57.txt
python3 code/scalar_lower.py --c 25/57 --cross $CR --core 1/256 --phi $PHI   # expected/verify2_57.txt
python3 code/kappa.py $PHI 1                                          # expected/kappa_57.txt
g++ -O2 -std=c++17 code/rate_fast.cpp -o rate_fast
./rate_fast 0 26                                                      # expected/rate_cluster.tsv
```

The first two programs check the upper-bound certificate independently of each other (837,246 states, least slack 2,095,625 at weight scale 10^12). The next two check the degree-ten inequality of Lemma 2 in two independent ways, and the three after them run the same two programs on the degree-twenty certificate of Lemma 3 (`data/cert_57_25.txt`, rational coefficients normalized so that P(1) = 1) and check P(t) >= t^2. `rate_fast` computes the optimal growth rate of the same class of algorithms in floating point (2.4576521 at height 26). It leaves out the two constant types, and it writes the line `mode 0: types 804, states 837244` to standard error, which `expected/rate_cluster.tsv` does not contain.

Line i of `data/cluster_weights.txt` is the weight of the i-th type in the order returned by `all_type` in `code/verify_window.py` (called as `all_type(2, True, 3, True)` by the command above, since `--cluster` sets `retain`); the first two lines are the constant types, with weight 0. Python 3 standard library and a C++17 compiler are the only requirements; the slowest check takes about fifteen minutes on one core.

## License

The paper (main.tex, main.pdf) is licensed under CC BY 4.0. The code in `code/` and the files in `data/` and `expected/` are licensed under the MIT License; see LICENSE.
