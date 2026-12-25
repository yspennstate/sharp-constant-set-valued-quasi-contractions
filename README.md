# The sharp constant for set-valued quasi-contractions in metric and strong b-metric spaces

Zenodo: [doi:10.5281/zenodo.24645928](https://doi.org/10.5281/zenodo.24645928) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics, The Hebrew University of Jerusalem.

A set-valued map F with closed bounded values is a quasi-contraction with constant k if the Hausdorff distance
between F(x) and F(y) is at most k times the largest of d(x,y), d(x,F(x)), d(y,F(y)), d(x,F(y)) and d(y,F(x)).
Amini-Harandi proved that such a map on a complete metric space has a fixed point when k < 1/2, and whether
every k < 1 suffices was left open; Lu, He and Li extended existence to k < 3^(-1/3). The paper shows that 3^(-1/3) is the exact
threshold: on a fourteen-point metric space built from the dihedral group of order fourteen there is a
quasi-contraction with constant 3^(-1/3) and no fixed point. For strong b-metric spaces with coefficient h >= 1,
where d(x,z) <= d(x,y) + h d(y,z), the exact threshold is 1/max{(1+h)^(1/2), (1+2h)^(1/3)}. This answers an open
problem of Alsulami and Alarfaj, who proved existence for k < 1/(2h).

- `paper/main.tex`, `paper/main.pdf`: the paper (amsart, compiled with pdflatex).
- `verify.py`: checks the two examples (triangle inequality, Hausdorff distances, the five-term maximum, equality
  cases): the fourteen-point metric example in exact arithmetic, the strong b-metric examples for several values of h
  in 60-digit decimal arithmetic. Run `python verify.py`; it uses the standard library only, with `mpshim.py` beside it.
- `SHA256SUMS`: checksums of the files above.
