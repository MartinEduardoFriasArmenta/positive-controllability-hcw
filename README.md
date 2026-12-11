# Positive controllability of the Hill–Clohessy–Wiltshire equations with one-way thrusters

Code that reproduces the numerical results of Section 7 of the manuscript

> M.-E. Frías-Armenta, F. Verduzco, A. Alvarez-Parrilla, C. Yee-Romero,
> *Minimal input cardinality and actuator selection for positive controllability of linear systems*
> (submitted for publication, 2026).

The script studies a chaser spacecraft near a target in a circular orbit at 420 km
altitude (close to that of the International Space Station), driven by thrusters
that can only push (`u_j >= 0`).

## What the script does

| Output | Content |
|---|---|
| Table 2 | Which subsets of the six-thruster layout `{±x, ±y, ±z}` are positively controllable, and which single thruster losses are tolerated |
| Table 3 | Minimum-Δv transfers computed by linear programming, for eight thruster sets |
| Corollary 7.3 | Numerical sanity check of the misalignment margin of the "V pair" (20,000 random rotations) |
| Figure 1 | `fig1_hcw_maneuver.pdf`: in-plane path, cross-track motion and cumulative Δv |

Positive controllability is tested with the eigenvector criterion of the paper
(Theorem 3.2): a rank condition for every eigenvalue and, for every real
eigenvalue, a linear feasibility problem (Lemma 2.1(c)).

## Usage

```bash
pip install -r requirements.txt
python hcw_code.py
```

The run takes about one minute, most of it in the misalignment check. It prints
the tables to the terminal and writes `fig1_hcw_maneuver.pdf` in the current folder.

Tested with Python 3.13, NumPy 2.5, SciPy 1.18 and Matplotlib 3.11.

## Expected results

`expected_output.txt` contains the full terminal output and
`expected_fig1_hcw_maneuver.pdf` the figure. The main numbers are:

| Thruster set | Total Δv (m/s) |
|---|---|
| six thrusters `±x, ±y, ±z` | 0.267 |
| `{+y, -y, +z}` | 0.267 |
| V pair, θ = 15° | 0.762 |
| V pair, θ = 30° | 0.468 |
| V pair, θ = 45° | 0.413 |
| V pair, θ = 60° | 0.471 |
| `{+y, -y}` | infeasible |
| `{+y, +z}` | infeasible |

## Model and parameters

- Hill–Clohessy–Wiltshire equations in the LVLH frame: `x` radial, `y` along-track, `z` cross-track.
- `mu = 3.986004418e14 m^3/s^2`, Earth radius `6378.137 km`, altitude `420 km`;
  mean motion `1.1264e-3 rad/s`, period `92.97 min`.
- Transfer from rest at `(0, -1000, 150) m` to rest at `(0, -200, 0) m`
  in 186 intervals of 30 s (5580 s, approximately one orbit).
- Inputs piecewise constant (zero-order hold), `0 <= u_j <= 2 mm/s^2`.

## Files

| File | Description |
|---|---|
| `hcw_code.py` | The script |
| `requirements.txt` | Python dependencies |
| `expected_output.txt` | Reference terminal output |
| `expected_fig1_hcw_maneuver.pdf` | Reference figure |
| `CITATION.cff` | How to cite |
| `LICENSE` | MIT license |

## Citation

Please cite the manuscript above. This section will be updated with the journal
reference and DOI when the article is published.

## License

MIT; see `LICENSE`.
