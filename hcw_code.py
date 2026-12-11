"""
Reproduces the numerical results of Section 7 of
"Minimal input cardinality and actuator selection for positive
controllability of linear systems".

  * Table 2: positively controllable subsets of the six-thruster layout.
  * Table 3: minimum-Delta-v transfers near the ISS (linear programs).
  * Corollary 7.3: a numerical sanity check of the misalignment margin.
  * Figure 1: fig1_hcw_maneuver.pdf

Requirements: numpy, scipy, matplotlib.   Run:  python hcw_code.py
"""
import itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation

# ---------------------------------------------------------------- model
MU = 3.986004418e14          # m^3/s^2
RE = 6378.137e3              # m
ALT = 420e3                  # m
A_ORB = RE + ALT
W = np.sqrt(MU / A_ORB**3)   # mean motion (rad/s)
PERIOD = 2 * np.pi / W

A = np.zeros((6, 6))
A[:3, 3:] = np.eye(3)
A[3, 0], A[3, 4] = 3 * W**2, 2 * W
A[4, 3] = -2 * W
A[5, 2] = -W**2

# left eigenvectors (Section 7.2, Step 1)
W0 = np.array([2 * W, 0, 0, 0, 1, 0])
WI = np.array([[-3j * W, 0, 0, 1, -2j, 0],
               [0, 0, 1j * W, 0, 0, 1]])
assert np.allclose(W0 @ A, 0) and np.allclose(WI @ A, 1j * W * WI)


def B_of(F):
    return np.vstack([np.zeros((3, F.shape[1])), F])


def pos_span(M, tol=1e-9):
    """Lemma 2.1(c): rank M = s and there is x >= 1 with M x = 0."""
    s, k = M.shape
    if np.linalg.matrix_rank(M, tol=tol) < s:
        return False
    r = linprog(np.zeros(k), A_eq=M, b_eq=np.zeros(s), bounds=[(1, None)] * k)
    return r.status == 0


def pos_ctrl(F):
    """Theorem 3.2(ii) for the HCW system with thrust directions F (3 x m)."""
    B = B_of(F)
    return pos_span((W0 @ B)[None, :]) and np.linalg.matrix_rank(WI @ B, tol=1e-9) == 2


def v_pair(theta_deg):
    t = np.deg2rad(theta_deg)
    return np.array([[0, 0], [np.cos(t), -np.cos(t)], [np.sin(t), np.sin(t)]])


# ---------------------------------------------------------------- Table 2
E = np.eye(3)
F6 = np.hstack([E, -E])
NAMES = ['+x', '+y', '+z', '-x', '-y', '-z']
print(f"omega = {W:.4e} rad/s, period = {PERIOD/60:.2f} min\n")
print("Table 2: positively controllable subsets of {+-x,+-y,+-z}")
for r in range(1, 7):
    ok = [[NAMES[j] for j in S] for S in itertools.combinations(range(6), r)
          if pos_ctrl(F6[:, S])]
    print(f"  |S|={r}: {len(ok)}  {ok if r <= 3 else ''}")
for j in range(6):
    keep = [k for k in range(6) if k != j]
    print(f"  loss of {NAMES[j]}: still positively controllable = {pos_ctrl(F6[:, keep])}")

# ---------------------------------------------------------------- Table 3
def plan(F, x0, xf, tf=PERIOD, dt=30.0, umax=2e-3):
    """Minimum total Delta-v with 0 <= u_j <= umax, zero-order hold."""
    B = B_of(F)
    n, m = B.shape
    M = np.zeros((n + m, n + m))
    M[:n, :n], M[:n, n:] = A, B
    Em = expm(M * dt)
    Ad, Bd = Em[:n, :n], Em[:n, n:]
    N = int(round(tf / dt))
    G = np.zeros((n, N * m))
    P = np.eye(n)
    for k in range(N - 1, -1, -1):
        G[:, k * m:(k + 1) * m] = P @ Bd
        P = Ad @ P
    scale = np.array([1, 1, 1, 1 / W, 1 / W, 1 / W])
    r = linprog(np.full(N * m, dt), A_eq=G * scale[:, None], b_eq=(xf - P @ x0) * scale,
                bounds=[(0, umax)] * (N * m), method='highs')
    if r.status == 2:          # the linear program is infeasible
        return None
    if r.status != 0:          # numerical failure: do not report it as infeasible
        raise RuntimeError(f"linear program failed: {r.message}")
    U = r.x.reshape(N, m)
    X = [x0]
    for k in range(N):
        X.append(Ad @ X[-1] + Bd @ U[k])
    return dict(U=U, X=np.array(X), dv=U.sum(0) * dt, dt=dt)


x0 = np.array([0, -1000.0, 150, 0, 0, 0])
xf = np.array([0, -200.0, 0, 0, 0, 0])
cases = {'six thrusters': F6,
         '{+y,-y,+z}': np.column_stack([E[:, 1], -E[:, 1], E[:, 2]]),
         'V pair 15 deg': v_pair(15), 'V pair 30 deg': v_pair(30),
         'V pair 45 deg': v_pair(45), 'V pair 60 deg': v_pair(60),
         '{+y,-y}': np.column_stack([E[:, 1], -E[:, 1]]),
         '{+y,+z}': np.column_stack([E[:, 1], E[:, 2]])}
print("\nTable 3: minimum-Delta-v transfer")
results = {}
for name, F in cases.items():
    res = plan(F, x0, xf)
    results[name] = res
    dv = "infeasible" if res is None else f"{res['dv'].sum():.3f} m/s"
    print(f"  {name:15s} Prop. 7.1 satisfied = {pos_ctrl(F)!s:5s}  total dv = {dv}")

# ---------------------------------------------------------------- Corollary 7.3
rng = np.random.default_rng(0)
FV = v_pair(30)
fails = 0
for _ in range(20000):
    G = []
    for j in range(2):
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        ang = np.deg2rad(29.9) * rng.random()
        G.append(Rotation.from_rotvec(axis * ang).apply(FV[:, j]))
    fails += not pos_ctrl(np.array(G).T)
print(f"\nCorollary 7.3: failures under random misalignment < 29.9 deg: {fails}/20000")

# ---------------------------------------------------------------- Figure 1
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'Times New Roman'],
                         'mathtext.fontset': 'stix', 'pdf.fonttype': 42, 'font.size': 8.5})
    fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.35), constrained_layout=True)
    for key, c, ls, lab in [('V pair 30 deg', '#2a78d6', '-', 'V pair (2 thrusters)'),
                            ('{+y,-y,+z}', '#eb6834', '--', r'$\{+y,-y,+z\}$ (3 thrusters)')]:
        X = results[key]['X']
        t = np.arange(len(X)) * 30.0 / PERIOD
        ax[0].plot(X[:, 1], X[:, 0], color=c, ls=ls, lw=1.4, label=lab)
        ax[1].plot(t, X[:, 2], color=c, ls=ls, lw=1.4)
    U = results['V pair 30 deg']['U']
    t = np.arange(len(U) + 1) * 30.0 / PERIOD
    cum = np.vstack([np.zeros(2), np.cumsum(U * 30.0, axis=0)])
    ax[2].plot(t, cum[:, 0], color='#2a78d6', lw=1.4, label=r'$u_1$ prograde')
    ax[2].plot(t, cum[:, 1], color='#1baf7a', lw=1.4, ls=':', label=r'$u_2$ retrograde')
    ax[0].plot([-1000], [0], 'o', ms=5, color='k'); ax[0].annotate('start', (-1000, 0), (-960, -22), fontsize=7.5)
    ax[0].plot([-200], [0], 's', ms=5, color='k'); ax[0].annotate('hold point', (-200, 0), (-470, -22), fontsize=7.5)
    for a_ in ax:
        a_.grid(color='#e6e5e1', lw=0.5); a_.set_axisbelow(True)
        for sp in ('top', 'right'): a_.spines[sp].set_visible(False)
    ax[0].set(xlabel=r'along-track $y$ (m)', ylabel=r'radial $x$ (m)', title='(a) in-plane path')
    ax[1].set(xlabel='time (orbits)', ylabel=r'cross-track $z$ (m)', title='(b) out-of-plane motion')
    ax[2].set(xlabel='time (orbits)', ylabel=r'cumulative $\Delta v$ (m/s)', title=r'(c) V pair: cumulative $\Delta v$')
    ax[2].legend(fontsize=7, loc='lower right', bbox_to_anchor=(1.0, 0.12), frameon=False)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='outside lower center', ncol=2, frameon=False)
    fig.savefig('fig1_hcw_maneuver.pdf')
    print("Figure written to fig1_hcw_maneuver.pdf")
except ImportError:
    pass
