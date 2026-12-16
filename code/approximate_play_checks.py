"""Exact checks for "How far can approximate play depart from backward induction?".

Python 3.10 or later, standard library only.  All game computations use exact
rational arithmetic (fractions.Fraction); nothing is simulated.

The program

1. builds the games of the paper as explicit finite trees with behavioural
   strategies and checks, at every node and for every player, that the strict
   incentive gap holds and that the gain from the best unilateral continuation
   strategy is at most epsilon (full epsilon-subgame perfection);
2. evaluates the depth recursion of Theorem 2 exactly for small depths and with
   outward rounding for long ones (first depth at which the bound reaches one);
3. checks the combinatorial bound of Lemma 8 (the slot count) by enumerating
   every order of first visits and representative positions for small n and T;
4. writes the two tables of the paper and a log of all printed values.

Run from the folder code/:  python approximate_play_checks.py
Outputs: ../results/approximate_play_checks.txt (the printed log),
         ../results/table_coefficients.tex and ../results/table_depth.tex.
Assertions must be enabled (do not use python -O).
"""
from fractions import Fraction as F
from itertools import product
from math import comb, log
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, '..', 'results')
LOG = []


def out(*items):
    """Print a line and keep it for the log file."""
    line = ' '.join(str(i) for i in items)
    print(line)
    LOG.append(line)


# ---------------------------------------------------------------------------
# Finite perfect-information trees with behavioural strategies
# ---------------------------------------------------------------------------
class Leaf:
    """Terminal history with a payoff vector in [0,1]^n."""

    def __init__(self, payoff):
        self.payoff = list(payoff)


class Node:
    """Decision node: `mover` chooses `correct` (the backward-induction child)
    with probability 1-p and `wrong` with probability p."""

    def __init__(self, mover, correct, wrong, p):
        self.mover, self.correct, self.wrong, self.p = mover, correct, wrong, F(p)


def evaluate(tree, n, delta, eps, stats=None):
    """Return (bi, actual, best, miss, depth) for the subtree.

    bi     -- backward-induction payoff vector,
    actual -- expected payoff vector under the profile,
    best   -- for each player, the value of a best unilateral continuation
              strategy against the others' behaviour (full deviations),
    miss   -- probability of leaving the backward-induction path,
    depth  -- largest number of decisions on a path.
    Asserts the strict gap delta at every node and full regret at most eps
    for every player at every node (every subgame)."""
    if stats is None:
        stats = {'max_regret': F(0), 'nodes': 0}
    if isinstance(tree, Leaf):
        v = list(tree.payoff)
        assert all(0 <= z <= 1 for z in v)
        return v, v, v, F(0), 0
    i, p = tree.mover, tree.p
    assert 0 <= p <= 1
    bc, ac, sc, qc, dc = evaluate(tree.correct, n, delta, eps, stats)
    bw, aw, sw, qw, dw = evaluate(tree.wrong, n, delta, eps, stats)
    assert bc[i] - bw[i] >= delta, 'strict gap fails'
    actual = [(1 - p) * u + p * w for u, w in zip(ac, aw)]
    best = [(1 - p) * u + p * w for u, w in zip(sc, sw)]
    best[i] = max(sc[i], sw[i])
    for j in range(n):
        regret = best[j] - actual[j]
        assert 0 <= regret <= eps, 'full regret exceeds epsilon'
        stats['max_regret'] = max(stats['max_regret'], regret)
    stats['nodes'] += 1
    return bc, actual, best, p + (1 - p) * qc, 1 + max(dc, dw)


def one_shot_check(tree, eps):
    """Largest one-shot gain at any node (mover switches the current action
    only, continuation behaviour unchanged).  Returns (actual, max_gain)."""
    if isinstance(tree, Leaf):
        return list(tree.payoff), F(0)
    i, p = tree.mover, tree.p
    ac, gc = one_shot_check(tree.correct, eps)
    aw, gw = one_shot_check(tree.wrong, eps)
    actual = [(1 - p) * u + p * w for u, w in zip(ac, aw)]
    gain = max(ac[i], aw[i]) - actual[i]
    return actual, max(gain, gc, gw)


# ---------------------------------------------------------------------------
# Theorem 1: the second-order coefficient and the matching construction
# ---------------------------------------------------------------------------
def coefficient(n, T, delta):
    """Quadratic coefficient of Theorem 1."""
    m = min(n, T)
    k = T - m
    A = max(F(0), 1 / delta - 2)
    return F(comb(m, 2)) / delta + A * sum(min(k, r - 1) for r in range(1, m + 1))


def construction(n, T, delta, x):
    """Matching family of Section 6 as an explicit tree.

    m = min(n,T) movers 0..m-1 on the main path, all receiving delta at its end.
    The wrong child of mover i is a chain whose movers are the active set J_i
    (all later movers and, if delta < 1/2, the first min(k, i) earlier ones);
    each chain mover stops with probability x.  The main-path error
    probability p_i = (eps - R)/(V - W) makes the full regret of mover i equal
    to eps.  Returns the tree and the list of (d_i, h_i)."""
    m, k, eps = min(n, T), T - min(n, T), delta * x
    active = []
    for i in range(m):
        J = list(range(i + 1, m))
        if 2 * delta < 1:
            J += list(range(min(i, k)))
        active.append(J)
    h = [sum(1 for j in range(m) if i in active[j] and j > i) for i in range(m)]
    sub = Leaf([delta] * m)
    for i in reversed(range(m)):
        J = active[i]
        base = [delta if j in J else F(0) for j in range(m)]
        chain = Leaf(base)
        for j in reversed(J):
            stop = list(base)
            stop[i], stop[j] = F(1), F(0)
            chain = Node(j, chain, Leaf(stop), x)
        _, ac, sc, _, _ = evaluate(sub, m, delta, eps)
        _, aw, _, _, _ = evaluate(chain, m, delta, eps)
        V, R, W = ac[i], sc[i] - ac[i], aw[i]
        p = (eps - R) / (V - W)
        sub = Node(i, sub, chain, p)
    return sub, [(len(active[i]), h[i]) for i in range(m)]


# ---------------------------------------------------------------------------
# Theorem 2: the depth recursion and its extremal game
# ---------------------------------------------------------------------------
def q_sequence(delta, eps, T):
    """Exact values q_0, ..., q_T of the recursion of Theorem 2."""
    q = [F(0)]
    for _ in range(T):
        g = delta - (1 + delta) * q[-1]
        q.append(q[-1] + (1 - q[-1]) * eps / g if g > eps else F(1))
    return q


def critical_depth(delta, eps, scale=10 ** 60):
    """First depth T with q_T = 1, by an outward-rounded enclosure
    [lo, hi] of q_t (both ends exact rationals with denominator `scale`).
    The step map is increasing in q while g(q) > eps, so lo <= q_t <= hi."""
    def step(z):
        return z + (1 - z) * eps / (delta - (1 + delta) * z)
    lo = hi = F(0)
    t = 0
    while True:
        g_lo = delta - (1 + delta) * hi   # smallest possible gap
        g_hi = delta - (1 + delta) * lo   # largest possible gap
        if g_hi <= eps:                   # q_{t+1} = 1 for sure
            return t + 1
        assert g_lo > eps, 'enclosure too wide to decide the step'
        lo = F((step(lo) * scale).numerator // (step(lo) * scale).denominator, scale)
        s = step(hi) * scale
        hi = F(-((-s.numerator) // s.denominator), scale)
        t += 1


def theorem2_tree(T, delta, eps):
    """Complete binary tree of depth T with a fresh mover at each level and the
    payoffs of the proof of Theorem 2.  Path bits: 0 = correct, 1 = wrong."""
    q = q_sequence(delta, eps, T)

    def payoff(bits):
        v = []
        for lev in range(T):
            rest_bi = all(b == 0 for b in bits[lev + 1:])
            if bits[lev] == 0:
                v.append(delta if rest_bi else F(0))
            else:
                v.append(F(0) if rest_bi else F(1))
        return v

    def build(bits):
        lev = len(bits)
        if lev == T:
            return Leaf(payoff(bits))
        t = T - lev - 1                   # levels below the children
        g = delta - (1 + delta) * q[t]
        p = eps / g if g > eps else F(1)
        return Node(lev, build(bits + (0,)), build(bits + (1,)), p)

    return build(()), q[T]


# ---------------------------------------------------------------------------
# Section 7: payoff loss and the one-shot test
# ---------------------------------------------------------------------------
def payoff_loss_tree(n, delta, x):
    """Focal player 0 moves first (1 on the BI leaf, 1-delta on own exit, 0 on a
    later exit); players 1..n-1 then each exit with probability x (0 on own
    exit, delta otherwise)."""
    eps = delta * x
    end = [F(1)] + [delta] * (n - 1)
    chain = Leaf(end)
    for j in reversed(range(1, n)):
        stop = [F(0)] + [delta] * (n - 1)
        stop[j] = F(0)
        chain = Node(j, chain, Leaf(stop), x)
    exitleaf = Leaf([1 - delta] + [delta] * (n - 1))
    p0 = eps / ((1 - x) ** (n - 1) - (1 - delta))
    return Node(0, chain, exitleaf, p0)


def one_shot_chain(T, delta, x):
    """One player, T decisions, delta at the end and 0 on every exit; with t
    decisions remaining the exit probability is x/(1-(t-1)x), capped at one,
    and one if the denominator is not positive."""
    tree = Leaf([delta])
    for t in range(1, T + 1):
        den = 1 - (t - 1) * x
        p = min(F(1), x / den) if den > 0 else F(1)
        tree = Node(0, tree, Leaf([F(0)]), p)
    return tree


# ---------------------------------------------------------------------------
# Lemma 8: the slot count, by enumeration
# ---------------------------------------------------------------------------
def slot_bound_by_enumeration(n, T, delta):
    """Maximum of the pair expression Phi of Lemma 8 over all main-path words of
    length n..T in which every player moves, all representative positions,
    b in {0, 1-delta}, and allocations of the exit-subtree slots (y in {0,1},
    c = delta*y, at most T-s positive entries in the exit subtree at s).
    The expression is affine in each b and each y, so endpoints suffice."""
    best = None
    for length in range(n, T + 1):
        for word in product(range(n), repeat=length):
            if len(set(word)) < n:
                continue
            first = [word.index(j) for j in range(n)]
            nodes = [[t for t, v in enumerate(word) if v == j] for j in range(n)]
            for pos in product(*nodes):
                total = F(0)
                for j in range(n):
                    s = pos[j]
                    later = [i for i in range(n) if pos[i] > s]
                    earlier = [i for i in range(n) if pos[i] < s]
                    others = later + earlier
                    slots = T - (s + 1)          # positions are 0-based
                    rep_best = None
                    for b in (F(0), 1 - delta):
                        for mask in range(1 << len(others)):
                            if bin(mask).count('1') > slots:
                                continue
                            val = F(0)
                            for idx, i in enumerate(others):
                                y = 1 if mask >> idx & 1 else 0
                                if i in later:   # earlier part E of pair (j, i)
                                    I = 1 if first[i] < s else 0
                                    val += I * (1 - y) + (b + (1 - b) * y) / delta
                                else:            # later part F of pair (i, j)
                                    c = delta * y
                                    val += (1 - b) * y / delta - y - c / delta
                            rep_best = val if rep_best is None else max(rep_best, val)
                    total += rep_best
                best = total if best is None else max(best, total)
    return best


# ---------------------------------------------------------------------------
def main():
    deltas = (F(1, 4), F(1, 2), F(3, 4), F(1))

    out('== Worked example of the introduction (Delta = 1/2, eps = 1/20) ==')
    tree, q2 = theorem2_tree(2, F(1, 2), F(1, 20))
    bi, act, best, miss, depth = evaluate(tree, 2, F(1, 2), F(1, 20))
    out('x =', F(1, 20) / F(1, 2), ' first-mover error =', tree.p,
        ' probability of missing BI =', miss, '=', f'{float(miss):.4f}',
        ' independent errors 1-(1-x)^2 =', 1 - (1 - F(1, 10)) ** 2)
    assert miss == q2 == F(8, 35) and tree.p == F(1, 7)
    _, vc, _, _, _ = evaluate(tree.correct, 2, F(1, 2), F(1, 20))
    _, vw, _, _, _ = evaluate(tree.wrong, 2, F(1, 2), F(1, 20))
    out('first mover: value after correct action =', vc[0], ' after wrong action =', vw[0],
        ' actual margin =', vc[0] - vw[0])
    assert (vc[0], vw[0]) == (F(9, 20), F(1, 10))
    tree3, q3 = theorem2_tree(3, F(1, 2), F(1, 10))
    _, _, _, miss3, _ = evaluate(tree3, 3, F(1, 2), F(1, 10))
    out('Delta = 1/2, eps = 1/10, three players, depth 3: q =',
        [str(v) for v in q_sequence(F(1, 2), F(1, 10), 3)], ' probability of missing BI =', miss3)
    assert miss3 == 1

    out('== Theorem 2: equality in the complete tree with a fresh mover per level ==')
    for delta in (F(1, 2), F(1, 4)):
        for eps in (F(1, 50), F(1, 10)):
            for T in range(1, 7):
                tree, qT = theorem2_tree(T, delta, eps)
                stats = {'max_regret': F(0), 'nodes': 0}
                _, _, _, miss, depth = evaluate(tree, T, delta, eps, stats)
                assert miss == qT and depth == T
            out(f'Delta={delta} eps={eps}: L = q_T verified for T=1..6;',
                'q_6 =', f'{float(qT):.6f}')

    out('== Theorem 2: first depth with q_T = 1 at Delta = 1/2 ==')
    limit = 0.5 - log(1.5)
    out('limit constant Delta - log(1+Delta) =', f'{limit:.6f}')
    depth_rows = []
    for k in (100, 1000, 10000, 100000):
        Ts = critical_depth(F(1, 2), F(1, k))
        if k == 100:   # exact cross-check
            q = q_sequence(F(1, 2), F(1, k), Ts)
            assert q[Ts] == 1 and q[Ts - 1] < 1
        out(f'1/eps={k} T*={Ts} eps*T*={Ts / k:.6f}')
        depth_rows.append((k, Ts))

    out('== Theorem 1: coefficients ==')
    for delta in (F(1, 4), F(1, 2)):
        out(f'n=3, Delta={delta}:', ', '.join(
            f'T={T}: {coefficient(3, T, delta)}' for T in range(1, 8)))

    out('== Theorem 1: matching construction, every subgame checked exactly ==')
    table = []
    worst = F(0)
    for delta in deltas:
        for n in range(1, 5):
            for T in range(1, 2 * n + 2):
                C = coefficient(n, T, delta)
                m = min(n, T)
                errs = []
                for k in (1000, 10000, 100000):
                    x = F(1, k)
                    tree, dh = construction(n, T, delta, x)
                    stats = {'max_regret': F(0), 'nodes': 0}
                    _, _, _, miss, depth = evaluate(tree, m, delta, delta * x, stats)
                    assert depth <= T
                    est = (miss - m * x) / x ** 2
                    errs.append(abs(est - C))
                    if n == 3 and delta == F(1, 4) and T >= 3 and T <= 6:
                        table.append((T, k, est, C))
                assert errs[-1] < F(1, 100) and errs[2] < errs[1] < errs[0] or errs[0] == 0
                worst = max(worst, errs[-1])
    out('largest |(Q - m x)/x^2 - coefficient| at x = 1e-5 over Delta in {1/4,1/2,3/4,1},',
        'n <= 4, T <= 2n+1:', f'{float(worst):.6f}')
    for T, k, est, C in table:
        out(f'n=3 Delta=1/4 T={T} 1/x={k} (Q-3x)/x^2={float(est):.5f} limit={C}')

    out('== Lemma 8: slot count by enumeration ==')
    for delta in deltas:
        for n in range(1, 4):
            for T in range(n, 2 * n + 1):
                got = slot_bound_by_enumeration(n, T, delta)
                assert got == coefficient(n, T, delta), (delta, n, T, got)
        out(f'Delta={delta}: maximum equals the coefficient for n<=3, n<=T<=2n')
    for delta in (F(1, 4), F(1, 2)):
        for T in (4, 5, 6):
            got = slot_bound_by_enumeration(4, T, delta)
            assert got == coefficient(4, T, delta)
        out(f'Delta={delta}: maximum equals the coefficient for n=4, T=4,5,6')

    out('== Section 7: payoff loss ==')
    for n in (2, 3, 4):
        for delta in (F(1, 4), F(1, 2), F(1)):
            x = F(1, 1000)
            tree = payoff_loss_tree(n, delta, x)
            _, act, _, _, _ = evaluate(tree, n, delta, delta * x)
            loss = 1 - act[0]
            assert loss == 1 - (1 - x) ** (n - 1) + delta * x
    out('loss = 1-(1-x)^(n-1)+eps verified for n=2,3,4, Delta=1/4,1/2,1, x=1/1000')

    out('== Section 7: one player, one-shot test ==')
    delta, x = F(1, 2), F(1, 10)
    for T in (1, 3, 5, 8, 10, 12):
        tree = one_shot_chain(T, delta, x)
        act, gain = one_shot_check(tree, delta * x)
        miss = 1 - act[0] / delta
        assert gain <= delta * x and miss == min(F(1), T * x)
        out(f'Delta=1/2 x=1/10 T={T}: largest one-shot gain={gain} miss={miss}',
            f'full regret={delta - act[0]}')

    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, 'table_coefficients.tex'), 'w', newline='\n') as f:
        for T in (3, 4, 5, 6):
            row = [e for (t, k, e, C) in table if t == T]
            C = [C for (t, k, e, C) in table if t == T][0]
            f.write(f'{T}&' + '&'.join(f'{float(e):.5f}' for e in row) + f'&{C}\\\\\n')
    with open(os.path.join(RESULTS, 'table_depth.tex'), 'w', newline='\n') as f:
        f.write('$1/\\varepsilon$&' + '&'.join(f'{k:,}' for k, _ in depth_rows) + '\\\\\\midrule\n')
        f.write('First depth with $q_T=1$&' + '&'.join(f'{t:,}' for _, t in depth_rows) + '\\\\\n')
        f.write('$\\varepsilon T^*$&' + '&'.join(f'{t / k:.4f}' for k, t in depth_rows) + '\\\\\n')
    out('All checks passed')
    with open(os.path.join(RESULTS, 'approximate_play_checks.txt'), 'w', newline='\n') as f:
        f.write('\n'.join(LOG) + '\n')


if __name__ == '__main__':
    sys.setrecursionlimit(10000)
    main()
