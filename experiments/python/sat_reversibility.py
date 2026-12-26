import random
import time
from typing import List, Tuple, Optional, Dict

Clause = List[Tuple[int, bool]]  # [(var_idx, desired_bool), ...]


# ==============================================================================
# PART 1: 100% BIJECTIVE REVERSIBLE TOFFOLI CIRCUIT FOR 3-SAT
# ==============================================================================

def eval_3sat(clauses: List[Clause], x: List[int]) -> bool:
    return all(any((x[v] == 1) == want for v, want in cl) for cl in clauses)


def build_reversible_3sat_circuit(n: int, clauses: List[Clause]):
    """
    Compiles a lossy 3-SAT verifier into a 100% BIJECTIVE circuit using only
    reversible gates (X, CNOT, TOFFOLI). Every gate is its own exact inverse.
    """
    m = len(clauses)
    gates = []
    # Wire map:
    #   0 .. n-1               : input witness x (scrambled at end)
    #   n .. n + 2m - 1        : per-clause (tmp, out) ancilla wires (start at 0)
    #   n + 2m .. n + 3m - 1   : AND-chain accumulators (last wire = final_out)
    total_wires = n + 3 * m
    final_out = total_wires - 1

    for i, cl in enumerate(clauses):
        (v1, w1), (v2, w2), (v3, w3) = cl
        tmp_wire = n + 2 * i
        out_wire = n + 2 * i + 1

        # Compute NOT(lit) in place so we can evaluate NOT(NOT l1 AND NOT l2 AND NOT l3)
        for v, want in cl:
            if want:
                gates.append(("X", v))

        gates.append(("TOFFOLI", v1, v2, tmp_wire))
        gates.append(("TOFFOLI", tmp_wire, v3, out_wire))
        gates.append(("X", out_wire))  # out_wire = l1 OR l2 OR l3

        # Restore input wires cleanly before next clause
        for v, want in reversed(cl):
            if want:
                gates.append(("X", v))

    # Reversible AND-chain across all m clause outputs
    acc_base = n + 2 * m
    gates.append(("CNOT", n + 1, acc_base))  # acc_0 = out_0
    for i in range(1, m):
        out_i = n + 2 * i + 1
        gates.append(("TOFFOLI", acc_base + i - 1, out_i, acc_base + i))

    # In-place bijective mixing on input wires so witness x is hidden inside garbage
    for i in range(n):
        gates.append(("TOFFOLI", (i + 1) % n, (i + 2) % n, i))
    for i in range(n):
        gates.append(("CNOT", (i + 3) % n, i))

    return gates, total_wires, final_out


def run_reversible(gates, state: List[int], reverse: bool = False) -> List[int]:
    s = state.copy()
    seq = reversed(gates) if reverse else gates
    for g in seq:
        op = g[0]
        if op == "X":
            s[g[1]] ^= 1
        elif op == "CNOT":
            if s[g[1]]:
                s[g[2]] ^= 1
        elif op == "TOFFOLI":
            if s[g[1]] and s[g[2]]:
                s[g[3]] ^= 1
    return s


def experiment_1_toffoli_paradox(n: int = 16, m: int = 40, seed: int = 42):
    rng = random.Random(seed)
    witness = [rng.randint(0, 1) for _ in range(n)]

    # Generate planted-solution 3-SAT instance (distinct variables per clause)
    clauses: List[Clause] = []
    for _ in range(m):
        vs = rng.sample(range(n), 3)
        cl = [(v, rng.choice([True, False])) for v in vs]
        if not any((witness[v] == 1) == want for v, want in cl):
            idx = rng.randrange(3)
            v = cl[idx][0]
            cl[idx] = (v, witness[v] == 1)
        clauses.append(cl)

    gates, total_wires, final_out = build_reversible_3sat_circuit(n, clauses)
    init_state = witness + [0] * (total_wires - n)

    # Forward: Solution -> (Garbage Bits, Output = 1)
    forward_out = run_reversible(gates, init_state, reverse=False)
    garbage_bits = total_wires - 1

    # Reverse A: Full state (Output = 1 + all garbage bits)
    rev_full = run_reversible(gates, forward_out, reverse=True)

    # Reverse B: Lose JUST ONE garbage bit (1 bit of Landauer heat)
    one_bit_lost = forward_out.copy()
    one_bit_lost[0] ^= 1
    rev_one_lost = run_reversible(gates, one_bit_lost, reverse=True)

    # Reverse C: Keep ONLY Output = 1 (zero out all garbage bits — what a real solver sees)
    only_output = [0] * total_wires
    only_output[final_out] = 1
    rev_no_garbage = run_reversible(gates, only_output, reverse=True)

    print("=== EXPERIMENT 1: THE BIJECTIVE TOFFOLI PARADOX (n=16, m=40) ===")
    print(f"  Total reversible gates: {len(gates)} | Explicit garbage bits: {garbage_bits}")
    print(f"  Forward Output = {forward_out[final_out]} (100% bijective, zero bits destroyed)")
    print(f"  [A] Backward WITH all garbage bits  -> exact witness recovered: {rev_full[:n] == witness} | valid SAT: {eval_3sat(clauses, rev_full[:n])}")
    print(f"  [B] Backward losing JUST 1 bit      -> exact witness recovered: {rev_one_lost[:n] == witness} | valid SAT: {eval_3sat(clauses, rev_one_lost[:n])} | ancilla clean: {sum(rev_one_lost[n:]) == 0}")
    print(f"  [C] Backward with ONLY Output=TRUE  -> exact witness recovered: {rev_no_garbage[:n] == witness} | valid SAT: {eval_3sat(clauses, rev_no_garbage[:n])} | ancilla clean: {sum(rev_no_garbage[n:]) == 0}\n")


# ==============================================================================
# PART 2: LOSSY LINEAR (XOR-SAT in P) vs. LOSSY NONLINEAR (3-SAT in NP-Complete)
# ==============================================================================

def solve_xorsat_f2(n: int, equations: List[Tuple[List[int], int]]) -> Optional[List[int]]:
    """Inverts globally using F_2 Gauss-Jordan elimination in O(m * n) bit ops, 0 branches."""
    rows = []
    for vs, rhs in equations:
        mask = (rhs & 1) << n
        for v in vs:
            mask ^= 1 << v
        rows.append(mask)

    pivots = []
    r_idx = 0
    for col in range(n):
        piv = -1
        for r in range(r_idx, len(rows)):
            if (rows[r] >> col) & 1:
                piv = r
                break
        if piv == -1:
            continue
        rows[r_idx], rows[piv] = rows[piv], rows[r_idx]
        for r in range(len(rows)):
            if r != r_idx and ((rows[r] >> col) & 1):
                rows[r] ^= rows[r_idx]
        pivots.append((r_idx, col))
        r_idx += 1

    var_mask = (1 << n) - 1
    for r in range(len(rows)):
        if (rows[r] & var_mask) == 0 and ((rows[r] >> n) & 1) == 1:
            return None  # UNSAT

    sol = [0] * n
    for r, col in pivots:
        sol[col] = (rows[r] >> n) & 1
    return sol


def backward_invert_3sat(n: int, clauses: List[Clause], max_branches: int = 30_000):
    """
    Locks Output = TRUE (all clauses must be TRUE) and propagates constraints
    backward via unit propagation (dominoes), branching whenever many-to-one
    OR-gate information loss stalls propagation.
    """
    branches = 0
    forced_propagations = 0
    hit_cap = False

    def propagate(assign: Dict[int, bool]) -> Optional[Dict[int, bool]]:
        nonlocal forced_propagations
        changed = True
        while changed:
            changed = False
            for cl in clauses:
                satisfied = False
                unassigned = []
                for v, want in cl:
                    if v in assign:
                        if assign[v] == want:
                            satisfied = True
                            break
                    else:
                        unassigned.append((v, want))
                if satisfied:
                    continue
                if len(unassigned) == 0:
                    return None  # Contradiction
                if len(unassigned) == 1:
                    v, want = unassigned[0]
                    assign[v] = want
                    forced_propagations += 1
                    changed = True
        return assign

    def search(assign: Dict[int, bool]) -> Optional[Dict[int, bool]]:
        nonlocal branches, hit_cap
        if hit_cap:
            return None
        res = propagate(assign)
        if res is None:
            return None

        # Check remaining unsatisfied clauses and pick most constrained variable
        counts: Dict[int, int] = {}
        unsat_exists = False
        for cl in clauses:
            if any(v in res and res[v] == want for v, want in cl):
                continue
            unsat_exists = True
            for v, _ in cl:
                if v not in res:
                    counts[v] = counts.get(v, 0) + 1

        if not unsat_exists:
            return res

        if branches >= max_branches:
            hit_cap = True
            return None

        var = max(counts, key=counts.get)
        branches += 1
        for guess in (True, False):
            nxt = res.copy()
            nxt[var] = guess
            ans = search(nxt)
            if ans is not None:
                return ans
        return None

    sol = search({})
    return sol is not None, branches, forced_propagations, hit_cap


def experiment_2_linear_vs_nonlinear():
    print("=== EXPERIMENT 2: XOR-SAT (P) vs. 3-SAT AT 4.26 PHASE TRANSITION (NP) ===")
    for n in (20, 30, 40):
        rng = random.Random(100 + n)
        m_xor = int(1.5 * n)
        m_sat = int(4.26 * n)

        # Build planted XOR-SAT
        w = [rng.randint(0, 1) for _ in range(n)]
        xor_eqs = []
        for _ in range(m_xor):
            vs = rng.sample(range(n), 3)
            rhs = w[vs[0]] ^ w[vs[1]] ^ w[vs[2]]
            xor_eqs.append((vs, rhs))

        t0 = time.perf_counter()
        xor_sol = solve_xorsat_f2(n, xor_eqs)
        t_xor = (time.perf_counter() - t0) * 1000.0
        xor_ok = xor_sol is not None and all(
            (xor_sol[a] ^ xor_sol[b] ^ xor_sol[c]) == rhs for (a, b, c), rhs in xor_eqs
        )

        # Build hard random 3-SAT at 4.26 ratio
        clauses = [
            [(v, rng.choice([True, False])) for v in rng.sample(range(n), 3)]
            for _ in range(m_sat)
        ]
        t0 = time.perf_counter()
        sat, branches, props, capped = backward_invert_3sat(n, clauses)
        t_sat = (time.perf_counter() - t0) * 1000.0

        status = "CAPPED" if capped else ("SAT" if sat else "UNSAT")
        print(f"  n = {n:2d} | XOR-SAT (m={m_xor:3d}): solved={xor_ok} | branches=0     | {t_xor:6.2f} ms")
        print(f"         | 3-SAT   (m={m_sat:3d}): status={status:5s} | branches={branches:<5d} | domino_props={props:<6d} | {t_sat:6.2f} ms")


if __name__ == "__main__":
    experiment_1_toffoli_paradox()
    experiment_2_linear_vs_nonlinear()
