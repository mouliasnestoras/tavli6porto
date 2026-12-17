"""
Τάβλι: 5 πούλια στη θέση 0, 3 στη 5, 5 στη 7, μέγιστη θέση 11.
Τρεις διπλές (X,X), (Y,Y), (Z,Z) -> έως 4 κινήσεις η καθεμία, έως 12 συνολικά.
Στόχος: εξάπορτο, δηλαδή 6 διαδοχικές θέσεις με >= 2 πούλια η καθεμία.
Βρίσκει ΟΛΕΣ τις διακριτές τελικές διατάξεις για κάθε τριάδα διπλών
και πόσες κινήσεις χρησιμοποιεί η καθεμία.
"""
from itertools import combinations_with_replacement, product
from ortools.sat.python import cp_model

GROUPS = {0: 5, 5: 3, 7: 5}     # θέση -> πλήθος πουλιών
MAXP, L, MOVES = 11, 6, 4
ALL_MOVES_REQUIRED = False      # True = υποχρεωτικά και οι 12 κινήσεις (κανόνας τάβλι)


def all_primes(X, Y, Z):
    m = cp_model.CpModel()
    # k[a,u,v,w] = πόσα πούλια από τη θέση a κινούνται u φορές με X, v με Y, w με Z
    k, dest = {}, {}
    for a, n in GROUPS.items():
        for u, v, w in product(range(MOVES + 1), repeat=3):
            p = a + u * X + v * Y + w * Z
            if p <= MAXP:
                k[a, u, v, w] = m.NewIntVar(0, n, "")
                dest[a, u, v, w] = p
        m.Add(sum(var for key, var in k.items() if key[0] == a) == n)

    # used[d] = πόσες κινήσεις χρησιμοποιήθηκαν από κάθε διπλή
    used = [sum(key[d] * var for key, var in k.items()) for d in (1, 2, 3)]
    for e in used:
        if ALL_MOVES_REQUIRED:
            m.Add(e == MOVES)
        else:
            m.Add(e <= MOVES)

    # c[p] = πούλια στη θέση p στο τέλος
    c = [m.NewIntVar(0, 13, f"c{p}") for p in range(MAXP + 1)]
    for p in range(MAXP + 1):
        m.Add(c[p] == sum(var for key, var in k.items() if dest[key] == p))

    # z[n] = 1 αν το εξάπορτο ξεκινά στη θέση n
    z = [m.NewBoolVar(f"z{n}") for n in range(MAXP - L + 2)]
    m.AddExactlyOne(z)
    for p in range(MAXP + 1):
        m.Add(c[p] >= 2 * sum(z[n] for n in range(len(z)) if n <= p < n + L))

    # απαρίθμηση διακριτών τελικών διατάξεων c (no-good cuts)
    found = []
    while True:
        solver = cp_model.CpSolver()
        if solver.Solve(m) not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return found
        cfg = tuple(solver.Value(v) for v in c)
        moves = tuple(solver.Value(e) for e in used)
        found.append((cfg, moves))
        diff = [m.NewBoolVar("") for _ in c]
        for p, b in enumerate(diff):
            m.Add(c[p] != cfg[p]).OnlyEnforceIf(b)
        m.AddBoolOr(diff)          # επόμενη λύση: διαφορετική σε τουλάχιστον μία θέση


def show(cfg):
    return " ".join(f"{p}:{n}" for p, n in enumerate(cfg) if n)


if __name__ == "__main__":
    total = 0
    # η σειρά των διπλών δεν επηρεάζει την τελική θέση -> X <= Y <= Z
    for X, Y, Z in combinations_with_replacement(range(1, 7), 3):
        sols = all_primes(X, Y, Z)
        if sols:
            total += len(sols)
            print(f"Διπλές: {X}-{X}, {Y}-{Y}, {Z}-{Z}: {len(sols)} διατάξεις")
            for cfg, (a, b, cc) in sorted(sols):
                print(f"    {show(cfg):<32} κινήσεις: {a + b + cc:>2}  "
                      f"({X}αρες: {a}, {Y}αρες: {b}, {Z}αρες: {cc})")
    print(f"\nΣύνολο: {total} διακριτές τελικές διατάξεις")