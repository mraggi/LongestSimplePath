"""Go game graphs (Farnebaeck's GoGameGraphs benchmark), re-implemented from the rules in the
repository README (data/external/GoGameGraphs_README.md); no code from that repository is used.

Board graph from an id: bit k of the id is the k-th vertex pair in colexicographic order
(0,1),(0,2),(1,2),(0,3),(1,3),(2,3),... (inferred: it makes id 816133056 the 3x3 grid and
272804608 the path on 9 vertices, as the README table says; counts are checked below).

Game graph: vertices = legal positions (every maximal one-coloured group touches an empty
point); arc p -> q iff q != p and one move (place a stone of either colour on an empty point,
remove opponent groups without liberties, then remove the own group if it has no liberty)
turns p into q. Vertex 0 is the empty position (vertex 1 in the README's 1-based numbering).

usage: python3 gogame.py ID OUTFILE      (0-based edge list "n m" + "u v")
       python3 gogame.py --check         (compare counts with the README table)
"""
import sys
from collections import deque


def board_from_id(gid):
    pairs, k = [], 0
    nbits = gid.bit_length()
    j = 1
    while len(pairs) < nbits:
        for i in range(j):
            pairs.append((i, j))
        j += 1
    edges = [pairs[b] for b in range(nbits) if gid >> b & 1]
    n = 1 + max(max(e) for e in edges)
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    return n, adj


def game_graph(gid):
    n, adj = board_from_id(gid)
    pow3 = [3 ** i for i in range(n)]

    def decode(code):
        s = []
        for _ in range(n):
            s.append(code % 3)
            code //= 3
        return s

    def encode(s):
        return sum(c * pow3[i] for i, c in enumerate(s))

    def group(s, v):
        col = s[v]
        seen = {v}
        st = [v]
        libs = False
        while st:
            x = st.pop()
            for y in adj[x]:
                if s[y] == 0:
                    libs = True
                elif s[y] == col and y not in seen:
                    seen.add(y)
                    st.append(y)
        return seen, libs

    start = 0
    index = {start: 0}
    order = [start]
    arcs = []
    q = deque([start])
    while q:
        code = q.popleft()
        u = index[code]
        s = decode(code)
        succ = set()
        for v in range(n):
            if s[v] != 0:
                continue
            for col in (1, 2):
                t = s[:]
                t[v] = col
                opp = 3 - col
                for w in adj[v]:
                    if t[w] == opp:
                        g, libs = group(t, w)
                        if not libs:
                            for x in g:
                                t[x] = 0
                g, libs = group(t, v)
                if not libs:
                    for x in g:
                        t[x] = 0
                c2 = encode(t)
                if c2 != code:
                    succ.add(c2)
        for c2 in sorted(succ):
            if c2 not in index:
                index[c2] = len(order)
                order.append(c2)
                q.append(c2)
            arcs.append((u, index[c2]))
    return len(order), arcs


TABLE = {  # id: (board nodes, board edges, game nodes, game edges) from the README
    1: (2, 1, 5, 12), 3: (3, 2, 15, 42), 7: (3, 3, 19, 54), 63: (4, 6, 65, 216),
    2097151: (7, 21, 2059, 10206), 1048575: (7, 20, 2055, 10194), 524287: (7, 19, 2043, 10156),
    2168480: (8, 7, 2401, 16320), 6466304: (8, 8, 3457, 22464), 33150580: (8, 16, 5865, 33504),
    268435455: (8, 28, 6305, 34992), 272804608: (9, 8, 6649, 50592),
    816133056: (9, 12, 12675, 86200), 816140800: (9, 9, 9577, 69984), 820437760: (9, 12, 12305, 85384),
    830985889: (9, 15, 14715, 96876), 1932875168: (9, 15, 16387, 105516),
    1932908036: (9, 15, 15579, 102576), 4076070560: (9, 18, 17923, 113076),
    4135458444: (9, 18, 17767, 112572), 68719476735: (9, 36, 19171, 118098),
}

if __name__ == "__main__":
    if sys.argv[1] == "--check":
        ids = [int(x) for x in sys.argv[2:]] or sorted(TABLE)
        bad = 0
        for gid in ids:
            n, arcs = game_graph(gid)
            nb, adj = board_from_id(gid)
            be = sum(len(a) for a in adj) // 2
            exp = TABLE[gid]
            ok = (nb, be, n, len(arcs)) == exp
            bad += not ok
            print(gid, (nb, be, n, len(arcs)), 'expected', exp, 'OK' if ok else 'MISMATCH', flush=True)
        sys.exit(1 if bad else 0)
    gid = int(sys.argv[1])
    n, arcs = game_graph(gid)
    with open(sys.argv[2], 'w') as f:
        f.write(f"# Go game graph id {gid} (vertex 0 = empty position)\n{n} {len(arcs)}\n")
        for u, v in arcs:
            f.write(f"{u} {v}\n")
