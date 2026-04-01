#!/usr/bin/env sage
# -*- coding: utf-8 -*-

from sage.all import *
import argparse
import ast

F = GF(16, name="a")

def ff_from_int(x):
    xi = int(x)
    if hasattr(F, "from_integer"):
        return F.from_integer(xi)
    return F(xi)

def ff_to_int(x):
    if hasattr(x, "integer_representation"):
        return int(x.integer_representation())
    if hasattr(x, "_integer_representation"):
        return int(x._integer_representation())
    return int(x)

def parse_bochum_pk(path):
    with open(path, "r", encoding="utf-8") as f:
        txt = f.read()

    lines = [line.rstrip("\n") for line in txt.splitlines()]

    while lines and (not lines[0].strip() or lines[0].lstrip().startswith("#")):
        lines.pop(0)

    def get_int(prefix):
        for line in lines:
            if line.startswith(prefix):
                return int(line.split("=", 1)[1].strip())
        raise ValueError(f"Missing header line starting with {prefix!r}")

    n = get_int("n ")
    m = get_int("m ")
    o = get_int("o ")
    k = get_int("k ")
    q = get_int("q ")

    if q != 16:
        raise ValueError(f"Only q=16 supported, got q={q}")

    pos_i = next(
        i for i, line in enumerate(lines)
        if line.startswith("Positions for secret text recovery")
    )
    positions = ast.literal_eval(lines[pos_i + 1].strip())

    pk_i = lines.index("Public Key:")
    raw = "\n".join(lines[pk_i + 1:]).strip()

    blocks_raw = [b for b in raw.split("\n\n") if b.strip()]
    blocks = []
    for blk in blocks_raw:
        parts = [p.strip() for p in blk.splitlines() if p.strip()]
        if len(parts) != 3:
            raise ValueError("Each public-key block must contain exactly 3 matrices/lists")
        P1 = ast.literal_eval(parts[0])
        P2 = ast.literal_eval(parts[1])
        P3 = ast.literal_eval(parts[2])
        blocks.append((P1, P2, P3))

    if len(blocks) != m:
        raise ValueError(f"Expected {m} blocks, got {len(blocks)}")

    return {
        "n": n,
        "m": m,
        "o": o,
        "k": k,
        "q": q,
        "positions": positions,
        "blocks": blocks,
    }

def list_rows_to_matrix(rows):
    return matrix(F, [[ff_from_int(x) for x in row] for row in rows])

def check_upper_triangular(M, name):
    for i in range(M.nrows()):
        for j in range(i):
            if M[i, j] != 0:
                raise ValueError(f"{name} is not upper-triangular at entry ({i},{j})")

def build_full_matrix(P1_rows, P2_rows, P3_rows, n, o):
    v = n - o

    P1 = list_rows_to_matrix(P1_rows)
    P2 = list_rows_to_matrix(P2_rows)
    P3 = list_rows_to_matrix(P3_rows)

    M = matrix(F, n, n)

    for i in range(n):
        for j in range(n):
            M[i, j] = F(0)

    for i in range(v):
        for j in range(i, v):
            M[i, j] = P1[i, j]

    for i in range(v):
        for a in range(o):
            M[i, v + a] = P2[i, a]

    for a in range(o):
        for b in range(a, o):
            M[v + a, v + b] = P3[a, b]

    return M

def flatten_ut_grevlex_mq(M):
    n = M.nrows()
    row = []

    for j in range(n):
        for i in range(j + 1):
            if i == j:
                c = M[i, i]
            else:
                c = M[i, j] + M[j, i]
            row.append(ff_to_int(c))

    return row

def export_bochum_to_m4gb(inp, out):
    pk = parse_bochum_pk(inp)
    n = pk["n"]
    m = pk["m"]
    o = pk["o"]

    with open(out, "w", encoding="utf-8") as f:
        f.write("Galois Field : GF(16)\n")
        f.write(f"Number of variables (n) : {n}\n")
        f.write(f"Number of equations (m) : {m}\n")
        f.write("Seed : 0\n")
        f.write("Order : graded reverse lex order\n\n")
        f.write("*********************\n")

        for (P1, P2, P3) in pk["blocks"]:
            M = build_full_matrix(P1, P2, P3, n, o)
            quad = flatten_ut_grevlex_mq(M)

            f.write(" ".join(f"{c:02x}" for c in quad))
            f.write(" ;\n")

    print(f"[+] Parsed MAYO: n={n} m={m} o={o} k={pk['k']} q={pk['q']}")
    print(f"[+] Wrote M4GB/MQChallenge file: {out}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()

    export_bochum_to_m4gb(args.input, args.output)

if __name__ == "__main__":
    main()
