#!/usr/bin/env sage
# -*- coding: utf-8 -*-

import os
import re
import argparse
import subprocess
import time

from sage.all import *

# GF(16)
def make_gf16():
    R.<z> = PolynomialRing(GF(2))
    F = GF(2**4, name='a', modulus=z**4 + z + 1)
    return F

F16 = make_gf16()

def gf16_from_token(tok):
    tok = tok.strip().lower()
    val = int(tok, 16)
    bits = [(val >> i) & 1 for i in range(4)]
    return F16(bits)

def gf16_to_nibble(x):
    x = F16(x)
    poly = x.polynomial()
    val = 0
    for i, c in enumerate(poly.list()):
        if c != 0:
            val |= (1 << i)
    return f"{val:02x}"

# MQ parsing / writing
def grevlex_pairs(n):
    # MQ-challenge quadratic order:
    # x1^2, x1*x2, x2^2, x1*x3, x2*x3, x3^2, ...
    return [(i, j) for j in range(1, n + 1) for i in range(1, j + 1)]

def parse_mq(path):
    with open(path, "r", encoding="utf-8") as f:
        lines = [l.strip() for l in f if l.strip()]

    n = None
    m = None
    start = None

    for i, l in enumerate(lines):
        if l.startswith("Number of variables"):
            n = int(l.split(":")[1].strip())
        elif ("Number of equations" in l) or ("Number of polynomials" in l):
            m = int(l.split(":")[1].strip())
        elif l.startswith("*"):
            start = i + 1
            break

    if n is None or m is None or start is None:
        raise ValueError("Could not parse MQ header")

    R = PolynomialRing(F16, [f"x{i}" for i in range(1, n + 1)], order="degrevlex")
    xs = R.gens()

    quad_len = n * (n + 1) // 2
    full_len = quad_len + n + 1

    polys = []

    for ln in lines[start:]:
        if ln.endswith(";"):
            ln = ln[:-1].strip()
        toks = ln.split()

        if len(toks) == quad_len:
            # homogeneous quadratic MAYO/UOV line
            toks = toks + ["00"] * (n + 1)
        elif len(toks) != full_len:
            raise ValueError(
                f"Bad polynomial line length: got {len(toks)} expected {quad_len} or {full_len}"
            )

        coeffs = [gf16_from_token(t) for t in toks]

        f = R.zero()
        idx = 0

        # quadratic
        for (i, j) in grevlex_pairs(n):
            c = coeffs[idx]
            idx += 1
            if c != 0:
                f += c * xs[i - 1] * xs[j - 1]

        # linear
        for i in range(n):
            c = coeffs[idx]
            idx += 1
            if c != 0:
                f += c * xs[i]

        # constant
        c = coeffs[idx]
        if c != 0:
            f += c

        polys.append(f)

    if len(polys) != m:
        raise ValueError(f"Parsed {len(polys)} polynomials, expected {m}")

    return n, m, R, xs, polys

def write_mq(path, n, polys):
    with open(path, "w", encoding="utf-8") as f:
        f.write("Galois Field : GF(16)\n")
        f.write(f"Number of variables (n) : {n}\n")
        f.write(f"Number of equations (m) : {len(polys)}\n")
        f.write("Seed : 0\n")
        f.write("Order : graded reverse lex order\n\n")
        f.write("*********************\n")

        xs = polys[0].parent().gens()

        for p in polys:
            coeffs = []

            # quadratic
            for (i, j) in grevlex_pairs(n):
                coeffs.append(p.monomial_coefficient(xs[i - 1] * xs[j - 1]))

            # linear
            for i in range(n):
                coeffs.append(p.monomial_coefficient(xs[i]))

            # constant
            coeffs.append(p.constant_coefficient())

            f.write(" ".join(gf16_to_nibble(c) for c in coeffs) + " ;\n")

# m4gb
def parse_m4gb_solution(outfile, v):
    """
    Parse m4gb output like:
        x13 + 12
        x12 + 6
        x7
    Interpreted over GF(16) as:
        x_i = c   or   x_i = 0
    """
    with open(outfile, "r", encoding="utf-8", errors="replace") as f:
        lines = [line.strip() for line in f if line.strip()]

    sol = [None] * v

    pat_full = re.compile(r'^x(\d+)\s*\+\s*([0-9a-fA-F]{1,2})$')
    pat_zero = re.compile(r'^x(\d+)$')

    for line in lines:
        m = pat_full.match(line)
        if m:
            idx = int(m.group(1))
            val_tok = m.group(2)

            if 0 <= idx < v:
                if re.fullmatch(r'[0-9]+', val_tok):
                    val = int(val_tok)
                    bits = [(val >> i) & 1 for i in range(4)]
                    sol[idx] = F16(bits)
                else:
                    sol[idx] = gf16_from_token(val_tok)
            continue

        m = pat_zero.match(line)
        if m:
            idx = int(m.group(1))
            if 0 <= idx < v:
                sol[idx] = F16.zero()

    if any(x is None for x in sol):
        missing = [i for i, x in enumerate(sol) if x is None]
        raise RuntimeError(
            f"Could not parse complete GF(16) solution of length {v} from {outfile}; "
            f"missing indices {missing}"
        )

    return sol

def run_m4gb(eqns, v, workdir, tag, solver, nthr=5):
    os.makedirs(workdir, exist_ok=True)

    mqfile = os.path.join(workdir, f"{tag}.mq")
    outfile = os.path.join(workdir, f"{tag}.out")
    logfile = os.path.join(workdir, f"{tag}.log")

    write_mq(mqfile, v, eqns)

    cmd = [
        solver,
        "-o", outfile,
        "--mqchallenge",
        "-s",
        "-i", mqfile,
        "--nrthreads", str(nthr)
    ]
    with open(logfile, "w", encoding="utf-8") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)

    if proc.returncode != 0:
        with open(logfile, "r", encoding="utf-8", errors="replace") as f:
            logtxt = f.read()
        raise RuntimeError(
            f"m4gb failed on {tag} with rc={proc.returncode}\n--- m4gb log ---\n{logtxt}"
        )

    return parse_m4gb_solution(outfile, v)

# Reconciliation helpers
def build_step_equations(current_polys, n, v, t):
    """
    Build lambda-system for one reconciliation step.

    Critical point:
    We use XR = (GF(16)[l1..lv])[x1..xn], i.e. x-polynomials whose
    coefficients are lambda-polynomials. Then monomial_coefficient(x_t^2)
    correctly returns a polynomial in the lambdas.
    """
    R0 = current_polys[0].parent()
    x0 = R0.gens()

    # Lambda ring
    LR = PolynomialRing(F16, [f"l{i}" for i in range(1, v + 1)], order="degrevlex")
    ls = LR.gens()

    # X ring over lambda coefficients
    XR = PolynomialRing(LR, [f"x{i}" for i in range(1, n + 1)], order="degrevlex")
    xs = XR.gens()

    # Embed original polynomial into XR
    embed = {x0[i]: xs[i] for i in range(n)}

    # Reconciliation substitution for this step
    subs = {}
    for i in range(v):
        subs[xs[i]] = xs[i] + ls[i] * xs[t - 1]
    for j in range(v, n):
        subs[xs[j]] = xs[j]

    eqns = []

    for f in current_polys:
        g = XR(f.subs(embed)).subs(subs)

        # coeff of x_t^2
        c = g.monomial_coefficient(xs[t - 1] * xs[t - 1])
        if c != 0:
            eqns.append(LR(c))

        # coeffs of x_t * x_j, j > t
        for j in range(t + 1, n + 1):
            c = g.monomial_coefficient(xs[t - 1] * xs[j - 1])
            if c != 0:
                eqns.append(LR(c))

    return LR, ls, eqns

def apply_step_solution(current_polys, n, v, t, sol):
    R = current_polys[0].parent()
    xs = R.gens()

    subs = {}
    for i in range(v):
        subs[xs[i]] = xs[i] + sol[i] * xs[t - 1]
    for j in range(v, n):
        subs[xs[j]] = xs[j]

    return [R(f.subs(subs)) for f in current_polys]

def verify_oil_oil_zero(polys, n, v):
    R = polys[0].parent()
    xs = R.gens()
    bad = []

    for eq_idx, f in enumerate(polys):
        for j in range(v + 1, n + 1):
            c = f.monomial_coefficient(xs[j - 1] * xs[j - 1])
            if c != 0:
                bad.append((eq_idx, j, j, c))
            for i in range(v + 1, j):
                c = f.monomial_coefficient(xs[i - 1] * xs[j - 1])
                if c != 0:
                    bad.append((eq_idx, i, j, c))

    return bad

# Reconciliation
def reconciliation(polys, n, o, solver, workdir):
    v = n - o
    current = polys[:]
    step_solutions = []

    nthr = os.cpu_count()
    print(f"m4gb threads: {nthr}")
    for t in range(n, v, -1):
        print(f"[+] Step t={t}")

        _, _, eqns = build_step_equations(current, n, v, t)
        print(f"    equations: {len(eqns)}")
        
        t_start = time.perf_counter()
        if eqns:
            sol = run_m4gb(eqns, v, workdir, f"step_{t}", solver, nthr)
        else:
            sol = [F16.zero()] * v

        print("    solution:", " ".join(gf16_to_nibble(x) for x in sol))
        print(f"    time {time.perf_counter()-t_start:.1f}s")
        step_solutions.append((t, sol))

        current = apply_step_solution(current, n, v, t, sol)

    bad = verify_oil_oil_zero(current, n, v)
    if bad:
        print("[!] Warning: transformed system still has oil-oil terms")
        for row in bad[:20]:
            eq_idx, i, j, c = row
            print(f"    eq={eq_idx} monomial=x{i}*x{j} coeff={gf16_to_nibble(c)}")
        if len(bad) > 20:
            print(f"    ... and {len(bad) - 20} more")
    else:
        print("[+] Verification OK: oil-oil block is zero")

    return current, step_solutions

# Flag recovery
def load_O_from_file(path):
    rows = []
    with open(path, "r") as f:
        for line in f:
            toks = line.strip().split()
            vals = [gf16_from_token(t) for t in toks]
            rows.append(vals)
    return matrix(F16, rows)

def load_positions_from_file(path):
    import re
    with open(path, "r") as f:
        txt = f.read()
    return [int(x) for x in re.findall(r'\d+', txt)]

def gf16_to_int(x):
    x = F16(x)
    poly = x.polynomial()
    val = 0
    for i, c in enumerate(poly.list()):
        if c != 0:
            val |= (1 << i)
    return val

def unembed_flag(O, positions, n, o):
    OS = sorted([x * O for x in VectorSpace(F16, o)])
    basis = [OS[p][:n-o] for p in positions]
    vals = [gf16_to_int(b) for row in basis for b in row]

    msg = ""
    for i in range(len(vals)//2):
        msg += chr((vals[2*i] << 4) | vals[2*i+1])
    return msg

def build_P_from_steps(n, v, step_solutions):
    P = identity_matrix(F16, n)
    for t, sol in step_solutions:
        Pt = identity_matrix(F16, n)
        for i in range(v):
            Pt[i, t - 1] += sol[i]
        P *= Pt
    return P

def build_oil_basis(P, n, o):
    v = n - o
    cols = [list(P.column(j)) for j in range(v, n)]
    return matrix(F16, cols)

def compute_positions(O, o):
    # Enumerate oil-space and sort lexicographically
    OS = sorted([x * O for x in VectorSpace(F16, o)])
    positions = [OS.index(row) for row in O]
    return positions

def write_oil_basis(path, O):
    with open(path, "w", encoding="utf-8") as f:
        for row in O:
            f.write(" ".join(gf16_to_nibble(x) for x in row) + "\n")

def write_positions(path, positions):
    with open(path, "w", encoding="utf-8") as f:
        f.write(", ".join(str(p) for p in positions) + "\n")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--oil-count", type=int, required=True)
    ap.add_argument("--m4gb-bin", required=True)
    ap.add_argument("--workdir", default="work")
    ap.add_argument("--write-transformed", default=None)
    args = ap.parse_args()

    n, m, R, xs, polys = parse_mq(args.input)

    print(f"[+] n={n}, m={m}")
    print(f"[+] v={n - args.oil_count}, o={args.oil_count}")

    result, step_solutions = reconciliation(
        polys, n, args.oil_count, args.m4gb_bin, args.workdir
    )

    print("[+] Done")
    for t, sol in step_solutions:
        print(f"    t={t}: {' '.join(gf16_to_nibble(x) for x in sol)}")

    if args.write_transformed:
        write_mq(args.write_transformed, n, result)
        print(f"[+] Written: {args.write_transformed}")
        
    v = n - args.oil_count

    P = build_P_from_steps(n, v, step_solutions)
    O = build_oil_basis(P, n, args.oil_count)
    positions = compute_positions(O, args.oil_count)

    oil_path = os.path.join(args.workdir, "oil_basis.txt")
    pos_path = os.path.join(args.workdir, "positions.txt")

    write_oil_basis(oil_path, O)
    write_positions(pos_path, positions)

    print(f"[+] Written: {oil_path}")
    print(f"[+] Written: {pos_path}")        

    try:
        oil_path = os.path.join(args.workdir, "oil_basis.txt")
        pos_path = os.path.join(args.workdir, "positions.txt")

        if os.path.exists(oil_path) and os.path.exists(pos_path):
            O = load_O_from_file(oil_path)
            positions = load_positions_from_file(pos_path)

            flag = unembed_flag(O, positions, n, args.oil_count)

            print("\n[+] FLAG:")
            print(flag)
        else:
            print("[!] Skipping flag recovery (missing oil_basis.txt or positions.txt)")

    except Exception as e:
        print(f"[!] Flag recovery failed: {e}")

if __name__ == "__main__":
    main()
