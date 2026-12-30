"""Mathematical controls and archive attacks. Run with python3 -m pytest."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction
import gzip
import hashlib
import itertools as it
import json
from math import comb
import re
import shutil
import subprocess
import sys

import pytest

import verify as v


def records(name):
    return [v.decode(line) for line in gzip.open(v.ROOT/name)]


C = {c["id"]: c for name in v.DIGEST if "-q" in name for c in records(name)}
M = records("matrices.jsonl.gz")


def test_catalogue():
    counts, margins, points = v.replay()
    assert points == {2: 406, 3: 91, 4: 32, 5: 96, 7: 73, 11: 7, 13: 9}
    assert len(margins) == 459 and min(margins) > 0
    assert [[counts[b, stat] for stat in ("upper", "strict", "exact")] for b in (31, 32, 33)] == [
        [23, 20, 2], [32, 25, 3], [27, 27, 27]]
    table = v.catalogue((v.ROOT/"comparison.csv").read_bytes())
    for m in range(5, 18):
        assert table[2, 6*m+1, 0][2:] == (2*m+2, 2*m+1, 0)
    assert Counter(c["d"] for c in M) == {3: 29, 4: 2, 5: 1}


@pytest.mark.parametrize("q", [2, 3])
def test_kernel(q):
    for n in range(1, 13):
        K = v.kernel(q, n)
        for j, r in it.product(range(n+1), repeat=2):
            assert K[j][r] == sum((-1)**t * comb(r, t)*comb(n-r, j-t)*(q*q-1)**(j-t)
                                  for t in range(j+1))


def symplectic(u, w):
    return sum(bool(x and y and x != y) for x, y in zip(u, w)) % 2


def weight(u):
    return sum(bool(x) for x in u)


def span(gens):
    result = {(0,)*len(gens[0])}
    for g in gens:
        result |= {tuple(x ^ y for x, y in zip(g, u)) for u in result}
    assert len(result) == 2**len(gens)
    return result


FIVE = [tuple(map(int, s)) for s in ("12210", "01221", "10122", "21012")]
SIX = [g+(0,) for g in FIVE] + [(1,)*6, (2,)*6]


@pytest.mark.parametrize("gens,k,d,pure", [
    ([(1,)*4, (2,)*4], 2, 2, True),
    (FIVE, 1, 3, True),
    ([g+(0,) for g in FIVE]+[(0,)*5+(2,)], 1, 3, False),
    (SIX, 0, 4, True),
])
def test_feasible_controls(gens, k, d, pure):
    n = len(gens[0])
    code = span(gens)
    space = list(it.product(range(4), repeat=n))
    dual = {w for w in space if all(not symplectic(w, g) for g in gens)}
    shadow = {w for w in space if all(symplectic(w, g) == weight(g) % 2 for g in gens)}
    assert code <= dual and len(code) == 2**(n-k)
    A, B, S = (Counter(map(weight, c)) for c in (code, dual, shadow))
    assert min(map(weight, dual-code if k else code-{(0,)*n})) == d
    assert (min(r for r in A if r) >= d) == pure
    for j, row in enumerate(v.kernel(2, n)):
        assert sum(row[r]*A[r] for r in A) == len(code)*B[j]
        assert sum((-1)**r*row[r]*A[r] for r in A) == len(code)*S[j]
        assert B[j] == A[j] if j < d else B[j] >= A[j]
        if 2*j >= d:
            assert S[j] <= v.cap(n, d, j)*(1+sum(A[r] for r in range(1, d)))
    for t in range(1, n+1):
        assert (3*t-2*n)*A[n] <= 3*t+3*sum((t-w)*A[w] for w in range(1, t))
    if n == 4:
        assert S[2] == 18 and not any(A[r] for r in (1, 3))
    if not k:
        low, high = v.interval(2, n, k)
        assert all(low <= r <= high for r in A if 0 < r < n)
        assert all(w % 2 == n % 2 for w in S)
        assert sum(S[w] for w in v.short(d, 0)) <= 1
        for r in range(n+1):
            assert sum((-1)**r * v.poly(n, w, 3)[r]*count
                       for w, count in S.items()) == 2**n*A[r]
    if not pure:
        s = min(S)
        assert s == 1 and S[s] >= 1
        for j in v.short(d):
            assert sum(S[i] for i in range(1, j+1)) <= sum(A[i] for i in range(2*j+1))
        for t in range(s, d-s):
            assert sum(S[i] for i in range(s, t+1)) <= sum(A[i] for i in range(s+t+1))
        assert S[d-s] <= (sum(A[i] for i in range(d-2*s, d))
                          + v.cap(n-s, d, d-s)*sum(A[i] for i in range(d)))


def test_integer_bounds():
    assert v.cap(8, 4, 2) == 4
    assert v.cap(7, 4, 1) == 1
    assert v.cap(4, 4, 4) == 3
    assert v.cap(2, 2, 3) == 0
    assert v.interval(3, 90, 82) == (79, 81)
    assert v.interval(2, 35, 26) == (20, 32)
    with pytest.raises(ValueError):
        v.interval(2, 45, 36)
    for boxes in range(1, 5):
        for total in range(6):
            assert v.squares(total, boxes) == min(sum(y*y for y in a)
                for a in it.product(range(total+1), repeat=boxes) if sum(a) == total)


def test_scaling_and_strictness():
    assert v.number("-3/4") == Fraction(-3, 4)
    c = deepcopy(C["w33-qh-q3-n90-k82-d4"])
    before = v.upper(c, 33)
    for b in c["branches"].values():
        for name, item in b.items():
            if isinstance(item, dict):
                b[name] = {s: x+"/7" for s, x in item.items()}
            else:
                b[name] += "/7"
    assert v.upper(c, 33) == [Fraction(x, 7) for x in before]
    for cols, rhs in [([0], 0), ([2], 1), ([-1, 2], -1)]:
        with pytest.raises(ValueError):
            v.finish(cols, rhs)


@pytest.mark.parametrize("token", ['{"x":1,"x":2}', "2.0", "-Infinity", "NaN", "1e1"])
def test_decoder(token):
    with pytest.raises(ValueError):
        v.decode(token)


@pytest.mark.parametrize("value", [True, False, 1, 0.5, "1.0", "+2", "3/0", "03", " 1"])
def test_bad_multipliers(value):
    with pytest.raises(ValueError):
        v.number(value)


def cli(tmp_path, name, raw, *args):
    shutil.copy(v.__file__, tmp_path/"verify.py")
    data = tmp_path/"data"
    data.mkdir(exist_ok=True)
    for path in v.ROOT.iterdir():
        shutil.copy(path, data/path.name)
    if raw is None:
        (data/name).unlink()
    else:
        (data/name).write_bytes(raw)
    result = subprocess.run([sys.executable, "-O", str(tmp_path/"verify.py"), *args],
                            capture_output=True, text=True)
    assert result.returncode != 0 and "ValueError" in result.stderr


def packed(rows):
    return gzip.compress(b"".join((json.dumps(r)+"\n").encode() for r in rows))


def attacks():
    a = "w31-k0sh-q2-n31-k0-d12"
    t = "w31-k0sh-q2-n103-k0-d36"
    b = "w32-kpos-q2-n37-k9-d11"
    h = "w33-qh-q3-n90-k82-d4"
    for field, value in (("q", 6), ("n", False), ("k", "82"), ("d", 4.0),
                         ("n", 257), ("n", 1), ("id", "other"), ("kind", "other")):
        yield h, [field], value
    yield h, ["branches", "impure"], None
    yield h, ["branches", "impure", "y_degen_ub"], "-1"
    yield h, ["branches", "pure", "y_degen_ub"], "1"
    yield h, ["branches", "pure", "y_tau_plotkin_ub"], {"91": "1"}
    yield h, ["branches", "pure", "y_tau_plotkin_ub"], {"79": "-1"}
    yield h, ["branches", "pure", "y_shadow_ub"], {"0": "1"}
    yield h, ["branches", "pure", "y_macwilliams_eq"], {"4": "1"}
    yield h, ["branches", "pure", "y_macwilliams_ub"], {"3": "1"}
    yield h, ["branches", "pure", "y_a0"], "0"
    yield h, ["branches", "pure", "y_a0"], "-99999999999999999999"
    yield a, ["branches", "1"], None
    yield a, ["branches", "-1", "y_jp"], {"6": "1"}
    yield a, ["branches", "1", "y_jp"], {"7": "1"}
    yield a, ["branches", "-1", "y_A"], {"11": "1"}
    yield a, ["branches", "-1", "y_eq"], {"12": "-1"}
    yield t, ["dual", "y_tri"], "-1"
    yield b, ["split_mode"], "two_branch_parity"
    yield b, ["branches", "mixed_pure_sbranch", "1"], None
    yield b, ["branches", "mixed_pure_sbranch", "1", "y_shadow_eq"], {"10": "1"}
    yield b, ["branches", "mixed_pure_sbranch", "1", "y_shadow_jp_ub"], {"6": "1"}
    yield b, ["branches", "even", "y_s0_eq"], "1"
    yield b, ["branches", "even", "y_shadow_pack_ub"], "1"
    yield b, ["branches", "even", "y_shadow_ub"], {"0": "-1"}
    prefix = ["branches", "mixed_impure_sbranch"]
    yield b, prefix+["1", "y_shadow_eq"], {"1": "1"}
    yield b, prefix+["1", "y_impure_s_lb"], "-1"
    yield b, prefix+["1", "y_impure_sw_ub"], {"10": "1"}
    yield b, prefix+["1", "y_impure_st_ub"], {"0": "1"}
    yield b, prefix+["-1", "y_impure_sds_ub"], "1"
    yield b, prefix+["1", "y_impure_shadow_pack_ub"], {"6": "1"}
    yield b, prefix+["1", "y_impure_shadow_bp_ub"], {"5": "1"}


@pytest.mark.parametrize("cid,path,value", list(attacks()))
def test_mutations(cid, path, value, tmp_path):
    c = deepcopy(C[cid])
    target = c
    for part in path[:-1]:
        target = target[part]
    if value is None:
        del target[path[-1]]
    else:
        target[path[-1]] = value
    batch = int(cid[1:3])
    with pytest.raises(ValueError):
        v.upper(c, batch)
    file = f"{batch}-q{C[cid]['q']}.jsonl.gz"
    cli(tmp_path, file, packed([c if a["id"] == cid else a for a in records(file)]))


@pytest.mark.parametrize("error", ["shape", "alphabet", "rank", "commute", "distance", "pair", "order"])
def test_bad_witness(error, tmp_path):
    m = deepcopy(next(x for x in M if x["d"] == (4 if error == "pair" else 3)))
    rows = m["rows"]
    if error == "shape":
        rows.pop()
    elif error == "alphabet":
        rows[0] = "2"+rows[0][1:]
    elif error == "rank":
        rows[0] = rows[1]
    elif error == "commute":
        i = rows[1].index("1")
        j = (i+m["n"]) % (2*m["n"])
        rows[0] = rows[0][:j]+str(1-int(rows[0][j]))+rows[0][j+1:]
    elif error == "order":
        m["q"] = 4
    else:
        m["d"] += 1
    with pytest.raises(ValueError):
        v.lower(m)
    cli(tmp_path, "matrices.jsonl.gz", packed([m if x["n"] == m["n"] else x for x in M]))


@pytest.mark.parametrize("attack", ["missing", "delete", "duplicate", "swap", "wrong-file",
                                    "no-matrix", "move-flag", "wrong-upper", "low", "high"])
def test_archive(tmp_path, monkeypatch, attack):
    name = "33-q3.jsonl.gz"
    rows = records(name)
    raw = (v.ROOT/name).read_bytes()
    if attack in ("low", "high"):
        cli(tmp_path, name, raw, "--n", "1" if attack == "low" else "257")
        return
    if attack == "missing":
        raw = None
    elif attack == "delete":
        raw = packed(rows[1:])
    elif attack == "duplicate":
        raw = packed([rows[0], rows[0], rows[2]])
    elif attack == "swap":
        for c in rows[:2]:
            c["branches"]["pure"], c["branches"]["impure"] = c["branches"]["impure"], c["branches"]["pure"]
        raw = packed(rows)
    elif attack == "wrong-file":
        raw = (v.ROOT/"33-q2.jsonl.gz").read_bytes()
    elif attack == "no-matrix":
        name, raw = "matrices.jsonl.gz", packed(M[1:])
    else:
        name = "comparison.csv"
        lines = (v.ROOT/name).read_text().splitlines()
        if attack == "move-flag":
            lines[1], lines[3] = lines[1][:-1]+"1", lines[3][:-1]+"0"
        else:
            lines[1] = lines[1].replace(",11,0", ",12,0")
        raw = ("\n".join(lines)+"\n").encode()
    cli(tmp_path, name, raw)
    if raw:
        # Exercise the mathematical and coverage checks even with a re-pinned archive.
        monkeypatch.setitem(v.DIGEST, name, hashlib.sha256(raw).hexdigest())
    with pytest.raises(ValueError):
        v.replay(tmp_path/"data")


def test_printed_ternary_system():
    paper = (v.ROOT.parent/"paper"/"main.tex").read_text()
    example = paper.split(r"\subsection{A ternary example}", 1)[1].split(r"\]", 1)[0]
    matrix, labels, rhs = re.findall(r"\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}", example, re.S)
    weights = [79, 80, 81, 90]

    def coefficient(j, w):
        return sum((-1)**i * comb(w, i)*comb(90-w, j-i)*8**(j-i) for i in range(j+1))

    rows = [list(map(int, row.split("&"))) for row in matrix.split(r"\\")]
    assert rows == [[coefficient(j, w) for w in weights] for j in range(4)]
    assert labels.split(r"\\") == [f"A_{{{w}}}" for w in weights]
    assert list(map(int, rhs.split(r"\\"))) == [3**8-1] + [-coefficient(j, 0) for j in range(1, 4)]


def test_manuscript_rows_and_example():
    paper = (v.ROOT.parent/"paper"/"main.tex").read_text()
    pattern = r"^(\d+) & (\d+) & (\d+) & (\d+) & (\d+)--(\d+) & (\d+) & (.+?)\\\\$"
    rows = re.findall(pattern, paper, re.M)
    assert len(rows) == len(C)
    table = v.catalogue((v.ROOT/"comparison.csv").read_bytes())
    observed = {}
    for b, q, n, k, lo, hi, u, mark in rows:
        assert mark in ("--", r"\(\ast\)")
        observed[int(q), int(n), int(k)] = (int(b), int(lo), int(hi), int(u), int(mark != "--"))
    assert observed == table
    K = v.kernel(3, 90)
    weights = [0, 79, 80, 81, 90]
    nums = [11, 51840, 14256, 880, 5184]
    assert [sum(row[w]*a for w, a in zip(weights, nums)) for row in K[:4]] == [6561*11, 0, 0, 0]
    assert 2*nums[-1] > 632*11
    y = (6261850624, 771433408, 14735039)
    a, b, g = -1053798668943360, 431584608256, 906506132258816
    f = [a*(r == 0)+b-g*(1 <= r <= 3)+sum(t*(K[j][r]-6561*(j == r))
         for j, t in enumerate(y, 1)) for r in range(91)]
    assert f[80] == min(f) == 178623446896
    assert a+6561*b-2*g == -35184318693376
    assert all(str(x) in paper for x in (a, b, g, *y, min(f), a+6561*b-2*g))
    assert v.lower(next(m for m in M if m["d"] == 5)) == 62482


@pytest.mark.parametrize("q", [2, 3, 4, 5, 7, 11, 13])
def test_point_transforms(q):
    n = 10
    for w in range(n+1):
        for a, b in [(q*q-1, 1), (q+1, q-1)]:
            actual = v.poly(n, w, a, b)
            for j in range(n+1):
                expected = sum(comb(n-w, j-i)*a**(j-i)*b**(n-w-j+i)*comb(w, i)*(-1)**i
                               for i in range(max(0, j-n+w), min(j, w)+1))
                assert actual[j] == expected
    if q == 4:
        # The projective points are binary. Counting over GF(4) changes the floor.
        assert v.interval(4, 66, 59) == (58, 64)


POINTS = records("feasible.jsonl.gz")


@pytest.mark.parametrize("attack", ["omit", "repeat", "swap", "q", "n", "d", "den",
                                    "boolean", "negative", "index", "support", "origin",
                                    "normalization", "dual", "shadow", "Plotkin"])
def test_primal_mutations(attack, tmp_path):
    rows = deepcopy(POINTS)
    p = rows[0]
    w = p["weights"]
    assert (p["q"], p["n"], p["k"], p["den"]) == (2, 23, 14, 21)
    if attack == "omit":
        rows.pop()
    elif attack == "repeat":
        rows[1] = p
    elif attack == "swap":
        w, rows[1]["weights"] = rows[1]["weights"], w
        p["weights"] = w
    elif attack in ("q", "n", "d", "den"):
        p[attack] = {"q": 6, "n": True, "d": 5, "den": 0}[attack]
    elif attack in ("boolean", "negative"):
        w["4"] = True if attack == "boolean" else -1
    elif attack in ("index", "support", "origin"):
        w[{"index": "04", "support": "3", "origin": "0"}[attack]] = w.pop("4")
    elif attack == "normalization":
        w["4"] += 1
    elif attack == "dual":
        w["4"] += 1
        w["16"] -= 1
    elif attack == "shadow":
        p.update(den=5187, weights={"4": 9016, "16": 482885, "17": 1933288, "23": 225368})
    elif attack == "Plotkin":
        p.update(n=30, k=21, den=3, weights={"12": 10, "22": 1350, "24": 75, "30": 98})
    if attack not in ("omit", "repeat"):
        expected = attack if attack in ("dual", "shadow", "Plotkin", "normalization") else None
        with pytest.raises(ValueError, match=expected):
            v.primal(p)
    raw = packed(rows)
    with pytest.raises(ValueError):
        v.feasible(raw)
    cli(tmp_path, "feasible.jsonl.gz", raw)


def test_high_dual_and_full_weight(monkeypatch):
    point = next(p for p in POINTS if p["q"] == 3 and str(p["n"]) in p["weights"])
    assert v.primal(point) in v.TARGETS
    original = v.poly

    def changed(n, r, a, b=1):
        values = original(n, r, a, b)
        if b == 1 and r == 0:
            values[n] = -(9**(2*n))
        return values

    monkeypatch.setattr(v, "poly", changed)
    with pytest.raises(ValueError, match="point dual row"):
        v.primal(point)


def test_printed_feasible_set():
    paper = (v.ROOT.parent/"paper"/"main.tex").read_text()
    section = paper.split(r"\label{sec:boundary}", 1)[1].split(r"\bottomrule", 1)[0]
    printed = set()
    for line in section.splitlines():
        if not re.match(r"^\d+ &", line):
            continue
        q, m, ranges, count = line.removesuffix(r"\\").split(" & ")
        start = len(printed)
        for span in ranges.split(", "):
            edges = list(map(int, span.split("--")))
            assert 1 <= len(edges) <= 2 and edges[0] <= edges[-1]
            for n in range(edges[0], edges[-1]+1):
                key = int(q), n, n-int(m)
                assert key not in printed
                printed.add(key)
        assert len(printed)-start == int(count)
    assert printed == v.TARGETS and len(printed) == 714
    assert POINTS[0] == dict(q=2, n=23, k=14, d=4, den=21,
                            weights={"4": 13, "16": 6090, "18": 3459, "22": 1169})
    assert "(a_4,a_{16},a_{18},a_{22})=(13,6090,3459,1169)" in paper
