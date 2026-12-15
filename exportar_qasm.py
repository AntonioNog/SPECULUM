"""Strict round trip of the X/CX/CCX subset of OpenQASM 3."""

import argparse, gzip, re
from itertools import zip_longest
from pathlib import Path
from nucomp_lineal import Nucomp, Speculum
from ancho import recursos


def stream(path, mode):
    return (gzip.open if str(path).endswith(".gz") else open)(
        path, mode + "t", encoding="ascii"
    )


def header(W):
    return ["OPENQASM 3.0;", 'include "stdgates.inc";', f"qubit[{W}] q;"]


def write(model, path):
    with stream(path, "x") as f:
        for line in header(model.plan()[0]):
            print(line, file=f)
        for gate in model.gates():
            print(
                ("", "x", "cx", "ccx")[len(gate)],
                ",".join(f"q[{i}]" for i in gate) + ";",
                file=f,
            )


def parse(path, W):
    with stream(path, "r") as f:
        for line in header(W):
            if f.readline().strip() != line:
                raise ValueError("header")
        for line in f:
            if not re.fullmatch(r"(x|cx|ccx) q\[\d+\](,q\[\d+\]){0,2};", line.strip()):
                raise ValueError(line)
            gate = tuple(map(int, re.findall(r"\d+", line)))
            if (
                len(gate) != len(set(gate))
                or max(gate) >= W
                or len(gate) != len(line.split()[0])
            ):
                raise ValueError(line)
            yield gate


def check(model, path):
    i = 0
    for i, (a, b) in enumerate(
        zip_longest(model.gates(), parse(path, model.plan()[0])), 1
    ):
        if a != b:
            raise ValueError((i, a, b))
    return i


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("w", type=int)
    arg.add_argument("output", type=Path)
    arg.add_argument("--nucomp", action="store_true")
    arg.add_argument("--limit", type=int)
    arg.add_argument("--large", action="store_true")
    opt = arg.parse_args()
    if opt.limit and not opt.nucomp:
        arg.error("--limit requires --nucomp")
    model = (
        Nucomp(opt.w, limit=opt.limit) if opt.nucomp else Speculum(opt.w, shared=True)
    )
    r = recursos(model)
    print(r, flush=True)
    if sum(r[k] for k in ("X", "CX", "CCX")) > 2000000 and not opt.large:
        arg.error("Large file. Check free space and pass --large if intended.")
    write(model, opt.output)
    print("Verified gates:", check(model, opt.output))
