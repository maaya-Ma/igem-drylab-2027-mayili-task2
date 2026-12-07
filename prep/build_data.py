# -*- coding: utf-8 -*-
"""
build_data.py — 计算 5 A 接触残基，并打包成网页用的数据

输入: clean/*.pdb   (由 clean_pdb.py 生成)
输出: data/structures.js   ->  window.PROTEIN_DATA = {...}

判据（考核文档原文）:
    若某残基的任一重原子(不含氢)距高亮目标(高亮目标)的任一重原子 <= 5 A,
    该残基即为接触残基。

三个结构的目标:
    1EMA : CRO 66 (发色团)。注意 CRO 本身就在 A 链内，必须把自己排除，
           否则它会以 0 A 的距离出现在结果里。
    1M17 : AQ4 (erlotinib)。
    1BRS : 没有配体，目标是对面那条链。两个方向都要算:
           D链原子 -> 筛A链残基 ;  A链原子 -> 筛D链残基
"""

import json
import os
from collections import defaultdict

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLEAN = os.path.join(BASE, "clean")
DATA = os.path.join(BASE, "data")

CUTOFF = 5.0                      # 接触判据, 单位 A
MIN_STD, MAX_STD = "ALA", "VAL"   # 仅用于判断非标准残基

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


class Atom:
    __slots__ = ("chain", "resi", "resn", "name", "elem", "xyz")

    def __init__(self, chain, resi, resn, name, elem, xyz):
        self.chain = chain
        self.resi = resi
        self.resn = resn
        self.name = name
        self.elem = elem
        self.xyz = xyz


def parse_pdb(path):
    atoms = []
    for line in open(path, encoding="utf-8", errors="ignore"):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        elem = line[76:78].strip().upper()
        name = line[12:16].strip()
        if not elem:                                # 有些文件缺元素列，从原子名推断
            elem = name.lstrip("0123456789")[:1].upper()
        if elem in ("H", "D"):                      # 重原子口径: 排除氢
            continue
        atoms.append(Atom(
            chain=line[21],
            resi=int(line[22:26]),
            resn=line[17:20].strip(),
            name=name,
            elem=elem,
            xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
        ))
    return atoms


def contact_residues(targets, candidates, cutoff=CUTOFF):
    """返回 {残基key: 最近距离} —— 任一重原子对 <= cutoff 即算接触。"""
    if not targets or not candidates:
        return {}

    T = np.array([a.xyz for a in targets], dtype=float)
    groups = defaultdict(list)
    for a in candidates:
        groups[(a.chain, a.resi, a.resn)].append(a)

    keys = list(groups)
    C = np.array([a.xyz for k in keys for a in groups[k]], dtype=float)
    bounds = np.cumsum([0] + [len(groups[k]) for k in keys])

    # 一块一块算，避免大结构一次性生成过大的距离矩阵
    out = {}
    for i, k in enumerate(keys):
        sub = C[bounds[i]:bounds[i + 1]]
        d = np.linalg.norm(sub[:, None, :] - T[None, :, :], axis=2).min()
        if d <= cutoff:
            out[k] = float(d)
    return out


def load(pdb_id):
    atoms = parse_pdb(os.path.join(CLEAN, pdb_id + ".pdb"))
    return atoms


def build_1ema():
    atoms = load("1EMA")
    targets = [a for a in atoms if a.resn == "CRO" and a.resi == 66]
    cands = [a for a in atoms if not (a.resn == "CRO" and a.resi == 66)]
    hits = contact_residues(targets, cands)
    return {
        "id": "1EMA",
        "name": "Green Fluorescent Protein",
        "subtitle": "Aequorea victoria GFP · Chain A",
        "blurb": "The classic synthetic-biology part that makes cells glow green. "
                 "Its chromophore (CRO 66) is not a separate small molecule: it is "
                 "covalently built into the polypeptide chain, so it sits inside the "
                 "beta-barrel it is part of.",
        "target": {"label": "CRO 66", "desc": "chromophore, covalently embedded in chain A",
                   "resn": "CRO", "resi": 66, "chains": ["A"]},
        "contacts": hits,
    }


def build_1m17():
    atoms = load("1M17")
    targets = [a for a in atoms if a.resn == "AQ4"]
    cands = [a for a in atoms if a.resn != "AQ4"]
    hits = contact_residues(targets, cands)
    return {
        "id": "1M17",
        "name": "EGFR Kinase + Erlotinib",
        "subtitle": "Epidermal growth factor receptor · Chain A",
        "blurb": "A targeted lung-cancer drug bound to its kinase target. Erlotinib "
                 "(AQ4) occupies the ATP-binding cleft — the pocket the enzyme needs "
                 "to phosphorylate its substrates.",
        "target": {"label": "AQ4", "desc": "erlotinib, a targeted lung-cancer drug",
                   "resn": "AQ4", "resi": None, "chains": ["A"]},
        "contacts": hits,
    }


def build_1brs():
    atoms = load("1BRS")
    chain_a = [a for a in atoms if a.chain == "A"]
    chain_d = [a for a in atoms if a.chain == "D"]

    hits = {}
    hits.update(contact_residues(chain_d, chain_a))   # D -> 筛 A 链残基
    hits.update(contact_residues(chain_a, chain_d))   # A -> 筛 D 链残基

    return {
        "id": "1BRS",
        "name": "Barnase–Barstar Complex",
        "subtitle": "A classic tightly-bound protein–protein pair · Chains A & D",
        "blurb": "Barnase (chain A) is a ribonuclease; barstar (chain D) is its "
                 "inhibitor. Their interface buries a large surface and is one of the "
                 "textbook examples of ultra-tight protein–protein recognition.",
        "target": {"label": "Chain D ↔ Chain A", "desc": "the opposing chain",
                   "resn": None, "resi": None, "chains": ["A", "D"]},
        "contacts": hits,
    }


def pack(built):
    """把结构 + 清洗后的 PDB 文本打包成一条记录。"""
    pdb_path = os.path.join(CLEAN, built["id"] + ".pdb")
    pdb_text = open(pdb_path, encoding="utf-8").read()
    hits = built.pop("contacts")

    contacts = sorted(
        ({"chain": c, "resi": r, "resn": n, "min": round(d, 2)}
         for (c, r, n), d in hits.items()),
        key=lambda x: (x["chain"], x["resi"]),
    )
    residues = sorted({(a.chain, a.resi, a.resn)
                       for a in parse_pdb(pdb_path)})

    built["pdb"] = pdb_text
    built["contacts"] = contacts
    built["stats"] = {
        "atoms": sum(1 for ln in pdb_text.splitlines() if ln.startswith(("ATOM", "HETATM"))),
        "residues": len(residues),
        "contactCount": len(contacts),
        "chains": sorted({r[0] for r in residues}),
    }
    built["residues"] = [{"chain": c, "resi": r, "resn": n} for c, r, n in residues]
    return built


def main():
    os.makedirs(DATA, exist_ok=True)
    structures = [pack(b) for b in (build_1ema(), build_1m17(), build_1brs())]

    payload = {
        "meta": {
            "source": "RCSB PDB",
            "criterion": "any heavy-atom pair within %.1f A of the highlight target" % CUTOFF,
            "water": "removed",
        },
        "structures": structures,
    }

    out = os.path.join(DATA, "structures.js")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("/* generated by prep/build_data.py — do not edit by hand */\n")
        fh.write("window.PROTEIN_DATA = ")
        json.dump(payload, fh, ensure_ascii=False, separators=(",", ":"))
        fh.write(";\n")

    print("写出:", out, "(%.1f KB)" % (os.path.getsize(out) / 1024.0))
    print()
    for s in structures:
        print("== %s ==" % s["id"])
        st = s["stats"]
        print("   原子 %d / 残基 %d / 链 %s / 接触残基 %d"
              % (st["atoms"], st["residues"], ",".join(st["chains"]), st["contactCount"]))
        by_chain = defaultdict(list)
        for c in s["contacts"]:
            by_chain[c["chain"]].append("%s%d(%.1f)" % (c["resn"], c["resi"], c["min"]))
        for ch in sorted(by_chain):
            line = " ".join(by_chain[ch])
            print("   %s链: %s" % (ch, line))
        print()


if __name__ == "__main__":
    main()
