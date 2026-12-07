# -*- coding: utf-8 -*-
"""
clean_pdb.py — Task 2 结构预处理

从 raw/ 读取 RCSB 下载的原始 PDB，按考核要求清洗后写到 clean/。

每个结构的处理规则：
  1EMA (GFP)          : 只留 A 链；删水；MSE(硒代甲硫氨酸) 还原为 MET；
                        保留发色团 CRO（它是高亮目标，共价嵌在链内）
  1M17 (EGFR+erlotinib): 只留 A 链；删水；保留配体 AQ4
  1BRS (barnase-barstar): 只留 A、D 两条链（一份复合物）；删水；
                        其余 B/C/E/F 是同晶体的另外两份拷贝，删除

同时处理：水分子(HOH/WAT/DOD)、仅保留主构象(altLoc 为空格或 A)。

PDB 是定宽格式，按列位操作，不要用 split —— 否则原子名/坐标的对齐会乱。
  col  1-6   record type   (ATOM / HETATM)
  col 13-16  atom name      索引 12:16
  col 17     altLoc         索引 16
  col 18-20  residue name   索引 17:20
  col 22     chain ID       索引 21
  col 23-26  residue number 索引 22:26
  col 77-78  element        索引 76:78
"""

import os
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(BASE, "raw")
CLEAN = os.path.join(BASE, "clean")

WATER = {"HOH", "WAT", "DOD"}

# 每个结构的规则：保留哪些链 / 额外保留哪些非标准残基 / 是否把 MSE 还原成 MET
CONFIG = {
    "1EMA": {"chains": {"A"}, "keep_het": {"CRO"}, "mse_to_met": True},
    "1M17": {"chains": {"A"}, "keep_het": {"AQ4"}, "mse_to_met": False},
    "1BRS": {"chains": {"A", "D"}, "keep_het": set(), "mse_to_met": False},
}


def fix_mse(line):
    """MSE -> MET：残基名改 MET，硒原子 SE 改成硫原子 SD，元素改 S。

    1EMA 是硒代蛋白晶体结构，MSE 属于蛋白链的一部分。若当作杂原子丢掉，
    链上会缺残基、cartoon 表示会断开。
    """
    line = line[:17] + "MET" + line[20:]          # 残基名
    if line[12:16].strip() == "SE":
        line = line[:12] + " SD " + line[16:]     # 原子名
        if len(line) >= 78:
            line = line[:76] + " S" + line[78:]   # 元素
    return line


def clean_one(pdb_id):
    cfg = CONFIG[pdb_id]
    src = os.path.join(RAW, pdb_id + ".pdb")
    dst = os.path.join(CLEAN, pdb_id + ".pdb")

    kept = []
    stat = {"water": 0, "other_chain": 0, "other_het": 0, "altloc": 0, "mse": 0}

    with open(src, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            line = line.rstrip("\r\n")
            if len(line) < 78:
                line = line.ljust(78)

            resname = line[17:20].strip()
            chain = line[21]

            if resname in WATER:
                stat["water"] += 1
                continue
            if chain not in cfg["chains"]:
                stat["other_chain"] += 1
                continue
            if line.startswith("HETATM") and resname not in cfg["keep_het"] \
                    and not (cfg["mse_to_met"] and resname == "MSE"):
                stat["other_het"] += 1
                continue
            if line[16] not in (" ", "A"):        # 只留主构象，避免同一原子出现两次
                stat["altloc"] += 1
                continue
            if cfg["mse_to_met"] and resname == "MSE":
                line = fix_mse(line)
                stat["mse"] += 1

            kept.append((chain, line))

    # 按链排序输出，链之间插 TER（方便其他工具识别链边界）
    kept.sort(key=lambda t: t[0])
    with open(dst, "w", encoding="utf-8", newline="\n") as out:
        last = None
        for chain, line in kept:
            if last is not None and chain != last:
                out.write("TER\n")
            out.write(line + "\n")
            last = chain
        out.write("TER\nEND\n")

    residues = {(line[21], line[22:26], line[17:20].strip()) for _, line in kept}
    chains = sorted({c for c, _ in kept})
    print("== %s ==" % pdb_id)
    print("   链: %s" % ", ".join(chains))
    print("   原子: %d   残基: %d" % (len(kept), len(residues)))
    print("   丢弃: 水=%d  非目标链原子=%d  其他杂原子=%d  重复构象=%d  转换MSE原子=%d"
          % (stat["water"], stat["other_chain"], stat["other_het"],
             stat["altloc"], stat["mse"]))
    return len(kept), residues


def main():
    os.makedirs(CLEAN, exist_ok=True)
    summary = {}
    for pdb_id in CONFIG:
        summary[pdb_id] = clean_one(pdb_id)
    print()

    # 自检：高亮目标是否还在
    def has(pdb_id, resname, resseq=None):
        found = [r for r in summary[pdb_id][1]
                 if r[2] == resname and (resseq is None or int(r[1]) == resseq)]
        return sorted(int(r[1]) for r in found)

    cro = has("1EMA", "CRO")
    aq4 = has("1M17", "AQ4")
    print("自检:")
    print("   1EMA CRO   :", cro if cro else "!! 缺失")
    print("   1M17 AQ4   :", aq4 if aq4 else "!! 缺失")
    print("   1BRS 链    :", sorted({r[0] for r in summary["1BRS"][1]}))
    print("   1EMA 残留 MSE:", has("1EMA", "MSE") or "无（已全部转为 MET）")


if __name__ == "__main__":
    sys.exit(main())
