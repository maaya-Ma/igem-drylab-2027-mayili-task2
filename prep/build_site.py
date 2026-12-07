# -*- coding: utf-8 -*-
"""
build_site.py — 把 src/index.html 打包成"单文件、完全离线"的 index.html

做的事情：
    1. 读 src/index.html（开发版，用 <script src="..."> 引用外部文件）
    2. 把 vendor/3Dmol-min.js 和 data/structures.js 的内容整段内联进 <script>
    3. 去掉 sourceMappingURL 注释（否则浏览器会去找 .map 文件）
    4. 输出根目录的 index.html，并做离线自检：
         - 不能残留 src="..." / href="..." 之类的外部引用
         - 必须包含内联数据与库
         - 统计 http(s) 出现次数，确保没有可点击的外链
"""

import io
import os
import re

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(BASE, "src", "index.html")
LIB = os.path.join(BASE, "vendor", "3Dmol-min.js")
DATA = os.path.join(BASE, "data", "structures.js")
OUT = os.path.join(BASE, "index.html")


def read(path):
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def inline_js(code):
    """把一段 JS 安全地放进 <script> 标签里。"""
    code = re.sub(r"//[#@]\s*sourceMappingURL=.*", "", code)   # 去掉 sourcemap 指令
    code = code.replace("</script", "<\\/script")              # 防止提前闭合标签
    return code


def main():
    html = read(SRC)

    lib = inline_js(read(LIB))
    data = inline_js(read(DATA))

    # 用内联脚本替换外部引用
    before = html
    html = re.sub(
        r'<script src="\.\./vendor/3Dmol-min\.js"></script>',
        lambda m: "<script>\n" + lib + "\n</script>",
        html,
    )
    html = re.sub(
        r'<script src="\.\./data/structures\.js"></script>',
        lambda m: "<script>\n" + data + "\n</script>",
        html,
    )
    if html == before:
        raise SystemExit("错误：没有找到要替换的 <script src> 标签，检查 src/index.html")

    # 加一句头注释，标明来源与许可（3Dmol.js 是 BSD-3）
    banner = ("<!-- Built from src/index.html by prep/build_site.py. "
              "Bundles 3Dmol.js (BSD-3-Clause, https://3dmol.org). -->\n")
    html = banner + html

    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(html)

    # ---------------- 自检 ----------------
    size_kb = os.path.getsize(OUT) / 1024.0
    print("输出:", OUT)
    print("大小: %.0f KB" % size_kb)
    print()

    ok = True

    leftover = re.findall(r'<script[^>]*\ssrc="([^"]+)"', html)
    print("残留的 <script src>: ", leftover if leftover else "无 ✅")
    ok &= not leftover

    leftover_link = re.findall(r'<link[^>]*href="([^"]+)"', html)
    print("残留的 <link href>:  ", leftover_link if leftover_link else "无 ✅")
    ok &= not leftover_link

    has_data = "window.PROTEIN_DATA" in html
    has_lib = "$3Dmol" in html
    print("内联数据 PROTEIN_DATA:", "有 ✅" if has_data else "缺失 ❌")
    print("内联库 3Dmol:         ", "有 ✅" if has_lib else "缺失 ❌")
    ok &= has_data and has_lib

    for sid in ("1EMA", "1M17", "1BRS"):
        present = ('"%s"' % sid) in html
        print("包含结构 %s:           %s" % (sid, "是 ✅" if present else "否 ❌"))
        ok &= present

    # 可点击外链检查：正文/属性里的 href
    hrefs = re.findall(r'href="(?!\s*#)([^"]+)"', html)
    print("可点击链接 href:       ", hrefs if hrefs else "无 ✅")
    ok &= not hrefs

    urls = re.findall(r"https?://[^\s\"')<>]+", html)
    print("文本中出现的 URL 数量:", len(urls))
    for u in sorted(set(urls))[:8]:
        print("   ", u)
    if len(set(urls)) > 8:
        print("    …")

    print()
    print("离线自检:", "通过 ✅" if ok else "未通过 ❌")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
