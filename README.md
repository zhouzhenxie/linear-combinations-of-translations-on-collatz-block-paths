# P08 · Linear combinations of translations on Collatz block paths: Sparse constraints and the cost of constancy

**Collatz 块路径上的平移和、稀疏约束与常值区间**

Zhouzhen Xie · Revised manuscript · 署名修订稿

[PDF](P08.pdf)　[TeX](main.tex)　[Code · 复算程序](anc/)　[Collection · 九篇合稿](https://github.com/zhouzhenxie/collatz-ab/blob/main/PAPERS.md)

The shortcut Collatz map records O for an odd input and E for an even input. Here A = OOOOEE and B = OOOOOEE. 以 O、E 标记简化 Collatz 映射每步输入的奇偶性。

Choose integer coefficients that cancel the starting states and keep the normalized translation sum at one value in $(0,1)$ for lengths $L,\ldots,L+h$. Let $d$ be the least possible largest starting index. For independent identically distributed A/B letters with both probabilities positive, $d/h$ converges to 1 in probability as $h\to\infty$ with $h=o(L^{2/3})$.

用整数系数消去起点和，使归一化平移和在长度 $L,\ldots,L+h$ 上恒为 $(0,1)$ 内的同一个数。令 $d$ 为所需最大起始下标的最小值。若 A、B 独立同分布且两种字母的概率均为正，当 $h\to\infty$ 且 $h=o(L^{2/3})$ 时，$d/h$ 依概率趋于 1。

## Reproduction · 复算

The [verification driver](anc/verify.py) runs 12 scripts and compares their combined output with the [reference transcript](anc/results.txt). See the [supplement guide](anc/README.txt) for coverage.

12 个程序检验秩、局部构造和有限窗口等算例，并与归档输出比对。概率极限需由正文论证。

Run from the repository root with Python 3.12 and assertions enabled. 在仓库根目录执行以下命令，保留 Python 断言。

```sh
sha256sum -c SHA256SUMS --quiet
python3 -B verify_paper.py
```

Use `python3 -B verify_paper.py --build` to check the PDF against the TeX sources with Tectonic and Poppler. 已缓存 TeX 依赖时可加 `--offline` 离线重编。

## Research status · 研究状态

The manuscript discloses generative AI assistance and awaits independent human peer review. Whether one positive integer can generate infinitely many consecutive A/B blocks remains open.

文稿已披露生成式 AI 的使用，尚未经独立人工同行评议。单个正整数能否连续走完无穷多个 A/B 块仍未解决。

[Project · 总仓库](https://github.com/zhouzhenxie/collatz-ab)　[Combined PDF · 合订本](https://github.com/zhouzhenxie/collatz-ab/blob/main/Collatz-AB-nine-papers.pdf)　[Versions · 版本与勘误](https://github.com/zhouzhenxie/collatz-ab/blob/main/docs/VERSIONS.md)
