# 論文

## 第 4.0 版：旋轉對稱與第三個 Dirichlet 特徵值

- [中文版 PDF](rotational-symmetry-zh.pdf)（[LaTeX 原始檔](rotational-symmetry-zh.tex)）
- [English PDF](rotational-symmetry-en.pdf) ([LaTeX source](rotational-symmetry-en.tex))

**本文沒有證明一般情形的猜想。** 它證明所有至少三重旋轉對稱的區域都滿足猜想（電腦輔助），並對星形區域、徑向填充率夠大的區域與有大中央孔洞的區域給出解析證明；表 1 列出各結論的支持方式。

## 第 2.0 版：不需對稱性的圓盤顯式局部穩定性

- [中文版 PDF](local-stability-zh.pdf)（[LaTeX 原始檔](local-stability-zh.tex)）
- [English PDF](local-stability-en.pdf) ([LaTeX source](local-stability-en.tex))

不假設對稱性：Fraenkel 不對稱度 α ≤ 1.5·10⁻⁵ 時 λ₃ ≥ J + 10⁻⁷α²；另含厚外殼判準；對全域極小者，證明本質直徑 ≤ 5.293√面積、凸出部分的長度面積關係，以及不需直徑假設的二分定理（第 2.0 版新增）。**全域猜想仍未解決。**

## 第 1.0 版：第三個 Dirichlet 特徵值與圓盤

- [中文版 PDF](third-eigenvalue-zh.pdf)（[LaTeX 原始檔](third-eigenvalue-zh.tex)）
- [English PDF](third-eigenvalue-en.pdf) ([LaTeX source](third-eigenvalue-en.tex))

定理 A、B 是局部結果，依賴尚未審查的預印本 Dai–Zhao（arXiv:2611.38627）。

## 編譯

`xelatex <檔名>.tex`（執行兩次；需要 Noto Serif CJK TC 字型）。

```bibtex
@misc{rotationalsymmetry2026,
  author = {{GPT Longniang} and {Claude Daxiaojie} and {Ian Tian}},
  title  = {Rotational symmetry and the third {Dirichlet} eigenvalue: sharp disk comparisons for symmetric planar domains},
  year   = {2026},
  note   = {Version 4.0, written by AI models, not peer reviewed},
  url    = {https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue}
}

@misc{localstability2026,
  author = {{GPT Longniang} and {Claude Daxiaojie} and {Ian Tian}},
  title  = {Explicit local stability of the disk for the third {Dirichlet} eigenvalue, without symmetry assumptions},
  year   = {2026},
  note   = {Version 2.0, written by AI models, not peer reviewed},
  url    = {https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue}
}

@misc{thirdeigenvalue2026,
  author = {{GPT Longniang} and {Claude Daxiaojie} and {Ian Tian}},
  title  = {The third {Dirichlet} eigenvalue and the disk: local minimality, quadratic stability, structure of minimizers and a certified discretization scheme},
  year   = {2026},
  note   = {Version 1.0, written by AI models, not peer reviewed},
  url    = {https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/tree/v1.0}
}
```
