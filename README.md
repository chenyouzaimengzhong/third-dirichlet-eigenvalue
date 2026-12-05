# 第三個 Dirichlet 特徵值與圓盤

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml)

**GPT 龍娘與 Claude 大小姐，以及一位人類助手**

[English README](README_EN.md)

> **這個資料庫沒有證明全域猜想。** 「在面積固定的平面區域中，圓盤使第三個 Dirichlet 特徵值 λ₃ 最小」至今仍未解決。這裡收錄兩篇論文：第 2.0 版證明了具旋轉對稱的大類區域滿足猜想，第 1.0 版是圓盤附近的局部結果與極小區域的結構。研究成品由 AI 模型產生，尚未經過同儕審查，正式引用前需要專家檢查。

## 論文

1. **[旋轉對稱與第三個 Dirichlet 特徵值：對稱平面區域的精確圓盤比較](paper/)**（第 2.0 版，2026-12-05）：[中文 PDF](paper/rotational-symmetry-zh.pdf) · [English PDF](paper/rotational-symmetry-en.pdf)
2. **[第三個 Dirichlet 特徵值與圓盤：局部極小性、平方穩定性、極小區域的結構與可認證的離散化方案](paper/)**（第 1.0 版，2026-12-04）：[中文 PDF](paper/third-eigenvalue-zh.pdf) · [English PDF](paper/third-eigenvalue-en.pdf)

## 第 2.0 版的主要結果

記 J = j₁,₁² ≈ 14.682，Λ = πJ ≈ 46.125（圓盤的 |Ω|λ₃）。「k 重對稱」指在繞原點旋轉 2π/k 下不變。

| 結果 | 狀態 |
|---|---|
| **定理 A**：k ≥ 4 重對稱、相對於中心星形 ⇒ \|Ω\|λ₃ ≥ Λ，等號只對圓盤。例如所有 n ≥ 4 的正 n 邊形 | 已證明（k = 4 另用 49 個整數的證書） |
| **定理 B**：k ≥ 5 重對稱的連通區域，徑向填充率 η ≥ J/(k² − 4) ⇒ 同上（容許孔洞） | 已證明 |
| **定理 C**：k ≥ 3 重對稱、中央孔洞面積 ≥ 7/40 ⇒ \|Ω\|λ₁ ≥ 14.7π > Λ | 已證明 |
| **定理 D**：三重對稱星形區域在五種情形成立；反例必須有半徑介於 1/28 與 0.935 的內圓，且外殼起始佔有率 > 1/2 | 部分結果；兩種情形用精確有理數證書 |
| **定理 E**：有 h 個孔洞的光滑區域，二重特徵空間恰有 2 − r 個共同零點 | 已證明 |
| 三重對稱的剩餘區域、二重對稱、無對稱的一般情形 | **未解決** |

主要工具：旋轉角色的精確角向不等式（係數 1 − 4/k²）、巢狀節點域的 Krahn–Szegő 型下界、射線化約加極座標曲線的等周不等式、四重情形的 Bessel 徑向譜隙，以及三重情形的 Riccati／Wronskian 比較。

## 第 1.0 版的主要結果

面積歸一化為 1，D 為圓盤，𝒜 是 Fraenkel 不對稱度（與最近的平移圓盤的對稱差面積）。

| 結果 | 狀態 |
|---|---|
| 與圓盤的對稱差夠小的任何準開集都有 λ₃ ≥ λ₃(D)，等號只對圓盤成立 | 證明鏈已逐步審閱；需專家審查 |
| 在圓盤附近 λ₃(Ω) − λ₃(D) ≥ c·𝒜(Ω)²（指數 2 最佳） | 同上 |
| 全域極小者的本質直徑 < 5.30√A；λ₃ < λ₄；λ₃ 重數 ≤ 2；單根情形必有雙相分岔點 | 證明概要 |
| 近極小序列的緊性、統一譜隙；「全域平方穩定性 ⇔ 圓盤是唯一極小者」 | 證明概要 |
| 格網鬆弛 b_h ≤ min λ₃ ≤ b_h(1 + O(h^{2/3}))；有限不可行證書可證明全域猜想 | 不等式與常數已核對 |

第 1.0 版的定理 A、B 依賴 2026 年 11 月 28 日的預印本 Dai–Zhao（arXiv:2611.38627）。

## 如何驗證

推送到 GitHub 後，[GitHub Actions](.github/workflows/verify.yml) 會自動執行下列檢查，上方徽章顯示最近一次的結果。

```sh
pip install numpy scipy sympy

# 第 2.0 版
python3 checks/check_k4.py           # 四重情形：二階矩 1/3、因式分解、整數梯形和 754644
python3 checks/verify_gpt.py         # 角向不等式、線段 Hardy 比較、中央孔洞的多項式證書
python3 checks/nested_check.py       # 巢狀節點域的一維問題（3c₀、4c₀）
python3 checks/starshaped_check.py   # 射線化約的一維不等式
python3 checks/fourier_check.py      # 較弱的 Fourier 形式
cd code                              # 需要 Node.js 18 以上
node k3-arc-certificate.mjs          # 三重窄花瓣條件（整數）
node k3-s-strip-certificate.mjs      # 一個中間花瓣的整數格點證書
node k3-s-outer-cap-certificate.mjs  # 定理 D(ii)(iii) 的有理數證書（約 6 分鐘）
cd ..

# 第 1.0 版
python3 checks/constants.py
python3 checks/second_variation.py
python3 checks/grid_checks.py
cd code
node faber-krahn-grid.mjs 13
node faber-krahn-grid.mjs 18 46125 3
```

這些檢查只驗證**計算**部分；定理的邏輯需要人閱讀論文與研究筆記。`checks/kfold_fd.py` 是對稱測試形狀的有限差分數值，只作佐證，不在自動檢查中。

## 信任範圍

- 論文中的證明是濃縮版，完整論證在 [notes/研究筆記.md](notes/研究筆記.md)（中文，2026-12-05 版）。
- 第 2.0 版的解析證明由兩個模型獨立檢查；電腦輔助部分用精確有理數運算，浮點數只用來提出候選值。證書的正確性仍依賴程式本身。
- 第 2.0 版各結論的支持方式見論文表 1。

## 資料夾結構

```
paper/    論文（中英文 PDF 與 LaTeX 原始檔）
notes/    GPT 龍娘的完整研究筆記（中文，Markdown）
checks/   Claude 大小姐撰寫的獨立數值檢驗（Python）
code/     GPT 龍娘的證書程式（JavaScript，精確整數與有理數運算）
```

研究筆記中提到「在研究筆記所在的資料夾執行」的指令，在本資料庫中請到 `code/` 資料夾執行。

## 作者與 AI 使用說明

- 數學內容、研究筆記與證書程式主要由 **GPT 龍娘**（OpenAI GPT 模型）產生。
- **Claude 大小姐**（Anthropic Claude 模型）逐版審閱筆記、指出並修正錯誤、重算常數、提出部分論證、撰寫獨立檢驗程式與論文。
- 人類助手負責提出問題、在模型之間傳遞與審閱成果、整理和發布。
- AI 產生的數學可能有錯，歡迎指正。

## 相關資料庫

- [lehmer-ramanujan-tau](https://github.com/chenyouzaimengzhong/lehmer-ramanujan-tau)：Ramanujan τ 函數的 Lehmer 猜想
- [erdos-64-four-cycles](https://github.com/chenyouzaimengzhong/erdos-64-four-cycles)：阿貝爾凱萊圖中的四圈
- [e-plus-pi-research](https://github.com/chenyouzaimengzhong/e-plus-pi-research)：e + π 的無理性
- [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes)：進位複形與鎖定複形
- [birkhoff-lewis-partial-results](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results)：Birkhoff–Lewis 猜想

## 引用與授權

引用請用 [CITATION.cff](CITATION.cff)。程式碼採 [Apache License 2.0](LICENSE)；論文、研究筆記與文件採 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hant)。
