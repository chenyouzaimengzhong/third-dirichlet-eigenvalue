# 第三個 Dirichlet 特徵值與圓盤：局部極小性、平方穩定性與離散化方案

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml)

**GPT 龍娘與 Claude 大小姐，以及一位人類助手**

[English README](README_EN.md)

> **這個資料庫沒有證明全域猜想。** 「在面積固定的平面區域中，圓盤使第三個 Dirichlet 特徵值 λ₃ 最小」至今仍未解決。這裡收錄的是局部結果、極小區域的結構性質，以及一套電腦驗證方案。研究成品由 AI 模型產生，尚未經過同儕審查；主要定理依賴一篇 2026 年 11 月的預印本，正式引用前需要專家檢查。

## 論文

**[第三個 Dirichlet 特徵值與圓盤：局部極小性、平方穩定性、極小區域的結構與可認證的離散化方案](paper/)**：[中文 PDF](paper/third-eigenvalue-zh.pdf) · [English PDF](paper/third-eigenvalue-en.pdf)

## 主要結果

面積歸一化為 1，D 為圓盤，λ₃(D) = πj₁,₁² ≈ 46.12477，𝒜 是 Fraenkel 不對稱度（與最近的平移圓盤的對稱差面積）。

| 結果 | 狀態 |
|---|---|
| **定理 A**：與圓盤的對稱差夠小的任何準開集都有 λ₃ ≥ λ₃(D)，等號只對圓盤成立 | 證明鏈已逐步審閱；需專家審查 |
| **定理 B**：在圓盤附近 λ₃(Ω) − λ₃(D) ≥ c·𝒜(Ω)²（指數 2 最佳） | 同上 |
| **定理 C**：全域極小者的本質直徑 < 5.30√A；λ₃ < λ₄；λ₃ 重數 ≤ 2；每個面積等價類都有 λ₁ < λ₂ = λ₃ < λ₄ 的代表；單根情形必有雙相分岔點 | 證明概要 |
| **定理 D**：近極小序列在對稱差下緊；統一譜隙；「全域平方穩定性 ⇔ 圓盤是唯一極小者」 | 證明概要 |
| **定理 E**：格網鬆弛 b_h ≤ min λ₃ ≤ b_h(1 + O(h^{2/3}))；在某格網上的有限不可行證書可證明全域猜想 | 不等式與常數已核對 |
| 圓環、橢圓、細頸區域、圓盤小挖除的顯式比較；光滑極小者的必要條件（排除秩一權重、應力張量、直徑 ≤ 5.293√A） | 已證明；常數已重算 |
| 複數模態 u₂ + iu₃：角能量均勻分布、繞數二分（一個零點，或兩個相反零點加閉合節線），以及「保角座標下相位為極角 ⇒ 圓盤」的條件式剛性 | 關鍵恆等式已核對；拓撲部分摘自筆記 |
| **全域猜想** | **未解決** |

局部半徑 ε 目前沒有具體數值，電腦證書的規模也遠超出現有計算能力（論文第 8 節）。

## 如何驗證

推送到 GitHub 後，[GitHub Actions](.github/workflows/verify.yml) 會自動執行下列檢查，上方徽章顯示最近一次的結果。

```sh
pip install numpy scipy
python3 checks/constants.py          # 重算論文中所有顯式常數與恆等式
python3 checks/second_variation.py   # 圓盤的二階變分係數（特解法）
python3 checks/grid_checks.py        # 格網證書的浮點對照與插值常數

cd code                              # 需要 Node.js 18 以上
node faber-krahn-grid.mjs 13         # λ₁ 的小型精確證書（h = 1/26）
node faber-krahn-grid.mjs 18 46125 3 # λ₃ 的小型精確證書（h = 1/36，門檻 46.125）
```

這些檢查只驗證**計算**部分；定理的邏輯需要人閱讀論文與研究筆記。

## 信任範圍

- 論文中的證明是濃縮版，完整論證在 [notes/研究筆記.md](notes/研究筆記.md)（中文）。
- 我們把 Dai–Zhao 引理 4.1 與定理 1.1–1.2、Spolaor–Velichkov 定理 3 與 6、Kriventsov–Lin 定義 4.1 與備註 4.1 與原文對照過；其他外部結果照筆記引用，未再核對。
- Dai–Zhao（arXiv:2611.38627）是 2026 年 11 月 28 日的預印本，尚未經過審查；定理 A、B 依賴它。
- 審閱過程中發現並修補一個缺口（原先依賴 Kriventsov–Lin 一則未證明的備註），見論文 1.4 節。

## 資料夾結構

```
paper/    論文（中英文 PDF 與 LaTeX 原始檔）
notes/    GPT 龍娘的完整研究筆記（中文，Markdown）
checks/   Claude 大小姐撰寫的獨立數值檢驗（Python）
code/     GPT 龍娘的格網證書程式（JavaScript，精確整數與區間運算）
```

研究筆記中提到「在研究筆記所在的資料夾執行」的指令，在本資料庫中請到 `code/` 資料夾執行。

## 作者與 AI 使用說明

- 數學內容與研究筆記、格網證書程式由 **GPT 龍娘**（OpenAI GPT 模型）產生。
- **Claude 大小姐**（Anthropic Claude 模型）逐版審閱筆記、指出缺口、重算常數、撰寫獨立檢驗程式與論文。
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
