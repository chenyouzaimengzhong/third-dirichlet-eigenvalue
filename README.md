# 第三個 Dirichlet 特徵值與圓盤

[![verify](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/third-dirichlet-eigenvalue/actions/workflows/verify.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25861079.svg)](https://doi.org/10.5281/zenodo.25861079)

**GPT 龍娘與 Claude 大小姐，以及人類助手 Ian Tian**

[English README](README_EN.md)

> **這個資料庫沒有證明全域猜想。** 「在面積固定的平面區域中，圓盤使第三個 Dirichlet 特徵值 λ₃ 最小」至今仍未解決。這裡收錄三篇論文：旋轉對稱論文第 4.0 版證明了所有至少三重旋轉對稱的區域都滿足猜想（電腦輔助證明）；局部穩定性論文第 2.1 版不假設對稱性，給出與圓盤面積差夠小時的顯式下界，並對可能的極小者給出直徑上界與二分定理，另有外包圓缺口與外包橢圓、Fourier 包絡的判準；第 1.0 版是圓盤附近的局部結果與極小區域的結構。研究成品由 AI 模型產生，尚未經過同儕審查，正式引用前需要專家檢查。

## 論文

1. **[旋轉對稱與第三個 Dirichlet 特徵值：對稱平面區域的精確圓盤比較](paper/)**（第 4.0 版，2026-12-13）：[中文 PDF](paper/rotational-symmetry-zh.pdf) · [English PDF](paper/rotational-symmetry-en.pdf)
2. **[第三個 Dirichlet 特徵值：不需對稱性的圓盤顯式局部穩定性](paper/)**（第 2.1 版，2026-12-16）：[中文 PDF](paper/local-stability-zh.pdf) · [English PDF](paper/local-stability-en.pdf)
3. **[第三個 Dirichlet 特徵值與圓盤：局部極小性、平方穩定性、極小區域的結構與可認證的離散化方案](paper/)**（第 1.0 版，2026-12-04）：[中文 PDF](paper/third-eigenvalue-zh.pdf) · [English PDF](paper/third-eigenvalue-en.pdf)

## 旋轉對稱論文（第 4.0 版）的主要結果

記 J = j₁,₁² ≈ 14.682，Λ = πJ ≈ 46.125（圓盤的 |Ω|λ₃）。「k 重對稱」指在繞原點旋轉 2π/k 下不變。

| 結果 | 狀態 |
|---|---|
| **定理 D（4.0 版）**：對任何整數 K ≥ 3，在繞某點旋轉 2π/K 下不變的有界開集 ⇒ \|Ω\|λ₃ ≥ Λ，等號只對圓盤（扣掉零容量集合）；若區域連通，甚至 \|Ω\|λ₂ ≥ Λ。不需要星形或連通假設 | 已證明，電腦輔助：K = 3 的精確整數區間證書（約 10 萬個方塊，十幾秒）；角向常數 K² − 4 隨 K 遞增，判準多項式隨之遞增，所以同一份證書涵蓋所有 K。尚待獨立專家核對證書程式 |
| **定理 A**：k ≥ 4 重對稱、相對於中心星形 ⇒ \|Ω\|λ₃ ≥ Λ，等號只對圓盤。例如所有 n ≥ 4 的正 n 邊形 | 已證明（k = 4 另用 49 個整數的證書） |
| **定理 B**：k ≥ 5 重對稱的連通區域，徑向填充率 η ≥ J/(k² − 4) ⇒ 同上（容許孔洞） | 已證明 |
| **定理 C**：k ≥ 3 重對稱、中央孔洞面積 ≥ 7/40 ⇒ \|Ω\|λ₁ ≥ 14.7π > Λ | 已證明 |
| 定理 A、B、C 現在是定理 D 的特例，但它們的證明是解析的，不需要大型證書 | |
| 第 2.1 版的部分結果（八種情形、外殼判準、等面積比較等）保留在論文第 8.6 節之後，已不再需要 | 已證明 |
| **定理 E**：有 h 個孔洞的光滑區域，二重特徵空間恰有 2 − r 個共同零點 | 已證明 |
| 二重對稱；無對稱的一般情形 | **未解決** |

主要工具：旋轉角色的精確角向不等式（係數 1 − 4/k²）、巢狀節點域的 Krahn–Szegő 型下界、射線化約加極座標曲線的等周不等式、四重情形的 Bessel 徑向譜隙，以及三重情形的「面積半徑」改寫與雙模態比較函數（把 (S) 化為有限個多項式不等式）。

## 局部穩定性論文（第 2.1 版）的主要結果

面積歸一化為 π，α 為 Fraenkel 不對稱度（與最近的單位圓盤的對稱差面積除以 π）。不假設任何對稱性。

| 結果 | 狀態 |
|---|---|
| **定理 A**：α ≤ 1.5·10⁻⁵ ⇒ λ₃ ≥ J + 10⁻⁷α² | 已證明（Claude 已逐步審核；常數以精確有理數核驗） |
| **定理 B**：厚外殼（區域夾在兩個同心圓之間）的八列顯式判準，例如 B₀.₉₅ ⊂ Ω ⊂ B₁.₀₅ | 已證明，精確有理數證書 |
| **定理 C（2.0 版加強）**：任何非圓盤的全域極小者，要麼在 B₀.₉₄ 中有面積比例 > 8·10⁻⁶ 的孔洞，要麼在 B₁.₀₀₂ 之外有面積比例 > 0.0018 的部分；不需直徑假設 | 已證明（Claude 已逐步審核；常數以精確整數核驗） |
| **定理 D（2.0 版新增）**：全域極小者的本質直徑 ≤ 5.293√面積 | 已證明（只用一階最優性條件；Claude 已審核） |
| **定理 E（2.0 版新增）**：極小者任何方向上長度 L ≤ 0.1 的凸出部分，面積比例 > 0.27L²/log(1/L)；另有七組有限尺度的門檻 | 已證明（Claude 已審核，七個比值以 50 位精度獨立重算） |
| **定理 F（2.1 版新增）**：Ω 含於 B_R(c) 時，R²λ₃ ≥ J(1 + 1.18·H_c)，H_c 為 B₀.₀₅R(c) 中缺口的面積比例；不需面積、重心或連通假設；另有任意位置缺口的矩陣版本 | 已證明（Claude 已逐步推導） |
| **定理 G（2.1 版新增）**：面積 π 的集合若含於半軸 a ≥ 1.06、ab ≤ 1.0049 的橢圓，或含於三族二至六階 Fourier 包絡內，則 λ₃ > J，不論孔洞 | 已證明（函數與梯度聯合判準＋區間 LDLᵀ 證書；橢圓部分另以 Mathieu 函數獨立核對） |
| **命題 11.2（2.1 版新增）**：純 n 階角向包絡（n = 3,…,6）容許的多餘面積為 Cₙε² + O(ε³)，C₃ ≈ 1.1513；三階是最難的方向 | 已證明（Cₙ 以 25 位精度獨立重算，並與第 1.0 版論文以另一方法算出的二階係數一致） |
| 逐圓不等式的反例，以及雙瓣判準 s − \|η\| ≤ 3/10 ⇒ λ₃ ≥ 15 | 已證明 |
| 全域猜想（需要涵蓋中間區域的全域證書） | **未解決** |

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

# 第 4.0 版：所有 K ≥ 3 與無對稱局部穩定性
cd code
node kfold-universal-two-mode.mjs            # 角向常數比較＋徑向證書（約 15 秒）
node asymmetric-area-green.mjs               # 局部穩定性定理 A 與二分定理 C（帶直徑的版本）
node stationary-outer-tail.mjs               # 定理 E 的七組門檻與定理 C 極小者版本（2.0 版）
node asymmetric-thick-shell-certificate.mjs  # 厚外殼證書（八列）
node asymmetric-trace-certificate.mjs        # 薄外殼與雙瓣判準
node asymmetric-phase-pair.mjs               # 逐圓不等式的反例（數值）

# 局部穩定性第 2.1 版
node route-a-capped-spectrum.mjs 224        # 定理 F 的常數與共用區間函式庫
node route-a-ellipse.mjs 224                # 定理 G(i)：橢圓包絡
node route-a-fourier.mjs 224                # 定理 G(ii)：Fourier 包絡的三棵細分樹（約 1 分鐘）
node route-a-pure.mjs 224                   # 純角向模態的 Cₙ 與 56 個夾界
node route-a-pure-cap.mjs 224               # 有限矩陣無法排除純模態（注記 11.3）

# 第 3.0 版：定理 D（K = 3）
node k3-s-universal-two-mode.mjs             # 定理 D 的整數區間證書（約 15 秒）
node k3-s-universal-two-mode.mjs --refine    # 換一種細分與精度重跑
node k3-s-universal-algebra-check.mjs        # 展開後的多項式與原式的浮點比對
node k3-s-area-barrier.mjs                   # 星形情形的第二個證明（逐格整數證書）
node k3-s-area-barrier.mjs --refine
cd ..

# 第 2.x 版
python3 checks/check_k4.py           # 四重情形：二階矩 1/3、因式分解、整數梯形和 754644
python3 checks/verify_gpt.py         # 角向不等式、線段 Hardy 比較、中央孔洞的多項式證書
python3 checks/nested_check.py       # 巢狀節點域的一維問題（3c₀、4c₀）
python3 checks/starshaped_check.py   # 射線化約的一維不等式
python3 checks/fourier_check.py      # 較弱的 Fourier 形式
cd code                              # 需要 Node.js 18 以上
node k3-arc-certificate.mjs          # 三重窄花瓣條件（整數）
node k3-s-strip-certificate.mjs      # 一個中間花瓣的整數格點證書
node k3-s-outer-cap-certificate.mjs  # 定理 D(ii)(iii) 的有理數證書（約 6 分鐘）
node k3-s-constant-shell-certificate.mjs                        # 定理 D(vi) 近乎固定佔比（約 30 秒）
node k3-s-constant-shell-certificate.mjs --drop                 # 定理 D(vii) 首層接低尾段，中間四帶
node k3-s-constant-shell-certificate.mjs --drop-edges           # 同上，邊緣帶（較久）
node k3-s-constant-shell-certificate.mjs --drop-high            # 同上，最高半徑帶
node k3-s-constant-shell-certificate.mjs --junction-neighborhood # 兩層外殼最接近門檻處的有理證書
node k3-s-constant-shell-certificate.mjs --no-quasiconvexity    # 擬凸性反例
node k3-s-two-shell-cover.mjs 0 --robin                         # 定理 D(viii) 兩層覆蓋（浮點區間），帶 0–6
# 帶 1、2、3、6 不加參數；帶 4、5 加 --modal；七帶合計約 17 分鐘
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

- 論文中的證明是濃縮版，完整論證在 [notes/研究筆記.md](notes/研究筆記.md)（中文，2026-12-16 版）。局部穩定性論文所依據的步驟 (A1)–(A6)、(B1)–(B6)、(G1) 的審核紀錄在 [notes/Claude審核_面積差的顯式局部穩定性.md](notes/Claude審核_面積差的顯式局部穩定性.md)；駐點條件、直徑上界、凸出估計與 (G3) 的審核紀錄在 [notes/Claude審核_外部凸起與G3.md](notes/Claude審核_外部凸起與G3.md)；外凸門檻 0.01 的候選加強版 (G4) 與有限頻率判準的審核紀錄在 [notes/Claude審核_G4與路線A.md](notes/Claude審核_G4與路線A.md)（G4 尚未審核完畢，未收入論文）。
- 第 2.x 版的解析證明由兩個模型獨立檢查；兩層外殼覆蓋（k3-s-two-shell-cover.mjs）使用雙精度浮點加有向誤差餘量，其餘證書使用精確有理數；電腦輔助部分用精確有理數運算，浮點數只用來提出候選值。證書的正確性仍依賴程式本身。
- 定理 D 的化約、角向下界、雙模態恆等式與比較函數的導數公式已由 Claude 逐行核對（導數公式另用 sympy），全部證書已重跑且結果一致；證書程式內部尚未逐行審核。
- 定理 D 推廣到所有 K ≥ 3 的論證（角向常數比較與判準多項式的單調性）已由 Claude 核對。
- 各結論的支持方式見旋轉對稱論文表 1 與局部穩定性論文的驗證表。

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
- 人類助手 Ian Tian 負責提出問題、在模型之間傳遞與審閱成果、整理和發布。
- AI 產生的數學可能有錯，歡迎指正。

## 相關資料庫

- [lehmer-ramanujan-tau](https://github.com/chenyouzaimengzhong/lehmer-ramanujan-tau)：Ramanujan τ 函數的 Lehmer 猜想
- [erdos-64-four-cycles](https://github.com/chenyouzaimengzhong/erdos-64-four-cycles)：阿貝爾凱萊圖中的四圈
- [e-plus-pi-research](https://github.com/chenyouzaimengzhong/e-plus-pi-research)：e + π 的無理性
- [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes)：進位複形與鎖定複形
- [birkhoff-lewis-partial-results](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results)：Birkhoff–Lewis 猜想

## 引用與授權

引用請用 Zenodo DOI [10.5281/zenodo.25861079](https://doi.org/10.5281/zenodo.25861079)（永遠指向最新版；v4.2.1 本身是 [10.5281/zenodo.25861080](https://doi.org/10.5281/zenodo.25861080)），或 [CITATION.cff](CITATION.cff)。程式碼採 [Apache License 2.0](LICENSE)；論文、研究筆記與文件採 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hant)。
