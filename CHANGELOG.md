# 版本紀錄

## v4.2.1（2027-01-01）

- 只更新引用資料：CITATION.cff 改用儲存庫總標題並加上摘要，旋轉對稱論文列入參考資料，供 Zenodo 封存與產生 DOI。論文、程式與筆記沒有變動。

## v4.2（2026-12-16）

- 局部穩定性論文更新為第 2.1 版：新增定理 F（外包圓 B_R(c) 中靠近圓心的缺口：R²λ₃ ≥ J(1 + 1.18H_c)）與命題 9.1（任意位置缺口的矩陣版本）；新增第 10 節：函數與梯度的聯合判準（命題 10.1），以及定理 G（面積 π 的集合含於半軸 a ≥ 1.06、ab ≤ 1.0049 的橢圓，或三族二至六階 Fourier 包絡時 λ₃ > J）；新增第 11 節：純角向模態的邊界殘差引理與容許多餘面積 Cₙε² + O(ε³)（C₃ ≈ 1.1513），以及有限矩陣在純模態方向失效的注記。定理 C 的門檻 0.01 加強版 (G4) 仍在審核中，未收入。
- 新增程式：`code/route-a-capped-spectrum.mjs`、`code/route-a-ellipse.mjs`、`code/route-a-fourier.mjs`、`code/route-a-pure.mjs`、`code/route-a-pure-cap.mjs`，資料 `code/route-a-pure-input.json`、`code/route-a-pure.csv`。
- 研究筆記更新為 2026-12-16 版；新增 Claude 對 (G4) 與有限頻率判準的審核紀錄（`notes/Claude審核_G4與路線A.md`）。
- GitHub Actions 加入第 4.2 版的檢查。

## v4.1（2026-12-13）

- 局部穩定性論文更新為第 2.0 版：新增第 5 節（極小者的最優性條件、應力張量、截面平衡、沒有空帶）與定理 D（全域極小者的本質直徑 ≤ 5.293√面積）；新增第 6 節與定理 E（凸出部分的長度面積估計與七組門檻）；定理 C 改為不需直徑假設的加強版（B₀.₉₄ 缺口 > 8·10⁻⁶ 或 B₁.₀₀₂ 外 > 0.0018），原版本保留為帶直徑的版本。
- 新增程式：`code/stationary-outer-tail.mjs`；`code/asymmetric-thick-shell-certificate.mjs` 增加平均斜率輸出。
- 研究筆記更新；新增 Claude 對駐點條件、直徑上界、凸出估計與 (G3) 的審核紀錄（`notes/Claude審核_外部凸起與G3.md`）。
- GitHub Actions 加入第 4.1 版的檢查。

## v4.0（2026-12-13）

- 論文〈旋轉對稱與第三個 Dirichlet 特徵值〉更新為第 4.0 版：定理 D 推廣為「對任何整數 K ≥ 3，在旋轉 2π/K 下不變的有界開集都滿足 |Ω|λ₃ ≥ Λ，連通時 |Ω|λ₂ ≥ Λ」。新增第 8.6 節：角向常數 K² − 4 與 c_K(n) ≥ c_3(n)（轉折點 n = 3/4），判準多項式隨角向常數遞增，所以 K = 3 的證書涵蓋所有 K；不連通情形的軌道長度只能是 1 或 K。定理 A、B 成為特例（保留其解析證明）；改寫摘要、表 1 與「尚未解決」一節。
- 新增論文〈第三個 Dirichlet 特徵值：不需對稱性的圓盤顯式局部穩定性〉第 1.0 版（`paper/local-stability-*.{tex,pdf}`）：Fraenkel 不對稱度 α ≤ 1.5·10⁻⁵ ⇒ λ₃ ≥ J + 10⁻⁷α²；厚外殼的八列顯式判準；直徑小於 10 的非圓盤極小者的二分定理；逐圓不等式的障礙與雙瓣判準。
- 新增程式：`code/kfold-universal-two-mode.mjs`、`code/asymmetric-area-green.mjs`、`code/asymmetric-area-check.mjs`、`code/asymmetric-thick-shell-certificate.mjs`、`code/asymmetric-trace-certificate.mjs`、`code/asymmetric-phase-pair.mjs`。
- 研究筆記更新為 2026-12-13 版；新增 Claude 對面積差局部穩定性 (A1)–(A6)、(B1)–(B6)、(G1) 的審核紀錄（`notes/Claude審核_面積差的顯式局部穩定性.md`）。
- GitHub Actions 加入第 4.0 版的檢查。

## v3.0（2026-12-12）

- 論文更新為第 3.0 版：定理 D 改為「所有三重對稱的有界開集都滿足 |Ω|λ₃ ≥ Λ，連通時 |Ω|λ₂ ≥ Λ」（電腦輔助證明）。新增第 8.2–8.5 節：面積半徑、帶平均的角向下界、雙模態配方、比較函數與證書、星形情形的第二個證明，以及定理 D 的證明。第 2.1 版的八種情形改列為命題 8.5，並改寫「尚未解決」一節。
- 新增程式：`code/k3-s-universal-two-mode.mjs`、`code/k3-s-universal-algebra-check.mjs`、`code/k3-s-area-barrier.mjs`、`code/k3-s-return-barrier.mjs`、`code/k3-s-return-example.mjs`、`code/k3-s-two-mode-return.mjs`、`code/k3-s-two-mode-certificate.mjs`。
- 研究筆記更新為 2026-12-12 版。
- GitHub Actions 加入定理 D 的證書（兩種細分）、代數展開比對與星形比較函數證書。

## v2.1（2026-12-11）

- 論文〈旋轉對稱與第三個 Dirichlet 特徵值〉更新為第 2.1 版：新增第 8.6–8.8 節（外殼判準的精確形式、與單層外殼的等面積比較、固定佔比分層與接合判準、兩層外殼、擬凸性反例、一階變分），定理 D 增加情形 (vi)–(viii)，改寫「尚未解決」一節並列出可能的新工具；刪除「w + w′ 變負是障礙」的過時說法。
- 新增程式：`code/k3-s-constant-shell-certificate.mjs`、`code/k3-s-two-shell-cover.mjs`、`code/k3-s-shell-junction.mjs`、`code/k3-s-two-shell-scan.mjs`、`code/k3-s-trace-scan.mjs`、`code/k3-s-control-dp.mjs`。
- 研究筆記更新為 2026-12-11 版。
- GitHub Actions 加入近乎固定佔比、首層接低尾段（中間四帶）、兩層鄰域與擬凸性反例的有理數證書。

## v2.0（2026-12-05）

- 新增論文〈旋轉對稱與第三個 Dirichlet 特徵值：對稱平面區域的精確圓盤比較〉中英文版（`paper/rotational-symmetry-*.{tex,pdf}`）。
- 新增三重對稱的證書程式：`code/k3-s-outer-cap-certificate.mjs`、`code/k3-s-strip-certificate.mjs`、`code/k3-arc-certificate.mjs`。
- 新增獨立檢驗：`checks/check_k4.py`、`checks/verify_gpt.py`、`checks/nested_check.py`、`checks/starshaped_check.py`、`checks/fourier_check.py`、`checks/kfold_fd.py`。
- 研究筆記更新為 2026-12-05 版。
- GitHub Actions 加入第 2.0 版的檢查。

## v1.0（2026-12-04）

- 首次公開：中英文論文、GPT 龍娘的研究筆記（2026-12-04 版）、格網證書程式、獨立數值檢驗與 GitHub Actions 自動檢查。
