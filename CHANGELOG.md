# 版本紀錄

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
