# 矩陣介面與迭代法的來源

> 共用文獻改由 [USL 的參考書庫](https://github.com/usl-stat/USL/blob/2dcb7ece761af108f70633579fd7e9644e54b998/references/matrix-core/README.md) 維護。此頁保留移入前的查閱紀錄與既有連結。新增或更正文獻請更新 USL 的 `references/matrix-core/README.md`。原始檔只留在本機 `references/sources/`。

## 共用矩陣協定及稠密參考運算

以下均為 Codex 直接讀取原始規格。此處確認運算定義及適用條件，未主張浮點運算的嚴格誤差界。

| 鍵 | 來源 | 實際採用的定義 |
|---|---|---|
| `BLAS-GEMV` | [Netlib DGEMV](https://www.netlib.org/blas/dgemv.f) 的用途和 TRANS 參數 | 矩陣乘向量及轉置乘向量。基本介面使用第一個係數一、第二個係數零 |
| `BLAS-GEMM` | [Netlib DGEMM](https://www.netlib.org/blas/dgemm.f) 的用途 | 矩陣積的維度、相乘方向及初值 |
| `BLAS-SYRK` | [Netlib DSYRK](https://netlib.org/blas/dsyrk.f) 的用途及 UPLO、TRANS 定義 | 轉置方向的對稱交叉乘積 XᵀX。除數、累加策略和執行方式另由 Swift 介面指定 |
| `Exact-Dot` | Kulisch 與 Snyder，[The Exact Dot Product](https://grouper.ieee.org/groups/1788/email/pdfhsP_kVVcoq.pdf) 第 1 節及 Koenig（2018），[A Hardware Accelerator for Computing an Exact Dot Product](https://people.eecs.berkeley.edu/~krste/papers/koenig-ms.pdf#page=14) 第 3.1 節，Codex 於 2026-12-21 查閱 | 以足夠寬的定點儲存空間保存有限浮點乘積。binary64 的乘積累加使用 4,288 位元。Swift 實作另採正負分開累加、整數除法和一次就近取偶，並以有理數驗算 |
| `LAPACK-SPD` | [DPOTRF](https://www.netlib.org/lapack/double/dpotrf.f) 及 [DPOTRS](https://www.netlib.org/lapack/double/dpotrs.f) 的用途、輸入及 INFO | 實數對稱正定矩陣的下三角 Cholesky 分解及以該因子解聯立方程。成功分解只表示數值程序完成 |
| `Templates-CG` | Barrett 等人，[Templates for the Solution of Linear Systems](https://netlib.org/templates/templates.html)，第 2 章圖 2.5 | 共軛梯度法的搜尋方向、步幅和殘差遞迴，限對稱正定算子。共用核心提供不依賴儲存格式的實作 |
| `SOL-LSQR` | Paige 與 Saunders，[Stanford SOL 的 LSQR](https://web.stanford.edu/group/SOL/software/lsqr/) | 以正向和轉置乘法描述長方形最小平方問題，將解向量、殘差與常態方程殘差分開 |
| `Templates-CGNR` | Barrett 等人，[Templates for the Solution of Linear Systems](https://netlib.org/templates/templates.html)，第 2.3.3 節 | 對常態方程套用共軛梯度法，分母可用正向乘積的平方範數，無須顯式形成轉置乘積 |
