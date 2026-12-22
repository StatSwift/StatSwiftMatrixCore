---
id: 01a29574-e57a-73ae-a454-1bc3c92bfcba
key: matrix-gram
title: 對稱交叉乘積與正除數
previous_ids:
- 01a29574-e57a-73af-877f-ae03f169a475
implementation:
  package: StatSwiftMatrixCore
  api: GramComputable.gram / GramComputable.gramParallel
  source: Sources/StatSwiftMatrixCore/GramComputable.swift
  test: Tests/StatSwiftMatrixCoreTests/GramReductionTests.swift
  test_name: gramMagnitudeRange
other_implementations:
- package: StatSwiftMatrix
  api: DenseMatrix.gram / DenseMatrix.gramParallel
  source: Sources/StatSwiftMatrix/Gram.swift
  test: Tests/StatSwiftMatrixTests/GramTests.swift
  test_name: gramProducts
- package: StatSwiftSparseMatrix
  api: SparseMatrix.gram / SparseMatrix.gramParallel
  source: Sources/StatSwiftSparseMatrix/Gram.swift
  test: Tests/StatSwiftSparseMatrixTests/GramTests.swift
  test_name: extremeShape
- package: StatSwiftMatrixGPU
  api: MatrixGPU.gram
  source: Sources/StatSwiftMatrixGPU/MatrixGPU.swift
  test: Tests/StatSwiftMatrixGPUTests/MatrixGPUTests.swift
  test_name: rectangularProducts
references:
- https://netlib.org/blas/dsyrk.f
- https://people.eecs.berkeley.edu/~aydin/spgemm_parco2019.pdf#page=2
formula_cards: []
---

# 對稱交叉乘積與正除數

## 問題和適用條件

輸入有 N 列、p 欄的有限雙精度矩陣 X，以及正且有限的除數 d。目標是取得 p × p 的 $X^\mathsf T X / d$。d 預設為 1。若 X 已中心化，d = N−1 可用於一般樣本共變異數。若每列是獨立觀測的影響量，取 d = N 可以估計漸近共變異數。此運算本身不會自動中心化或調整權重。

## 統計規則

每個欄對依原始列序累加，最後將一側三角鏡射至另一側。循序與平行兩個入口使用相同的列序。預設 `.compensated` 追蹤乘積與加總餘數，當欄位量級可能造成溢位或遺失餘數時，該欄對改採[定點內積](matrix-exact-dot.md)。`.exact` 對每個欄對都使用定點內積，連同正除數一起在最後捨入。兩種策略均以實際傳入的矩陣值計算。

## 實作與驗算

選用的 [MatrixGPU.gram](https://github.com/StatSwift/StatSwiftMatrixGPU/blob/main/Sources/StatSwiftMatrixGPU/MatrixGPU.swift) 支援除數為一的情況，採用不同的執行與驗算方式。在取得降低精度的明確許可後，將輸入展成稠密的 Float32 矩陣，使用 MPSGraph 計算 XᵀX。用原始 Double 輸入與定點內積逐一驗算回傳分量。要求零誤差時僅接受精確相等。見[實機測試](https://github.com/StatSwift/StatSwiftMatrixGPU/blob/main/Tests/StatSwiftMatrixGPUTests/MatrixGPUTests.swift)。

| 入口 | 資料結構及限制 | 驗證依據 |
| --- | --- | --- |
| [GramComputable](../../Sources/StatSwiftMatrixCore/GramComputable.swift) | 共用操作與精度選項。回傳型別與輸入相同 | [量級篩選](../../Tests/StatSwiftMatrixCoreTests/GramReductionTests.swift) |
| [DenseMatrix](https://github.com/StatSwift/StatSwiftMatrix/blob/main/Sources/StatSwiftMatrix/Gram.swift) | 對非對角區塊使用四欄 SIMD。結果需要 p² 個 Double | [循序、平行、純量及一般矩陣積逐位元比對](https://github.com/StatSwift/StatSwiftMatrix/blob/main/Tests/StatSwiftMatrixTests/GramTests.swift) |
| [SparseMatrix](https://github.com/StatSwift/StatSwiftSparseMatrix/blob/main/Sources/StatSwiftSparseMatrix/Gram.swift) | 依非空欄編號和共同非零列累加。矩陣可能在相乘後變得稠密。重複座標已在建構時合併 | [極大邏輯尺寸與稀疏交集測試](https://github.com/StatSwift/StatSwiftSparseMatrix/blob/main/Tests/StatSwiftSparseMatrixTests/GramTests.swift) |

```swift
import StatSwiftMatrixCore

func secondMoment<X:GramComputable>(_ x:X) throws -> X {
    try x.gram(dividingBy:Double(x.rowCount),reduction:.compensated)
}
```

[跨套件範例](https://github.com/StatSwift/StatSwift/blob/main/Examples/MatrixOperators/Sources/MatrixOperators/main.swift)用同一份資料比較兩種儲存方式。如果最後的商溢位會回報錯誤。一般補償加總不提供任意資料的嚴格誤差上界。
