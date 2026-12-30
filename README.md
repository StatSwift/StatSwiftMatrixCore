# StatSwiftMatrixCore

共用矩陣的數學介面、向量運算與迭代求解。此套件不依賴 [StatSwiftMatrix](https://github.com/StatSwift/StatSwiftMatrix) 或 [StatSwiftSparseMatrix](https://github.com/StatSwift/StatSwiftSparseMatrix)。兩種實作都可以傳給相同的求解器。

- `LinearOperator` 以 `rowCount`、`columnCount`、`multiply`、`transposeMultiply` 表示正向及轉置乘法。`transposedOperator` 與 `composed(with:)` 使用原本的運算，不複製整張矩陣。
- `MatrixProtocol` 另外提供 `element(row:column:)`。列、欄索引從零起算。`MatrixEntry` 表示一個座標及其值，矩陣建構器負責檢查範圍與重複值。
- `ClosureOperator` 可由兩個閉包建立，使用者須確定它們是一對線性映射與轉置。每次呼叫都檢查維度和有限性。
- `MatrixArithmetic` 提供長度檢查、補償內積及歐氏範數。需要逐項加總時可使用 `MatrixAccumulator`，在取值時檢查是否有限。
- [`GramComputable`](docs/cards/matrix-gram.md) 讓稠密與稀疏矩陣共用 `gram(dividingBy:reduction:)` 和 `gramParallel(dividingBy:reduction:parallelism:)`。運算是 XᵀX/d，不自動中心化。`.compensated` 對極端尺度欄對改用定點內積，`.exact` 對所有欄對使用定點內積。兩種儲存方式不需互相依賴。

## 極端量級和捨入

[StatSwiftMatrixGPU](https://github.com/StatSwift/StatSwiftMatrixGPU) 可以直接讀取遵循 `MatrixProtocol` 的矩陣，在 GPU 上計算矩陣積、轉置和交叉乘積。該套件由使用者另行選用，核心維持原本的相依關係。矩陣入口以原始雙精度資料對每個結果做定點殘差驗算。

[`MatrixArithmetic.exactDot`](docs/cards/matrix-exact-dot.md) 和 `ExactDotAccumulator` 對有限 Double 的乘積用定點整數累加。可先除以正數再做一次就近取偶。這適合驗算或處理中間乘積超出浮點範圍的情況。一般補償內積的記憶體及運算需求較低。

```swift
import StatSwiftMatrixCore

let large = Double.greatestFiniteMagnitude
let a = try MatrixArithmetic.exactDot([large,1,-large],[large,3,large])
let b = try MatrixArithmetic.exactDot([large],[large],dividingBy:large)
print(a,b==large)
```

上例的 a 為 3。正、負部分各用 67 個 64 位元整數儲存，最小單位為 2⁻²¹⁴⁸。單項乘積最多 4,196 位元，64 位元系統允許的 `Int.max` 個項目至多再用 63 位。精確抵銷為正零。非零負值捨入為零時保留負號。結果捨入後不再有限則拋出 `MatrixError.nonFinite`。這個規則以實際傳入的雙精度數值為準，不包含原始量測或先前計算的誤差。

執行 `python3 Validation/exact_dot.py` 可用精確有理數重算 21,591 組內積與除法。本次有效結果的位元和 3,307 組溢位判定均一致。案例包含 6,000 組隨機樣本、3,000 組相消、12,276 組中點附近、312 組次正規數與 3 組長進位。這些是[測試證據](Tests/StatSwiftMatrixCoreTests/ExactDotTests.swift)，尚無完整實作的形式化證明。

## 同一個求解器，任意儲存方式

```swift
import StatSwiftMatrixCore

let product: @Sendable ([Double]) -> [Double] = { v in
    [4 * v[0] + v[1], v[0] + 3 * v[1]]
}
let a = try ClosureOperator(rows: 2, columns: 2, multiply: product, transposeMultiply: product)
let r = try ConjugateGradient.solve(a, rhs: [1, 2])
print(r.solution, r.residualNorm, r.stop)
```

- `solve` 需要對稱正定算子。上例的解為 [1/11, 7/11]。非正曲率會回報錯誤，通過有限次迭代無法證明算子正定。
- `leastSquares` 使用 CGLS，停止條件是常態方程殘差的範數。資料殘差可非零。病態問題應另檢查條件數，必要時採其他分解。兩者都在回傳前重新計算殘差，未達容許誤差時標示 `iterationLimit`，數值殘差不構成嚴格的解誤差界。

Swift 6.0 以上，macOS 14 以上。執行 `swift test` 或 `swift test -c release`。請參閱[演算法依據](https://github.com/usl-stat/USL/blob/2dcb7ece761af108f70633579fd7e9644e54b998/references/matrix-core/README.md)和[迭代法測試](Tests/StatSwiftMatrixCoreTests/IterativeSolverTests.swift)。

## 阻尼最小平方

[LSMR](docs/cards/matrix-lsmr.md) 只需算子及其轉置，支援矩形、秩虧與阻尼問題。輸出分開記錄資料殘差與一階條件，並附迭代過程的條件數估計。見[可重現測試](Tests/StatSwiftMatrixCoreTests/LSMRTests.swift)。
