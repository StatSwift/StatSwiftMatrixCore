# StatSwiftMatrixCore

共用矩陣的數學介面、向量運算與迭代求解。此套件不依賴 [StatSwiftMatrix](https://github.com/StatSwift/StatSwiftMatrix) 或 [StatSwiftSparseMatrix](https://github.com/StatSwift/StatSwiftSparseMatrix)。兩種實作都可以傳給相同的求解器。

- `LinearOperator` 以 `rowCount`、`columnCount`、`multiply`、`transposeMultiply` 表示正向及轉置乘法。`transposedOperator` 與 `composed(with:)` 使用原本的運算，不複製整張矩陣。
- `MatrixProtocol` 另外提供 `element(row:column:)`。列、欄索引從零起算。`MatrixEntry` 表示一個座標及其值，矩陣建構器負責檢查範圍與重複值。
- `ClosureOperator` 可由兩個閉包建立，使用者須確定它們是一對線性映射與轉置。每次呼叫都檢查維度和有限性。
- `MatrixArithmetic` 提供長度檢查、補償內積及歐氏範數。需要逐項加總時可使用 `MatrixAccumulator`，在取值時檢查是否有限。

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

Swift 6.0 以上，macOS 14 以上。執行 `swift test` 或 `swift test -c release`。請參閱[演算法依據](references/README.md)和[迭代法測試](Tests/StatSwiftMatrixCoreTests/IterativeSolverTests.swift)。
