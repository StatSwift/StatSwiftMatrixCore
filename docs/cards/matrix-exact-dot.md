---
id: 01a29570-364a-7235-98cb-777d3bc22918
key: matrix-exact-dot
title: 有限雙精度向量的定點內積
implementation:
  package: StatSwiftMatrixCore
  api: MatrixArithmetic.exactDot
  source: Sources/StatSwiftMatrixCore/ExactDot.swift
  test: Tests/StatSwiftMatrixCoreTests/ExactDotTests.swift
  test_name: nearestEven
references:
- https://grouper.ieee.org/groups/1788/email/pdfhsP_kVVcoq.pdf
- https://people.eecs.berkeley.edu/~krste/papers/koenig-ms.pdf#page=14
formula_cards: []
---

# 有限雙精度向量的定點內積

## 問題和適用條件

要驗算交叉乘積、嚴重抵銷或無法安全地先加總再除以樣本數時，需保留所有輸入位元。

## 統計規則

每個有限 Double 均能表示為整數乘以 2⁻¹⁰⁷⁴。以 2⁻²¹⁴⁸ 為乘積單位，分開儲存正負總和，相減後以除數的整數尾數相除。由商、餘數與捨去的位元決定最接近的 Double，剛好居中時取偶數尾位。

輸入必須有限，兩向量長度相同，除數為有限正數。最後的結果超出 Double 範圍時會回報錯誤。已四捨五入的輸入及使用此值的後續演算仍有各自的誤差。

## 使用範例

```swift
import StatSwiftMatrixCore
let tiny=Double.leastNonzeroMagnitude
let x=try MatrixArithmetic.exactDot([1,0x1p-53,tiny],[1,1,tiny])
print(x == 1.0.nextUp)
```

## 驗證依據

以[有理數比對](../../Validation/exact_dot.py)驗算 21,591 筆結果及溢位狀態。另以不同次序、尾位平手和累加後才相消的特例測試。

[實作](../../Sources/StatSwiftMatrixCore/ExactDot.swift) · [測試](../../Tests/StatSwiftMatrixCoreTests/ExactDotTests.swift)
