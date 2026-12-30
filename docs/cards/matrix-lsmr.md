---
id: 01a2c43d-1830-7f98-be62-8c70a1730e5c
key: matrix-lsmr
title: 可含阻尼的 LSMR 最小平方法
implementation:
  package: StatSwiftMatrixCore
  api: LSMR.solve
  source: Sources/StatSwiftMatrixCore/LSMR.swift
  test: Tests/StatSwiftMatrixCoreTests/LSMRTests.swift
  test_name: lsmrDamped
references:
- https://arxiv.org/abs/1006.0758
- https://web.stanford.edu/group/SOL/software/lsmr/
formula_cards: []
---

# 可含阻尼的 LSMR 最小平方法

## 問題和適用條件

給定有限實數線性算子 A 與真實的轉置運算，從零向量出發求解最小平方問題。可用於長方形、秩虧和稀疏系統。預設先以兩對可重現的向量檢查 ⟨Ax,y⟩ = ⟨x,Aᵀy⟩，不符時拋出 adjointMismatch。有限次檢查無法保證所有方向都成立，運算本身的捨入也可能使檢查失敗。對已驗證且昂貴的算子可指定 verifyAdjoint: false。

## 統計規則

目標函數為 ‖b − Ax‖₂² + λ²‖x‖₂²，阻尼 λ 為非負有限數，包含截距在內的所有座標都受相同懲罰。預設 λ = 0。在精確運算且收斂時，零起點給出最小範數解。

實作採 Fong 與 Saunders 的 Golub–Kahan 雙對角化與平面旋轉，不組成 AᵀA。令 r = b − Ax，回傳前以實際解重算 ‖r‖₂、增廣殘差及 ‖Aᵀr − λ²x‖₂。最後一項不超過 max(絕對容許差, 相對容許差 × ‖Aᵀb‖₂) 才回報收斂。尚未達標時分開回報迭代上限與子空間耗盡。這個判準和其他軟體的預設停止規則有別。

條件數用已探索子空間的三角因子對角線估計，未迭代或比值無法以有限數表示時回傳 nil。這項估計可能漏掉未探索方向，無法作為秩、全矩陣條件數或解誤差的保證。

## 使用範例

```swift
import StatSwiftMatrixCore
let a = try ClosureOperator(rows: 1, columns: 1, multiply: { $0 }, transposeMultiply: { $0 })
let fit = try LSMR.solve(a, rhs: [10], damping: 2)
print(fit.solution, fit.criterionNorm, fit.stop)
```

## 驗證依據

測試含已知最小範數解、零起點即達標、阻尼解析解、極端右端尺度和無效輸入。以 SciPy 的獨立 LSMR 實作產生中間值，避免只比較最終解而漏掉迭代差異。另以 NumPy 的 SVD 驗算兩列均為 (1,1) 的秩虧例。

```python
import numpy as np
from scipy.sparse.linalg import lsmr
A = np.array([[2.,1.,0.],[1.,3.,2.],[3.,0.,4.],[0.,-1.,1.]])
b = np.array([3.,-2.,1.,1.])
for k in [2,3]:
    result = lsmr(A,b,damp=.25,maxiter=k,atol=1e-12,btol=1e-12)
    print(result, np.linalg.norm(b - A @ result[0]))
u, s, vt = np.linalg.svd(np.ones((2,2)))
for damp in [0.,2.]:
    weights = np.where(s > 1e-14, s/(s**2 + damp**2), 0.)
    print(vt.T @ (weights * (u.T @ np.array([1.,3.]))))
```

[實作](../../Sources/StatSwiftMatrixCore/LSMR.swift) · [測試](../../Tests/StatSwiftMatrixCoreTests/LSMRTests.swift)
