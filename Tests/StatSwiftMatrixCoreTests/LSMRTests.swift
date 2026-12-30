import Foundation
import Testing
import StatSwiftMatrixCore

@Test("LSMR 的阻尼解、兩步中間解、殘差與條件估計對照獨立實作")
func lsmrDamped() throws {
    let a = try ClosureOperator(rows: 4, columns: 3, multiply: { v in
        [2*v[0]+v[1], v[0]+3*v[1]+2*v[2], 3*v[0]+4*v[2], v[2]-v[1]]
    }, transposeMultiply: { u in
        [2*u[0]+u[1]+3*u[2], u[0]+3*u[1]-u[3], 2*u[1]+4*u[2]+u[3]]
    })
    let b = [3.0, -2, 1, 1]
    let partial = try LSMR.solve(a, rhs: b, damping: 0.25, options: .init(maxIterations: 2))
    #expect(partial.stop == .iterationLimit)
    #expect(partial.iterations == 2)
    let reference = [0.869391575683085, -0.7186143458564843, -0.26789918879993446]
    for j in reference.indices { #expect(abs(partial.solution[j] - reference[j]) < 1e-12) }
    #expect(abs(partial.criterionNorm - 3.019978252139953) < 1e-11)
    #expect(abs((partial.conditionEstimate ?? 0) - 1.899190935934699) < 1e-12)
    let full = try LSMR.solve(a, rhs: b, damping: 0.25)
    #expect(full.converged)
    let expected = [1.5774407765532825, -0.6968781502007864, -0.8355978692340417]
    for j in expected.indices { #expect(abs(full.solution[j] - expected[j]) < 1e-12) }
    #expect(abs(full.residualNorm - 1.3328497421431764) < 1e-12)
    #expect(abs(full.augmentedResidualNorm - 1.4163332349973061) < 1e-12)
    #expect(full.criterionNorm < 1e-11)
}

@Test("秩虧寬矩陣的最小範數解、殘差非零及極端右端尺度")
func lsmrDeficient() throws {
    let a = try ClosureOperator(rows: 2, columns: 3, multiply: { [$0[0]+$0[1], 0] },
                                transposeMultiply: { [$0[0], $0[0], 0] })
    for s in [1.0, 1e-170, 1e180] {
        let r = try LSMR.solve(a, rhs: [2*s, 3*s])
        #expect(r.converged)
        #expect(abs(r.solution[0] / s - 1) < 1e-12)
        #expect(abs(r.solution[1] / s - 1) < 1e-12)
        #expect(r.solution[2] == 0)
        #expect(abs(r.residualNorm / s - 3) < 1e-12)
        #expect(r.criterionNorm / s < 1e-12)
    }
    let orthogonal = try LSMR.solve(a, rhs: [0, 1])
    #expect(orthogonal.converged && orthogonal.iterations == 0)
    #expect(orthogonal.conditionEstimate == nil)
    #expect(orthogonal.residualNorm == 1)
}

@Test("整步終止與阻尼定義，拒絕負值及非有限輸入")
func lsmrBoundary() throws {
    let a = try ClosureOperator(rows: 1, columns: 1, multiply: { $0 }, transposeMultiply: { $0 })
    let x = try LSMR.solve(a, rhs: [10], damping: 2)
    #expect(x.converged && x.iterations == 1)
    #expect(abs(x.solution[0] - 2) < 1e-13)
    let origin = try LSMR.solve(a, rhs: [0])
    #expect(origin.solution == [0] && origin.iterations == 0)
    #expect(throws: MatrixError.invalidOptions) { try LSMR.solve(a, rhs: [1], damping: -1) }
    #expect(throws: MatrixError.invalidOptions) { try LSMR.solve(a, rhs: [1], options: .init(maxIterations: 0)) }
    #expect(throws: MatrixError.nonFinite) { try LSMR.solve(a, rhs: [.nan]) }
    #expect(throws: MatrixError.dimensionMismatch(expected: 1, actual: 0)) { try LSMR.solve(a, rhs: []) }
}

@Test("秩一方陣的正則化與最小範數解，拒絕轉置不符")
func lsmrOnes() throws {
    let action: @Sendable ([Double]) -> [Double] = { [$0[0]+$0[1], $0[0]+$0[1]] }
    let a = try ClosureOperator(rows: 2, columns: 2, multiply: action, transposeMultiply: action)
    for (damping, expected) in [(0.0, 1.0), (2.0, 0.5)] {
        let r = try LSMR.solve(a, rhs: [1, 3], damping: damping)
        #expect(r.converged && r.criterionNorm < 1e-12)
        for x in r.solution { #expect(abs(x - expected) < 1e-12) }
        if damping == 0 { #expect(abs(r.residualNorm - sqrt(2.0)) < 1e-12) }
    }
    let inconsistent = try ClosureOperator(rows: 2, columns: 2, multiply: action, transposeMultiply: { $0 })
    #expect(throws: LSMRError.adjointMismatch) { try LSMR.solve(inconsistent, rhs: [1,3]) }
}
