import Foundation
import Testing
import StatSwiftMatrixCore

@Test("補償加總器保留大數相消後的小項和乘積低位")
func accumulation() {
    var a = MatrixAccumulator()
    a.add(1e16)
    a.add(1)
    a.add(-1e16)
    #expect(a.value == 1)
    var b = MatrixAccumulator()
    let p = 1 + 0x1p-28
    b.addProduct(p,1 - 0x1p-28)
    b.add(-1)
    #expect(b.value == -0x1p-56)
}

@Test("共軛梯度法求解正定系統，極端右端尺度不影響已知解")
func solvedSPD() throws {
    let action: @Sendable ([Double]) -> [Double] = { [4 * $0[0] + $0[1], $0[0] + 3*$0[1]] }
    let a = try ClosureOperator(rows: 2,columns: 2,multiply: action,transposeMultiply: action)
    for s in [1.0,1e-170,1e180] {
        let r = try ConjugateGradient.solve(a,rhs: [s,2*s])
        #expect(r.converged)
        #expect(abs(r.solution[0]/s - 1.0/11) < 1e-12)
        #expect(abs(r.solution[1]/s - 7.0/11) < 1e-12)
        #expect(r.residualNorm/s < 1e-13)
    }
    let zero = try ConjugateGradient.solve(a,rhs:[0,0])
    #expect(zero.iterations == 0 && zero.converged)
    let stopped = try ConjugateGradient.solve(a,rhs:[1,2], options:.init(maxIterations:1))
    #expect(!stopped.converged && stopped.iterations == 1)
    let negative = try ClosureOperator(rows:1,columns:1,multiply:{ [-$0[0]] },transposeMultiply:{ [-$0[0]] })
    #expect(throws: MatrixError.notPositiveDefinite) { try ConjugateGradient.solve(negative,rhs:[1]) }
}

@Test("CGLS 以正向及轉置乘法解最小平方，不要求觀測殘差為零")
func solveLeastSquares() throws {
    let a = try ClosureOperator(rows:3,columns:2,multiply: { [$0[0],$0[0]+$0[1],$0[0]+2*$0[1]] },
                                transposeMultiply: { [$0[0]+$0[1]+$0[2],$0[1]+2*$0[2]] })
    let r = try ConjugateGradient.leastSquares(a,rhs: [1,2,4])
    #expect(r.converged)
    #expect(abs(r.solution[0] - 5.0/6) < 1e-12)
    #expect(abs(r.solution[1] - 1.5) < 1e-12)
    #expect(abs(r.residualNorm - sqrt(1.0/6)) < 1e-12)
    #expect(r.criterionNorm < 1e-11)
    #expect(throws: MatrixError.notSquare) { try ConjugateGradient.solve(a,rhs:[1,2,4]) }
    #expect(throws: MatrixError.self) { try ConjugateGradient.leastSquares(a,rhs:[1]) }
    #expect(throws: MatrixError.self) {
        try ConjugateGradient.leastSquares(a,rhs:[1,2,3],options:.init(relativeTolerance: -1))
    }
}
