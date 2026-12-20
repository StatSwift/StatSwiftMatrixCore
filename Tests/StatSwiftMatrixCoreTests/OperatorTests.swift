import Foundation
import StatSwiftMatrixCore
import Testing

private struct Diagonal: MatrixProtocol {
    let diagonal: [Double]
    var rowCount: Int { diagonal.count }
    var columnCount: Int { diagonal.count }
    func element(row: Int, column: Int) throws -> Double {
        try checkIndex(row:row,column:column)
        return row == column ? diagonal[row] : 0
    }
    func multiply(_ vector: [Double]) throws -> [Double] {
        try MatrixArithmetic.check(vector,length: columnCount)
        return zip(vector,diagonal).map(*)
    }
    func transposeMultiply(_ vector: [Double]) throws -> [Double] { try multiply(vector) }
}

@Test("只需正向及轉置乘法的算子，不要求特定儲存")
func operatorContract() throws {
    let a = Diagonal(diagonal:[1,2,-3])
    #expect(try a.element(row: 1, column: 1) == 2)
    #expect(try a.element(row: 1,column: 2) == 0)
    #expect(throws: MatrixError.indexOutOfBounds(row: -1,column: 2)) {
        try a.element(row: -1,column: 2)
    }
    let x = [1.0,2.0,3.0]
    let transposed = a.transposedOperator
    #expect(try transposed.multiply(x) == [1.0,4.0,-9.0])
    let gram = try transposed.composed(with:a)
    #expect(try gram.multiply(x) == [1.0,8.0,27.0])
    #expect(try gram.transposeMultiply(x) == [1.0,8.0,27.0])
    #expect(throws: MatrixError.self) { try a.multiply([1]) }
    #expect(throws: MatrixError.self) { try transposed.composed(with: Diagonal(diagonal: [1])) }
}

@Test("線性映射可以用閉包表示，矩陣元素有固定的索引與維度檢查")
func matrixFree() throws {
    let op = try ClosureOperator(rows: 2,columns: 3,multiply: { x in [x[0]+x[2],x[1]] },
                                 transposeMultiply: { x in [x[0],x[1],x[0]] })
    #expect(try op.multiply([1,2,3]) == [4,2])
    #expect(try op.transposedOperator.multiply([2,4]) == [2,4,2])
    #expect(throws: MatrixError.nonFinite) { try op.transposeMultiply([1,.nan]) }
    let bad = try ClosureOperator(rows: 2,columns: 2,multiply:{ _ in [1] },transposeMultiply:{ $0 })
    #expect(throws: MatrixError.self) { try bad.multiply([2,3]) }
    let entry = MatrixEntry(row: 0,column: 1,value: 1.5)
    #expect(entry.value == 1.5 && entry.row == 0 && entry.column == 1)
}

@Test("極端尺度範數、補償內積與維度溢位")
func stableArithmetic() throws {
    let value = try MatrixArithmetic.dot([1e16,1,-1e16],[1,1,1])
    #expect(value == 1)
    for scale in [1e-200,1e200] {
        let norm = try MatrixArithmetic.norm([3 * scale,4 * scale])
        #expect(abs(norm / scale - 5) < 2e-15)
    }
    #expect(throws: MatrixError.sizeOverflow) { try MatrixArithmetic.denseCount(rows: Int.max,columns: 2) }
    #expect(throws: MatrixError.invalidShape) { try MatrixArithmetic.denseCount(rows: -1,columns: 0) }
    #expect(try MatrixArithmetic.denseCount(rows: 3,columns: 0) == 0)
}
