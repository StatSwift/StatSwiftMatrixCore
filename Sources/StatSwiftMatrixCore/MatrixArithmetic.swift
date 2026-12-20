import Foundation

public enum MatrixArithmetic {
    /// 只給要展開成一維緩衝區的稠密運算使用。稀疏矩陣可有大於此上限的邏輯尺寸。
    public static func denseCount(rows: Int, columns: Int) throws -> Int {
        guard rows >= 0, columns >= 0 else { throw MatrixError.invalidShape }
        let count = rows.multipliedReportingOverflow(by: columns)
        guard !count.overflow, count.partialValue <= Int.max / MemoryLayout<Double>.stride else {
            throw MatrixError.sizeOverflow
        }
        return count.partialValue
    }

    public static func check(_ vector: [Double], length: Int) throws {
        guard vector.count == length else { throw MatrixError.dimensionMismatch(expected: length, actual: vector.count) }
        guard vector.allSatisfy(\.isFinite) else { throw MatrixError.nonFinite }
    }

    /// 以 hypot 避免先平方時產生上溢或下溢。
    public static func norm(_ x: [Double]) throws -> Double {
        let z = x.reduce(0.0) { hypot($0,$1) }
        guard z.isFinite else { throw MatrixError.nonFinite }
        return z
    }

    /// 乘積餘數以融合乘加保留，加總另補償低位。這個數值不提供嚴格的誤差上界。
    public static func dot(_ x: [Double], _ y: [Double]) throws -> Double {
        guard x.count == y.count else { throw MatrixError.dimensionMismatch(expected: x.count, actual: y.count) }
        var accumulator = MatrixAccumulator()
        for i in x.indices { accumulator.addProduct(x[i],y[i]) }
        let result = accumulator.value
        guard result.isFinite else { throw MatrixError.nonFinite }
        return result
    }
}

/// 補償加總。乘積或部分和溢位時，value 可能不是有限數值，請在取結果時檢查。
public struct MatrixAccumulator: Sendable {
    @usableFromInline internal var high = 0.0
    @usableFromInline internal var low = 0.0
    @inlinable public init() {}
    @inlinable public var value: Double { high + low }
    @inlinable public mutating func add(_ term: Double) {
        let next = high + term
        low += abs(high) >= abs(term) ? (high-next)+term : (term-next)+high
        high = next
    }
    @inlinable public mutating func addProduct(_ x: Double, _ y: Double) {
        let term = x * y
        low += (-term).addingProduct(x,y)
        add(term)
    }
}
