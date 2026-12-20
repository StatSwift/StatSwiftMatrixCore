import Foundation

/// BLAS-GEMV 的兩個方向。以有限實數向量表示座標，沒有指定儲存方式。
public protocol LinearOperator: Sendable {
    var rowCount: Int { get }
    var columnCount: Int { get }
    func multiply(_ vector: [Double]) throws -> [Double]
    func transposeMultiply(_ vector: [Double]) throws -> [Double]
}

/// 只在方法需要讀取元素時才要求此協定。索引由零起算。
public protocol MatrixProtocol: LinearOperator {
    func element(row: Int, column: Int) throws -> Double
}

public struct MatrixEntry: Equatable, Sendable {
    public let row: Int
    public let column: Int
    public let value: Double

    public init(row: Int, column: Int, value: Double) {
        self.row = row
        self.column = column
        self.value = value
    }
}

public enum MatrixError: Error, Equatable, Sendable, CustomStringConvertible {
    case invalidShape
    case sizeOverflow
    case nonFinite
    case dimensionMismatch(expected: Int, actual: Int)
    case indexOutOfBounds(row: Int, column: Int)
    case notSquare
    case notSymmetric
    case notPositiveDefinite
    case breakdown
    case invalidOptions

    public var description: String {
        switch self {
        case .invalidShape: "矩陣維度無效。"
        case .sizeOverflow: "矩陣所需的儲存長度超出整數範圍。"
        case .nonFinite: "輸入或運算結果包含非有限值。"
        case .dimensionMismatch(let expected,let actual): "維度不合，預期 \(expected)，實得 \(actual)。"
        case .indexOutOfBounds(let r,let c): "矩陣索引 (\(r), \(c)) 超出範圍。"
        case .notSquare: "此運算需要方陣。"
        case .notSymmetric: "此運算需要對稱矩陣。"
        case .notPositiveDefinite: "找不到可用的正主元或正曲率。"
        case .breakdown: "矩陣迭代無法繼續進行。"
        case .invalidOptions: "求解設定無效。"
        }
    }
}

extension MatrixProtocol {
    public func checkIndex(row: Int, column: Int) throws {
        guard row >= 0, row < rowCount, column >= 0, column < columnCount else {
            throw MatrixError.indexOutOfBounds(row: row,column: column)
        }
    }
}

public struct TransposedOperator<Base: LinearOperator>: LinearOperator {
    public let base: Base
    public var rowCount: Int { base.columnCount }
    public var columnCount: Int { base.rowCount }
    public func multiply(_ vector: [Double]) throws -> [Double] { try base.transposeMultiply(vector) }
    public func transposeMultiply(_ vector: [Double]) throws -> [Double] { try base.multiply(vector) }
}

extension TransposedOperator: MatrixProtocol where Base: MatrixProtocol {
    public func element(row: Int,column: Int) throws -> Double { try base.element(row: column,column: row) }
}

public struct ComposedOperator<Left: LinearOperator, Right: LinearOperator>: LinearOperator {
    public let left: Left
    public let right: Right
    public var rowCount: Int { left.rowCount }
    public var columnCount: Int { right.columnCount }

    public func multiply(_ vector: [Double]) throws -> [Double] {
        try left.multiply(right.multiply(vector))
    }

    public func transposeMultiply(_ vector: [Double]) throws -> [Double] {
        try right.transposeMultiply(left.transposeMultiply(vector))
    }
}

extension LinearOperator {
    public var transposedOperator: TransposedOperator<Self> { .init(base: self) }

    /// C = A B。只在套用向量時依序計算，無須先形成矩陣積。
    public func composed<R: LinearOperator>(with other: R) throws -> ComposedOperator<Self,R> {
        guard rowCount >= 0, columnCount >= 0, other.rowCount >= 0, other.columnCount >= 0 else {
            throw MatrixError.invalidShape
        }
        guard columnCount == other.rowCount else {
            throw MatrixError.dimensionMismatch(expected:columnCount,actual:other.rowCount)
        }
        return .init(left: self,right: other)
    }
}

public struct ClosureOperator: LinearOperator {
    public let rowCount: Int
    public let columnCount: Int
    private let action: @Sendable ([Double]) throws -> [Double]
    private let adjoint: @Sendable ([Double]) throws -> [Double]

    /// 兩個閉包須代表同一個線性映射的正向與轉置運算。
    public init(rows: Int, columns: Int, multiply: @escaping @Sendable ([Double]) throws -> [Double],
                transposeMultiply: @escaping @Sendable ([Double]) throws -> [Double]) throws {
        guard rows >= 0, columns >= 0 else { throw MatrixError.invalidShape }
        rowCount = rows
        columnCount = columns
        action = multiply
        adjoint = transposeMultiply
    }

    public func multiply(_ vector: [Double]) throws -> [Double] {
        try MatrixArithmetic.check(vector,length: columnCount)
        let result = try action(vector)
        try MatrixArithmetic.check(result,length: rowCount)
        return result
    }

    public func transposeMultiply(_ vector: [Double]) throws -> [Double] {
        try MatrixArithmetic.check(vector,length: rowCount)
        let result = try adjoint(vector)
        try MatrixArithmetic.check(result,length: columnCount)
        return result
    }
}
