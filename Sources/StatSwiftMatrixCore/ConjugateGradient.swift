import Foundation

public struct IterationOptions: Sendable, Equatable {
    public var relativeTolerance: Double
    public var absoluteTolerance: Double
    public var maxIterations: Int

    public init(relativeTolerance: Double = 1e-10, absoluteTolerance: Double = 0, maxIterations: Int = 1_000) {
        self.relativeTolerance = relativeTolerance
        self.absoluteTolerance = absoluteTolerance
        self.maxIterations = maxIterations
    }
}

public struct IterativeSolution: Sendable, Equatable {
    public enum Stop: String, Sendable, Equatable {
        case tolerance, iterationLimit
    }
    public let solution: [Double]
    public let iterations: Int
    public let stop: Stop
    public let residualNorm: Double
    /// CG 採 ||b−Ax||₂，CGLS 採 ||Aᵀ(b−Ax)||₂。使用回傳解重新計算。
    public let criterionNorm: Double
    public var converged: Bool { stop == .tolerance }
}

public enum ConjugateGradient {
    /// Templates-CG。呼叫端須保證算子對稱正定。遇到非正曲率時拋出錯誤。
    public static func solve<A: LinearOperator>(
        _ a: A, rhs: [Double], initial: [Double]? = nil, options: IterationOptions = .init()
    ) throws -> IterativeSolution {
        guard a.rowCount == a.columnCount else { throw MatrixError.notSquare }
        return try iterate(a,rhs,initial,options,leastSquares: false)
    }

    /// Templates-CGNR。共軛梯度最小平方法（CGLS），只用 A 和 Aᵀ 乘向量。
    public static func leastSquares<A: LinearOperator>(
        _ a: A, rhs: [Double], initial: [Double]? = nil, options: IterationOptions = .init()
    ) throws -> IterativeSolution {
        try iterate(a,rhs,initial,options,leastSquares: true)
    }

    private static func iterate<A: LinearOperator>(
        _ a: A, _ b: [Double], _ initial: [Double]?, _ options: IterationOptions, leastSquares: Bool
    ) throws -> IterativeSolution {
        guard a.rowCount >= 0, a.columnCount >= 0 else { throw MatrixError.invalidShape }
        guard options.maxIterations > 0, options.relativeTolerance.isFinite, options.absoluteTolerance.isFinite,
              options.absoluteTolerance >= 0, options.relativeTolerance >= 0,
              options.relativeTolerance > 0 || options.absoluteTolerance > 0 else { throw MatrixError.invalidOptions }
        try MatrixArithmetic.check(b,length: a.rowCount)
        _ = try MatrixArithmetic.denseCount(rows: a.columnCount,columns: 1)
        let start = initial ?? [Double](repeating: 0,count: a.columnCount)
        try MatrixArithmetic.check(start,length: a.columnCount)

        func apply(_ x: [Double]) throws -> [Double] {
            let y = try a.multiply(x)
            try MatrixArithmetic.check(y,length: a.rowCount)
            return y
        }
        func projection(_ x: [Double]) throws -> [Double] {
            if !leastSquares { return x }
            let y = try a.transposeMultiply(x)
            try MatrixArithmetic.check(y,length: a.columnCount)
            return y
        }
        let r0 = try zip(b,apply(start)).map(-)
        let scale = max(r0.lazy.map(abs).max() ?? 0,b.lazy.map(abs).max() ?? 0)
        guard scale.isFinite else { throw MatrixError.nonFinite }
        let unit = scale > 0 ? scale.binade : 1
        var r = r0.map { $0 / unit }
        var d = try projection(r)
        let reference = try MatrixArithmetic.norm(projection(b.map { $0 / unit }))
        let threshold = max(options.absoluteTolerance / unit, options.relativeTolerance * reference)
        var direction = d, size = try MatrixArithmetic.norm(d)
        var delta = [Double](repeating: 0,count: start.count)

        func finish(_ steps: Int) throws -> (result: IterativeSolution,residual: [Double]) {
            let x = zip(start,delta).map { $0.addingProduct($1,unit) }
            try MatrixArithmetic.check(x,length: a.columnCount)
            let residual = try zip(b,apply(x)).map(-)
            let normalized = residual.map { $0 / unit }
            let gap = try MatrixArithmetic.norm(projection(normalized))
            let norm = try MatrixArithmetic.norm(residual)
            let criterion = gap * unit
            guard criterion.isFinite else { throw MatrixError.nonFinite }
            let result = IterativeSolution(solution: x, iterations: steps,
                stop: gap <= threshold ? .tolerance : .iterationLimit, residualNorm: norm, criterionNorm: criterion)
            return (result,normalized)
        }
        if size <= threshold { return try finish(0).result }
        for iteration in 1...options.maxIterations {
            try Task.checkCancellation()
            let q = try apply(direction)
            let alpha: Double
            if leastSquares {
                let length = try MatrixArithmetic.norm(q)
                guard length > 0 else { throw MatrixError.breakdown }
                let ratio = size / length
                alpha = ratio * ratio
            } else {
                let curvature = try MatrixArithmetic.dot(direction,q)
                guard curvature > 0 else { throw MatrixError.notPositiveDefinite }
                alpha = size / curvature * size
            }
            guard alpha > 0, alpha.isFinite else { throw MatrixError.breakdown }
            for j in delta.indices { delta[j] = delta[j].addingProduct(alpha,direction[j]) }
            for i in r.indices { r[i] = r[i].addingProduct(-alpha,q[i]) }
            d = try projection(r)
            let newSize = try MatrixArithmetic.norm(d)
            if iteration == options.maxIterations || newSize <= threshold {
                let check = try finish(iteration)
                if check.result.converged || iteration == options.maxIterations { return check.result }
                // 遞迴殘差與實際殘差不一致，從重新計算的殘差重啟搜尋。
                r = check.residual
                d = try projection(r)
                size = try MatrixArithmetic.norm(d)
                direction = d
                continue
            }
            let v = newSize / size
            for j in direction.indices { direction[j] = d[j].addingProduct(v*v,direction[j]) }
            size = newSize
        }
        throw MatrixError.breakdown
    }
}
