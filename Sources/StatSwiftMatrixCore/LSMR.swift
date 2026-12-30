import Foundation

/// LSMR 以零向量起步。殘差在回傳前以實際的解重算。
public struct LSMRSolution: Equatable, Sendable {
    public enum Stop: String, Equatable, Sendable {
        case tolerance, iterationLimit, exhaustedSubspace
    }
    public let solution: [Double]
    public let iterations: Int
    public let stop: Stop
    public var converged: Bool { stop == .tolerance }
    /// ||b − Ax||₂
    public let residualNorm: Double
    /// hypot(||b − Ax||₂, λ ||x||₂)
    public let augmentedResidualNorm: Double
    /// ||Aᵀ(b − Ax) − λ²x||₂
    public let criterionNorm: Double
    /// 已探索子空間上增廣系統的條件數估計。未迭代時沒有估計值。
    public let conditionEstimate: Double?
}

public enum LSMRError: Error, Equatable, Sendable {
    case adjointMismatch
}

public enum LSMR {
    /// 固定向量檢查 <Ax,y> = <x,Aᵀy>。有限次檢查無法保證所有方向都正確。
    private static func checkAdjoint<A: LinearOperator>(_ a: A) throws {
        guard a.rowCount > 0 && a.columnCount > 0 else { return }
        var seed: UInt64 = 0x705812ce331
        func probe(_ n: Int) -> [Double] {
            let scale = 1 / sqrt(Double(n))
            return (0..<n).map { _ in
                seed = seed &* 6364136223846793005 &+ 1442695040888963407
                return (Double(seed >> 11) * 0x1p-52 - 1) * scale
            }
        }
        for _ in 0..<2 {
            let x = probe(a.columnCount), y = probe(a.rowCount)
            let ax = try a.multiply(x), aty = try a.transposeMultiply(y)
            try MatrixArithmetic.check(ax, length: a.rowCount)
            try MatrixArithmetic.check(aty, length: a.columnCount)
            let scale = try max(MatrixArithmetic.norm(ax), MatrixArithmetic.norm(aty))
            if scale == 0 { continue }
            let left = try MatrixArithmetic.dot(ax.map { $0 / scale }, y)
            let right = try MatrixArithmetic.dot(x, aty.map { $0 / scale })
            let tolerance = 512 * Double.ulpOfOne * sqrt(Double(max(a.rowCount, a.columnCount)))
            guard abs(left - right) <= tolerance else { throw LSMRError.adjointMismatch }
        }
    }


    /// Fong 與 Saunders，§2.8、§3、§5。只呼叫正向與轉置向量積。
    /// 目標為 ||b − Ax||₂² + damping² ||x||₂²，初始解固定為零。
    public static func solve<A: LinearOperator>(
        _ a: A, rhs: [Double], damping: Double = 0, options: IterationOptions = .init(),
        verifyAdjoint: Bool = true
    ) throws -> LSMRSolution {
        guard a.rowCount >= 0, a.columnCount >= 0 else { throw MatrixError.invalidShape }
        guard damping.isFinite, damping >= 0, options.maxIterations > 0,
              options.relativeTolerance.isFinite, options.relativeTolerance >= 0,
              options.absoluteTolerance.isFinite, options.absoluteTolerance >= 0,
              options.absoluteTolerance > 0 || options.relativeTolerance > 0
        else { throw MatrixError.invalidOptions }
        try MatrixArithmetic.check(rhs, length: a.rowCount)
        _ = try MatrixArithmetic.denseCount(rows: a.columnCount, columns: 1)

        if verifyAdjoint { try checkAdjoint(a) }

        func product(_ v: [Double], transpose: Bool = false) throws -> [Double] {
            let y = try (transpose ? a.transposeMultiply(v) : a.multiply(v))
            try MatrixArithmetic.check(y, length: transpose ? a.columnCount : a.rowCount)
            return y
        }

        // 將 b 與解同步縮放，避免右端項的量級影響遞迴殘差。
        let largest = rhs.lazy.map(abs).max() ?? 0
        let unit = largest > 0 ? largest.binade : 1
        var u = rhs.map { $0 / unit }
        let initialGradient = try MatrixArithmetic.norm(product(u, transpose: true))
        let threshold = max(options.absoluteTolerance / unit, options.relativeTolerance * initialGradient)
        var scaledX = [Double](repeating: 0, count: a.columnCount)
        var condition: Double?

        func result(_ step: Int, otherwise: LSMRSolution.Stop) throws -> LSMRSolution {
            let x = scaledX.map { $0 * unit }
            try MatrixArithmetic.check(x, length: a.columnCount)
            let residual = try zip(rhs, product(x)).map(-)
            let r = residual.map { $0 / unit }
            try MatrixArithmetic.check(r, length: a.rowCount)
            var g = try product(r, transpose: true)
            for i in g.indices {
                g[i] = g[i].addingProduct(-damping, damping * (x[i] / unit))
            }
            let gap = try MatrixArithmetic.norm(g)
            let norm = try MatrixArithmetic.norm(residual)
            let augmented = try hypot(norm, damping * MatrixArithmetic.norm(x))
            guard augmented.isFinite, (gap * unit).isFinite else { throw MatrixError.nonFinite }
            return .init(solution: x, iterations: step, stop: gap <= threshold ? .tolerance : otherwise,
                         residualNorm: norm, augmentedResidualNorm: augmented,
                         criterionNorm: gap * unit, conditionEstimate: condition)
        }

        if initialGradient <= threshold { return try result(0, otherwise: .exhaustedSubspace) }
        let initialNorm = try MatrixArithmetic.norm(u)
        guard initialNorm > 0 else { throw MatrixError.breakdown }
        u = u.map { $0 / initialNorm }
        var v = try product(u, transpose: true)
        var alpha = try MatrixArithmetic.norm(v)
        guard alpha > 0 else { throw MatrixError.breakdown }
        v = v.map { $0 / alpha }
        var h = v, hBar = scaledX
        var alphaBar = alpha, zetaBar = alpha * initialNorm
        var rho = 1.0, rhoBar = 1.0, cBar = 1.0, sBar = 0.0
        var largestPivot = 0.0, smallestPivot = Double.infinity
        for step in 1...options.maxIterations {
            try Task.checkCancellation()
            // Golub–Kahan 雙對角化。遇到零長度時，仍須套用本輪最後一次旋轉。
            let av = try product(v)
            for i in u.indices { u[i] = av[i].addingProduct(-alpha, u[i]) }
            let beta = try MatrixArithmetic.norm(u)
            if beta > 0 {
                for i in u.indices { u[i] /= beta }
                let atu = try product(u, transpose: true)
                for i in v.indices { v[i] = atu[i].addingProduct(-beta, v[i]) }
                alpha = try MatrixArithmetic.norm(v)
                if alpha > 0 {
                    for i in v.indices { v[i] /= alpha }
                }
            } else {
                alpha = 0
            }

            let previousRho = rho, previousBar = rhoBar
            let diagonal = hypot(alphaBar, damping)
            rho = hypot(diagonal, beta)
            guard rho > 0, rho.isFinite else { throw MatrixError.breakdown }
            let theta = (beta / rho) * alpha
            alphaBar = (diagonal / rho) * alpha

            let thetaBar = sBar * rho
            let pivot = cBar * rho
            rhoBar = hypot(pivot, theta)
            guard rhoBar > 0, rhoBar.isFinite else { throw MatrixError.breakdown }
            cBar = pivot / rhoBar
            sBar = theta / rhoBar
            let zeta = cBar * zetaBar
            zetaBar *= -sBar
            let carry = (thetaBar / previousBar) * (rho / previousRho)
            let increment = (zeta / rho) / rhoBar
            for i in h.indices {
                hBar[i] = h[i].addingProduct(-carry, hBar[i])
                scaledX[i] = scaledX[i].addingProduct(increment, hBar[i])
                h[i] = v[i].addingProduct(-theta / rho, h[i])
            }
            try MatrixArithmetic.check(scaledX, length: a.columnCount)

            // 已固定的對角線與尚未旋轉的末項。第一步的虛擬初值不列入。
            if step > 1 {
                largestPivot = max(largestPivot, previousBar)
                smallestPivot = min(smallestPivot, previousBar)
            }
            let low = min(smallestPivot, abs(pivot))
            let estimate = max(largestPivot, abs(pivot)) / low
            condition = estimate.isFinite ? estimate : nil

            let exhausted = alpha == 0 || beta == 0
            if abs(zetaBar) <= threshold || exhausted || step == options.maxIterations {
                let checked = try result(step, otherwise: exhausted ? .exhaustedSubspace : .iterationLimit)
                if checked.converged || exhausted || step == options.maxIterations { return checked }
            }
        }
        throw MatrixError.breakdown
    }
}
