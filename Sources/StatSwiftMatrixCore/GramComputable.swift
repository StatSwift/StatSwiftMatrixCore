import Foundation

/// BLAS-SYRK 的轉置方向。對 XᵀX / d 使用原儲存型別，不會自動扣除樣本平均數。
public protocol GramComputable:MatrixProtocol {
    func gram(dividingBy divisor:Double,reduction:GramReduction) throws -> Self
    func gramParallel(dividingBy divisor:Double,reduction:GramReduction,parallelism:Int) async throws -> Self
}

/// 兩種策略都以使用者傳入的有限 Double 為準。exact 先以定點整數累加，除法後才捨入。
public enum GramReduction:Sendable,Equatable {
    case compensated,exact

    /// 對非零值使用的保守篩選範圍。空集合表示對所有欄對都使用定點內積。
    /// 此篩選處理溢位與乘積餘數的量級，不是一般加總誤差的嚴格上界。
    public func compensatedMagnitudes(terms:Int) -> ClosedRange<Double>? {
        guard self == .compensated,terms>=0 else { return nil }
        let upper=sqrt(Double.greatestFiniteMagnitude/Double(max(1,terms)))/2
        let lower=sqrt(Double.leastNormalMagnitude)/Double.ulpOfOne
        return lower...upper
    }
}
