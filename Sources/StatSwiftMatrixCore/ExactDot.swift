/// 以 2⁻²¹⁴⁸ 為單位逐項累加有限 Double 乘積，最後才將商捨入至最接近的偶數尾位。
/// 定點範圍參考 references/README.md 的 Exact-Dot。正負分開以免大項抵銷前溢位。
public struct ExactDotAccumulator:Sendable {
    // 每個數最多 53 位尾數、左移 2045 位。乘積最多 4196 位，Int.max 項再加至多 63 位。
    private struct Magnitude:Sendable {
        var words=[UInt64](repeating:0,count:67)

        mutating func add(_ x:UInt64,at index:Int) {
            var carry=x,i=index
            while carry != 0 {
                let (s,c)=words[i].addingReportingOverflow(carry)
                words[i]=s
                carry=c ? 1:0
                i+=1
            }
        }

        mutating func add(_ product:(high:UInt64,low:UInt64),shift:Int) {
            let i=shift>>6,b=shift&63
            if b==0 {
                add(product.low,at:i)
                add(product.high,at:i+1)
            } else {
                add(product.low<<b,at:i)
                add((product.high<<b) | (product.low>>(64-b)),at:i+1)
                add(product.high>>(64-b),at:i+2)
            }
        }

        // 呼叫時被減數必定大於減數。
        mutating func subtract(_ other:Magnitude) {
            var borrow:UInt64=0
            for i in words.indices {
                let (d,b)=words[i].subtractingReportingOverflow(other.words[i])
                let (v,c)=d.subtractingReportingOverflow(borrow)
                words[i]=v
                borrow=b || c ? 1:0
            }
        }

        mutating func divide(by divisor:UInt64) -> UInt64 {
            var r:UInt64=0
            for i in words.indices.reversed() {
                let (q,next)=divisor.dividingFullWidth((high:r,low:words[i]))
                words[i]=q
                r=next
            }
            return r
        }

        func shifted(_ distance:Int) -> UInt64 {
            let i=distance>>6,b=distance&63
            let lo=words[i]>>b
            if b==0 || i+1==words.count { return lo }
            return lo | (words[i+1]<<(64-b))
        }

        func hasBits(below index:Int) -> Bool {
            let i=index>>6,b=index&63
            return (words[i] & ((UInt64(1)<<b)-1)) != 0 || words[..<i].contains(where:{ $0 != 0 })
        }
    }

    private var positive=Magnitude(),negative=Magnitude()
    public private(set) var count=0

    public init() {}

    // |x| = m · 2^(s−1074)。次正規數沒有隱藏的首位。
    private static func parts(_ x:Double) -> (m:UInt64,s:Int) {
        let e=Int(x.exponentBitPattern)
        if e==0 { return (x.significandBitPattern,0) }
        return (x.significandBitPattern | (1<<52),e-1)
    }

    public mutating func addProduct(_ x:Double,_ y:Double) throws {
        guard x.isFinite,y.isFinite else { throw MatrixError.nonFinite }
        guard count<Int.max else { throw MatrixError.sizeOverflow }
        count+=1
        if x==0 || y==0 { return }
        let a=Self.parts(x),b=Self.parts(y)
        let full=a.m.multipliedFullWidth(by:b.m)
        if x.sign == y.sign { positive.add(full,shift:a.s+b.s) }
        else { negative.add(full,shift:a.s+b.s) }
    }

    /// 回傳 Σxᵢyᵢ / divisor。除數必須是正且有限的 Double。結果捨入後溢位會回報錯誤。
    public func rounded(dividingBy divisor:Double=1) throws -> Double {
        guard divisor>0,divisor.isFinite else { throw MatrixError.invalidOptions }
        guard let k=positive.words.indices.last(where:{ positive.words[$0] != negative.words[$0] }) else {
            return 0
        }
        let minus=negative.words[k]>positive.words[k]
        var magnitude=minus ? negative:positive
        magnitude.subtract(minus ? positive:negative)
        let d=Self.parts(divisor)
        let remainder=magnitude.divide(by:d.m)
        // 精確商為 (Q + remainder/d.m) · 2^(−1074−d.s)。保留最多 53 位及最低次正規位。
        let words=magnitude.words
        let top=words.lastIndex(where:{ $0 != 0 }).map { 64*$0+63-words[$0].leadingZeroBitCount } ?? -1
        let shift=max(d.s,top-52)
        var mantissa=magnitude.shifted(shift)
        let up:Bool
        if shift==0 {
            let twice=2*remainder
            up=twice>d.m || (twice==d.m && mantissa&1==1)
        } else {
            let half=magnitude.shifted(shift-1)&1==1
            up=half && (mantissa&1==1 || remainder != 0 || magnitude.hasBits(below:shift-1))
        }
        if up { mantissa+=1 }
        let exponent=shift-d.s
        guard exponent<=2045 else { throw MatrixError.nonFinite }
        // 尾數的隱藏首位與捨入進位自然進到指數欄，次正規數則保留零指數。
        let raw=(UInt64(exponent)<<52)+mantissa
        let answer=Double(bitPattern:minus ? raw | (1<<63):raw)
        guard answer.isFinite else { throw MatrixError.nonFinite }
        return answer
    }
}

extension MatrixArithmetic {
    /// 內積和正除數在同一次最終捨入前處理。供準確度驗算及極端量級使用。
    public static func exactDot(_ x:[Double],_ y:[Double],dividingBy divisor:Double=1) throws -> Double {
        guard x.count==y.count else {
            throw MatrixError.dimensionMismatch(expected:x.count,actual:y.count)
        }
        var sum=ExactDotAccumulator()
        for i in x.indices {
            if i & 16383==0 { try Task.checkCancellation() }
            try sum.addProduct(x[i],y[i])
        }
        return try sum.rounded(dividingBy:divisor)
    }
}
