import Foundation

// 與套件原始碼一同編譯。輸入輸出皆為 UInt64 位元，避免十進位文字往返捨入。
@main
struct Verification {
    static func main() throws {
        while let line=readLine() {
            let fields=try line.split(separator:" ").map { s -> Double in
                guard let raw=UInt64(s,radix:16) else { throw MatrixError.invalidOptions }
                return Double(bitPattern:raw)
            }
            guard fields.count%2==1 else { throw MatrixError.invalidOptions }
            let half=fields.count/2
            do {
                let x=Array(fields[1...].prefix(half)),y=Array(fields.suffix(half))
                let value=try MatrixArithmetic.exactDot(x,y,dividingBy:fields[0])
                print(String(value.bitPattern,radix:16))
            } catch MatrixError.nonFinite { print("overflow") }
        }
    }
}
