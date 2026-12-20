import StatSwiftMatrixCore
import Testing

@Suite("有限雙精度內積的一次捨入")
struct ExactDotTests {
    @Test("極大乘積相消、帶正除數、次正規數和順序無關性")
    func exactCancellation() throws {
        let big=Double.greatestFiniteMagnitude, small=Double.leastNonzeroMagnitude
        let x=[big,1,-big,small],y=[big,small,big,small]
        #expect(try MatrixArithmetic.exactDot(x,y)==small)
        #expect(try MatrixArithmetic.exactDot([small],[small],dividingBy:small)==small)
        #expect(try MatrixArithmetic.exactDot([big],[big],dividingBy:big)==big)
        #expect(try MatrixArithmetic.exactDot([1,-1],[big,big]).bitPattern==0)
        var a=ExactDotAccumulator()
        for i in x.indices.reversed() { try a.addProduct(x[i],y[i]) }
        #expect(try a.rounded()==small)
        #expect(try a.rounded(dividingBy:small)==1)
        try a.addProduct(-1,small)
        #expect(try a.rounded(dividingBy:small)==small)
        #expect(try MatrixArithmetic.exactDot([1e30,1.0,-1e30],[1,1,1])==1)
        #expect(try MatrixArithmetic.exactDot([],[])==0)
    }

    @Test("平手取偶、末位進位、非整數除法及只影響捨入方向的微小尾數")
    func nearestEven() throws {
        let tiny=Double.leastNonzeroMagnitude
        #expect(try MatrixArithmetic.exactDot([1,0x1p-53],[1,1])==1)
        #expect(try MatrixArithmetic.exactDot([1,0x1p-53,tiny],[1,1,tiny])==1.nextUp)
        #expect(try MatrixArithmetic.exactDot([1.nextUp,0x1p-53],[1,1])==1.nextUp.nextUp)
        #expect(try MatrixArithmetic.exactDot([2.nextDown,0x1p-53],[1,1])==2)
        #expect(try MatrixArithmetic.exactDot([1],[1],dividingBy:3)==1.0/3)
        #expect(try MatrixArithmetic.exactDot([tiny],[1.5])==2*tiny)
        #expect(try MatrixArithmetic.exactDot([-tiny],[0.5]).bitPattern==(-0.0).bitPattern)
        #expect(try MatrixArithmetic.exactDot([tiny],[2.5])==2*tiny)
        #expect(try MatrixArithmetic.exactDot([tiny],[3*tiny],dividingBy:2*tiny)==2*tiny)
    }

    @Test("維度、非有限輸入及結果溢位")
    func invalid() throws {
        #expect(throws:MatrixError.self) { try MatrixArithmetic.exactDot([1],[]) }
        #expect(throws:MatrixError.invalidOptions) { try MatrixArithmetic.exactDot([1],[1],dividingBy:0) }
        #expect(throws:MatrixError.invalidOptions) { try MatrixArithmetic.exactDot([1],[1],dividingBy:.infinity) }
        #expect(throws:MatrixError.nonFinite) { try MatrixArithmetic.exactDot([.infinity],[0]) }
        #expect(throws:MatrixError.nonFinite) { try MatrixArithmetic.exactDot([.greatestFiniteMagnitude],[2]) }
    }
}
