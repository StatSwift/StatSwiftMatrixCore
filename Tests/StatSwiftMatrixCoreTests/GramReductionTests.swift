import Testing
import StatSwiftMatrixCore

@Test("交叉乘積篩選不遺漏極端值，精確模式不使用一般補償路徑")
func gramMagnitudeRange() throws {
    let extremes=try #require(GramReduction.compensated.compensatedMagnitudes(terms:8))
    #expect(extremes.contains(0.125))
    #expect(!extremes.contains(0x1p-600))
    #expect(!extremes.contains(0x1p511))
    #expect(GramReduction.exact.compensatedMagnitudes(terms:10)==nil)
    #expect(GramReduction.compensated.compensatedMagnitudes(terms:-1)==nil)
    let longest=try #require(GramReduction.compensated.compensatedMagnitudes(terms:Int.max))
    #expect((longest.upperBound*longest.upperBound*Double(Int.max)).isFinite)
}
