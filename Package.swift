// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "StatSwiftMatrixCore",
    platforms: [.macOS(.v14)],
    products: [
        .library(name: "StatSwiftMatrixCore", targets: ["StatSwiftMatrixCore"])
    ],
    targets: [
        .target(name: "StatSwiftMatrixCore"),
        .testTarget(name: "StatSwiftMatrixCoreTests", dependencies: ["StatSwiftMatrixCore"])
    ]
)
