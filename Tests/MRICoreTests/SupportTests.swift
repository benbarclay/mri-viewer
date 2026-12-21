import XCTest
import simd
@testable import MRICore

/// The equilibrium checker on cases with known answers.
final class SupportTests: XCTestCase {
    /// Closed mesh of an axis-aligned box [lo, hi] (mm) via the iso-surface extractor (0.5 mm grid).
    func box(_ lo: SIMD3<Double>, _ hi: SIMD3<Double>, tilt: Double = 0) -> Mesh {
        let h = 0.5, o = lo - 3
        let n = SIMD3<Int>(((hi - lo + 6) / h).rounded(.up)) &+ 1
        let g = Grid(nx: n.x, ny: n.y, nz: n.z, sx: h, sy: h, sz: h)
        var f = [Float](repeating: 0, count: g.count)
        for z in 0 ..< n.z { for y in 0 ..< n.y { for x in 0 ..< n.x {
            let p = o + SIMD3(Double(x), Double(y), Double(z)) * h
            let d = simd_min(p - lo, hi - p)
            f[g.index(x, y, z)] = Float(min(d.x, d.y, d.z))
        } } }
        var m = Isosurface.extract(f, g, iso: 0, toPatient: { o + $0 * h })
        if tilt != 0 { // rotate about the y axis through the origin
            let c = cos(tilt), s = sin(tilt)
            for i in m.vertices.indices { let v = m.vertices[i]; m.vertices[i] = SIMD3(Float(c) * v.x + Float(s) * v.z, v.y, -Float(s) * v.x + Float(c) * v.z) }
        }
        return m
    }

    func testBoxOnPlateIsStable() {
        let plate = box([-40, -40, -5], [40, 40, 0])
        let b = box([-10, -10, 0.3], [10, 10, 20])
        let r = SupportCheck.analyze(parts: [.init(name: "box", mesh: b)], support: plate, supportContactMM: 0.8)
        XCTAssertTrue(r.stable, r.lines.joined(separator: "\n"))
    }

    func testFloatingBoxFalls() {
        let plate = box([-40, -40, -5], [40, 40, 0])
        let b = box([-10, -10, 5], [10, 10, 25])
        let r = SupportCheck.analyze(parts: [.init(name: "box", mesh: b)], support: plate, supportContactMM: 0.8)
        XCTAssertFalse(r.stable)
    }

    func testOverhangingBoxTips() {
        // Plate ends at x = 0; the box's centre of mass is at x = +5 → it tips off the edge.
        let plate = box([-40, -40, -5], [0, 40, 0])
        let b = box([-5, -10, 0.3], [15, 10, 20])
        let r = SupportCheck.analyze(parts: [.init(name: "box", mesh: b)], support: plate, supportContactMM: 0.8)
        XCTAssertFalse(r.stable, "box overhanging its support should tip")
    }

    func testBoxSlidesOnSteepSlopeButNotOnGentleOne() {
        func run(_ deg: Double) -> Bool {
            let a = deg * .pi / 180
            let plate = box([-60, -40, -5], [60, 40, 0], tilt: a)
            let b = box([-10, -10, 0.3], [10, 10, 20], tilt: a)
            return SupportCheck.analyze(parts: [.init(name: "box", mesh: b)], support: plate, mu: 0.2, supportContactMM: 0.8).stable
        }
        XCTAssertTrue(run(5))    // tan 5° = 0.09 < μ
        XCTAssertFalse(run(25))  // tan 25° = 0.47 > μ
    }

    func testStackedBoxesAreStableAndTopNeedsTheBottom() {
        let plate = box([-40, -40, -5], [40, 40, 0])
        let low = box([-10, -10, 0.3], [10, 10, 10])
        let top = box([-8, -8, 10.3], [8, 8, 20])
        let ok = SupportCheck.analyze(parts: [.init(name: "low", mesh: low), .init(name: "top", mesh: top)], support: plate, supportContactMM: 0.8)
        XCTAssertTrue(ok.stable, ok.lines.joined(separator: "\n"))
        // Top box shifted so its centre is beyond the lower box's edge → it tips.
        let off = box([4, -8, 10.3], [24, 8, 20])
        let bad = SupportCheck.analyze(parts: [.init(name: "low", mesh: low), .init(name: "top", mesh: off)], support: plate, supportContactMM: 0.8)
        XCTAssertFalse(bad.stable)
        XCTAssertGreaterThan(bad.parts[1].residual, bad.parts[0].residual)
    }
}
