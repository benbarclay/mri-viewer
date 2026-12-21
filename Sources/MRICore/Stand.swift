import Foundation
import simd

/// A display stand: a smooth bowl, lifted just off the table by three slightly conical, blunt legs, whose
/// inside is the underside of the brain so the assembled brain nests in it.
///
/// Built on its own grid aligned with the patient axes (so "up" is exactly patient superior, whatever the scan's
/// slice orientation). The indent is the brain (+ clearance) swept straight upwards: anything the brain would
/// pass through while being lowered in is removed, so there are no undercuts and the brain lifts straight out.
/// The bowl's outside is an elliptic paraboloid fitted as high as possible under the brain (keeping `wallMM` of
/// material under every pocket); its top surface lies `thickness` above that, and the brain's pockets are cut into
/// it. How thick it is is decided by the caller (see `PrintKit`): it grows until every part of the assembled brain
/// is held.
public enum Stand {
    public struct Options: Equatable {
        /// Bowl thickness: how far its top surface lies above its smooth outside (mm); the brain's pockets are
        /// cut into it. nil = automatic (thinnest that holds every part — support analysis).
        public var depthMM: Double? = nil
        /// Nose-down tilt of the brain on the stand (degrees, about the left–right axis through the brain's
        /// centre of mass). nil = automatic: the tilt that makes the brain's underside flattest, so a shallow
        /// bowl reaches the frontal lobes as well as the cerebellum.
        public var pitchDeg: Double? = nil
        /// Gap between brain and bowl (mm). The bowl is open above, so this can be tighter than a shell's.
        public var clearanceMM: Float = 0.5
        /// Bowl wall thickness (mm).
        public var wallMM: Double = 4
        /// Minimum bowl depth (rim above centre) as a fraction of the bowl's half-width.
        public var bowlDepthFraction: Double = 0.3
        /// Gap between the lowest point of the bowl and the table (mm).
        public var liftMM: Double = 10
        /// Leg radius where it meets the bowl / at the foot (mm), and rounding of the foot's edge (mm).
        public var legTopRadiusMM: Double = 8
        public var legFootRadiusMM: Double = 5.5
        public var footRoundingMM: Double = 2
        /// Grid resolution (mm).
        public var stepMM: Double = 0.5
        public init() {}
    }

    public struct Result {
        public var mesh: Mesh       // patient LPS mm
        public var log: [String]
        public var rimZ: Double
        public var legFeet: [SIMD2<Double>]
    }

    /// Rotation about the patient left–right (x) axis through `c`; positive = nose down (anterior is −y in LPS).
    public struct Pitch {
        public let deg: Double, c: SIMD3<Double>
        public init(deg: Double, center c: SIMD3<Double>) { self.deg = deg; self.c = c }
        var s: Double { sin(deg * .pi / 180) }
        var co: Double { cos(deg * .pi / 180) }
        public func apply(_ p: SIMD3<Double>) -> SIMD3<Double> {
            let q = p - c
            return c + SIMD3(q.x, q.y * co - q.z * s, q.y * s + q.z * co)
        }
        public func inverse(_ p: SIMD3<Double>) -> SIMD3<Double> {
            let q = p - c
            return c + SIMD3(q.x, q.y * co + q.z * s, -q.y * s + q.z * co)
        }
        public func apply(_ m: inout Mesh) {
            for i in m.vertices.indices { m.vertices[i] = SIMD3<Float>(apply(SIMD3<Double>(m.vertices[i]))) }
        }
    }

    /// Flatness of the brain's underside at a tilt: spread (p10–p85) of the lowest brain point per 2 mm column.
    public static func undersideSpread(_ v: Volume, brain: [UInt8], pitch: Pitch) -> Double {
        var low: [SIMD2<Int>: Double] = [:]
        for z in 0 ..< v.nz { for y in 0 ..< v.ny { for x in 0 ..< v.nx where brain[v.index(x, y, z)] != 0 {
            let p = pitch.apply(v.patient(SIMD3(Double(x), Double(y), Double(z))))
            let k = SIMD2(Int(floor(p.x / 2)), Int(floor(p.y / 2)))
            low[k] = min(low[k] ?? .greatestFiniteMagnitude, p.z)
        } } }
        let zs = low.values.sorted()
        guard zs.count > 10 else { return .greatestFiniteMagnitude }
        return zs[zs.count * 85 / 100] - zs[zs.count / 10]
    }

    /// Bottom of the brain body (lowest level whose cross-section is ≥ 15 % of the widest; the brainstem
    /// below that is a narrow tail), and the brain's extent.
    public static func brainLevels(_ v: Volume, brain: [UInt8], pitch: Pitch) -> (bodyBottom: Double, lo: SIMD3<Double>, hi: SIMD3<Double>)? {
        var lo = SIMD3<Double>(repeating: .greatestFiniteMagnitude), hi = -lo
        var area: [Int: Int] = [:]
        for z in 0 ..< v.nz { for y in 0 ..< v.ny { for x in 0 ..< v.nx where brain[v.index(x, y, z)] != 0 {
            let p = pitch.apply(v.patient(SIMD3(Double(x), Double(y), Double(z))))
            lo = simd_min(lo, p); hi = simd_max(hi, p)
            area[Int(floor(p.z)), default: 0] += 1
        } } }
        guard lo.x < hi.x, let maxArea = area.values.max() else { return nil }
        let bottom = Double(area.keys.sorted().first { Double(area[$0]!) >= 0.15 * Double(maxArea) } ?? Int(lo.z))
        return (bottom, lo, hi)
    }

    /// - Parameters:
    ///   - cavity: field on the scan grid, positive inside brain + `o.clearanceMM`.
    ///   - thicknessMM: how far the bowl's top surface lies above its smooth outside (mm). The brain's pockets
    ///     are cut into this thickness; a thicker bowl reaches more of the underside.
    ///   - centerOfMass: of the brain (patient mm, tilted frame); the legs are placed around it.
    /// Everything is built in the tilted frame: the cavity is sampled at `pitch.inverse(p)`.
    public static func build(_ v: Volume, cavity: [Float], brain: [UInt8], thicknessMM T: Double, centerOfMass com: SIMD3<Double>,
                             pitch: Pitch, options o: Options, taubin: Int) -> Result? {
        guard let lv = brainLevels(v, brain: brain, pitch: pitch) else { return nil }
        var log: [String] = []
        let lo = lv.lo, hi = lv.hi
        let clr = Double(o.clearanceMM), wall = o.wallMM
        // Lowest brain point per 2 mm column (tilted frame).
        var low: [SIMD2<Int>: Double] = [:]
        for z in 0 ..< v.nz { for y in 0 ..< v.ny { for x in 0 ..< v.nx where brain[v.index(x, y, z)] != 0 {
            let p = pitch.apply(v.patient(SIMD3(Double(x), Double(y), Double(z))))
            let k = SIMD2(Int(floor(p.x / 2)), Int(floor(p.y / 2)))
            low[k] = min(low[k] ?? .greatestFiniteMagnitude, p.z)
        } } }
        // Bowl outline: ellipse around the brain's whole footprint plus the wall, so no pocket can break through
        // the bowl's side and the rim stays a clean ellipse.
        let c = SIMD2((lo.x + hi.x) / 2, (lo.y + hi.y) / 2)
        let a = (hi.x - lo.x) / 2 + wall + 3, b = (hi.y - lo.y) / 2 + wall + 3
        func r2(_ x: Double, _ y: Double) -> Double { pow((x - c.x) / a, 2) + pow((y - c.y) / b, 2) }
        // Outside surface B = z0 + k·r²: the highest paraboloid that stays `wall` below the brain's underside
        // (brainstem tail excluded — it gets its own boss). Brute force over the curvature k.
        let cols: [(r2: Double, L: Double)] = low.compactMap { key, z in
            let x = Double(key.x) * 2 + 1, y = Double(key.y) * 2 + 1
            let q = r2(x, y)
            return q <= 1 && z >= lv.bodyBottom ? (q, z) : nil
        }
        guard !cols.isEmpty else { return nil }
        let meanR2 = cols.reduce(0) { $0 + $1.r2 } / Double(cols.count)
        var bestK = 0.0, bestZ0 = -Double.greatestFiniteMagnitude, bestObj = -Double.greatestFiniteMagnitude
        // A bowl, not a plate: the rim is at least `bowlDepthFraction` × the half-width above the centre.
        let kMin = o.bowlDepthFraction * min(a, b)
        for k in Swift.stride(from: kMin, through: max(kMin, 80), by: 0.5) {
            let z0 = cols.reduce(Double.greatestFiniteMagnitude) { min($0, $1.L - clr - wall - k * $1.r2) }
            let obj = z0 + k * meanR2
            if obj > bestObj { bestObj = obj; bestK = k; bestZ0 = z0 }
        }
        let k = bestK, z0 = bestZ0
        func B(_ x: Double, _ y: Double) -> Double { z0 + k * r2(x, y) }
        let lipZ = z0 + k + T
        let lowest = min(z0, lo.z - clr - wall)
        let table = lowest - o.liftMM
        let h = o.stepMM, margin = 6.0
        let origin = SIMD3(c.x - a - margin, c.y - b - margin, table - 2 * h)
        let nx = Int(ceil((2 * a + 2 * margin) / h)) + 1, ny = Int(ceil((2 * b + 2 * margin) / h)) + 1
        let nz = Int(ceil((lipZ - table + 4 * h) / h)) + 1
        let g = Grid(nx: nx, ny: ny, nz: nz, sx: h, sy: h, sz: h)
        func point(_ i: Int, _ j: Int, _ kk: Int) -> SIMD3<Double> { origin + SIMD3(Double(i), Double(j), Double(kk)) * h }
        func cavityAt(_ p: SIMD3<Double>) -> Float {
            let q = v.voxel(pitch.inverse(p))
            let x0 = Int(floor(q.x)), y0 = Int(floor(q.y)), zz = Int(floor(q.z))
            guard x0 >= 0, y0 >= 0, zz >= 0, x0 + 1 < v.nx, y0 + 1 < v.ny, zz + 1 < v.nz else { return -20 }
            let fx = Float(q.x - Double(x0)), fy = Float(q.y - Double(y0)), fz = Float(q.z - Double(zz))
            var acc: Float = 0
            for dz in 0 ... 1 { for dy in 0 ... 1 { for dx in 0 ... 1 {
                let w = (dx == 1 ? fx : 1 - fx) * (dy == 1 ? fy : 1 - fy) * (dz == 1 ? fz : 1 - fz)
                acc += w * cavity[v.index(x0 + dx, y0 + dy, zz + dz)]
            } } }
            return acc
        }
        // Indent: cavity field swept upwards along each column (running maximum) — smooth, no undercuts.
        var indent = [Float](repeating: -20, count: g.count)
        for j in 0 ..< ny { for i in 0 ..< nx {
            var run: Float = -20
            for kk in 0 ..< nz {
                run = max(run, cavityAt(point(i, j, kk)))
                indent[i + nx * (j + ny * kk)] = run
            }
        } }
        // The boss under deep pockets follows a heavily smoothed indent, so it is a rounded bulge rather than a
        // cast of the brainstem/cerebellum.
        var bossMask = [UInt8](repeating: 0, count: g.count)
        for kk in 0 ..< nz { for j in 0 ..< ny { for i in 0 ..< nx {
            let idx = i + nx * (j + ny * kk), p = point(i, j, kk)
            if Double(indent[idx]) > -(wall + 1) && p.z < B(p.x, p.y) + T && r2(p.x, p.y) < 1 { bossMask[idx] = 1 }
        } } }
        bossMask = Filters.erode(Filters.dilate(bossMask, g, radiusMM: 8), g, radiusMM: 8)
        let bossField = Fields.smoothMaskField(bossMask, g, blurMM: 2)
        // Legs: three, around the centre of mass at 55 % of the outline (one at the front, anterior = −y).
        var feet: [SIMD2<Double>] = [], legTop: [Double] = []
        for l in 0 ..< 3 {
            let ang = -Double.pi / 2 + Double(l) * 2 * .pi / 3
            let ft = SIMD2(com.x + 0.55 * a * cos(ang), com.y + 0.55 * b * sin(ang))
            feet.append(ft); legTop.append(B(ft.x, ft.y) + 2)
        }
        var f = [Float](repeating: 0, count: g.count)
        let rho = o.footRoundingMM
        let rr = min(a, b)
        for kk in 0 ..< nz { for j in 0 ..< ny { for i in 0 ..< nx {
            let idx = i + nx * (j + ny * kk)
            let p = point(i, j, kk)
            let q = r2(p.x, p.y), bz = B(p.x, p.y)
            // Bowl: between the paraboloid and T above it, inside the outline.
            let shell = min(min(p.z - bz, bz + T - p.z), (1 - q.squareRoot()) * rr)
            // Boss: material within `wall` of the indent wherever the brain dips below the bowl's top (brainstem).
            let boss = min(min(Double(bossField[idx]), bz + T - p.z), (1 - q.squareRoot()) * rr)
            var v0 = max(shell, boss)
            for (l, ft) in feet.enumerated() {
                // Rounded cone, SDF (negative inside): lateral excess vs the cone radius at this height and
                // the table plane, rounded together (blunt foot), then capped at the leg's top.
                let t = max(0, min(1, (p.z - table) / max(1, legTop[l] - table)))
                let rad = o.legFootRadiusMM + t * (o.legTopRadiusMM - o.legFootRadiusMM)
                let la = simd_length(SIMD2(p.x, p.y) - ft) - rad, lb = table - p.z
                let rounded = min(-rho, max(la, lb)) + simd_length(simd_max(SIMD2(rho + la, rho + lb), .zero))
                v0 = max(v0, -max(rounded, p.z - legTop[l]))
            }
            f[idx] = Float(v0)
        } } }
        // Soften the creases where bowl, boss and legs meet, then cut the indent.
        f = Filters.gaussian(f, g, sigmaMM: 1.0)
        for idx in 0 ..< g.count { f[idx] = min(f[idx], -indent[idx]) }
        var mesh = Isosurface.extract(f, g, iso: 0, toPatient: { origin + $0 * h })
        MeshOps.keepLargestComponent(&mesh)
        MeshOps.taubinSmooth(&mesh, iterations: taubin)
        log.append(String(format: "stand: smooth bowl %.0f × %.0f mm (depth %.0f mm at the rim), %.0f mm thick, brain tilted %.0f° nose-down, lifted %.0f mm on 3 legs (Ø %.0f → %.0f mm, rounded feet)",
                          2 * a, 2 * b, k, T, pitch.deg, o.liftMM, 2 * o.legTopRadiusMM, 2 * o.legFootRadiusMM))
        return Result(mesh: mesh, log: log, rimZ: lipZ, legFeet: feet)
    }

    /// Margin (mm) by which `p` lies inside the triangle of the feet (negative = outside → would tip).
    public static func tripodMargin(_ feet: [SIMD2<Double>], _ p: SIMD2<Double>) -> Double {
        var m = Double.greatestFiniteMagnitude
        for k in 0 ..< 3 {
            let a = feet[k], b = feet[(k + 1) % 3], c = feet[(k + 2) % 3]
            let e = simd_normalize(b - a)
            var nrm = SIMD2(-e.y, e.x)
            if simd_dot(c - a, nrm) < 0 { nrm = -nrm }
            m = min(m, simd_dot(p - a, nrm))
        }
        return m
    }
}
