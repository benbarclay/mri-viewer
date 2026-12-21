import Foundation
import simd

/// Static-equilibrium check for an assembly of loose printed parts resting in a fixed support (stand).
///
/// Each part is a rigid body of uniform density under gravity (−z). Contacts are where a part's surface lies
/// within `contactMM` of another part or of the support. A contact can only push (no glue) and only within a
/// Coulomb friction cone of coefficient `mu`. The assembly is stable iff there exist non-negative contact
/// forces that balance force *and* torque on every part simultaneously — a non-negative least-squares
/// problem (Lawson–Hanson NNLS) over linearised friction cones. Per-part residuals show which part would
/// slide, tip or fall.
///
/// Wedging is excluded on purpose: loose prints with clearance gaps don't clamp each other, but a rigid-body
/// model with unlimited forces happily "holds" a part by squeezing it between near-vertical neighbours.
/// So only contacts that push from below count (contact normal within `maxTiltDeg` of vertical), and friction
/// is low. A part must rest on something underneath it.
public enum SupportCheck {
    public struct Body {
        public let name: String
        public let mesh: Mesh
        public init(name: String, mesh: Mesh) { self.name = name; self.mesh = mesh }
    }

    public struct PartResult {
        public let name: String
        public let massFraction: Double       // share of total brain volume
        public let residual: Double           // unbalanced wrench / own weight (0 = balanced)
        public let supportContactCM2: Double  // contact area with the fixed support
        public let partContactCM2: Double     // contact area with other parts
        public let exposedUndersideCM2: Double // downward-facing surface not covered by another part
        /// Forms part of the assembly's underside, so it must rest on the support itself.
        public var needsDirectSupport: Bool { exposedUndersideCM2 >= 3 }
        public var directlySupported: Bool { supportContactCM2 >= 1 }
    }

    public struct Result {
        public let parts: [PartResult]
        public let stable: Bool
        public let worst: Double
        /// Balanced, and every part on the assembly's underside rests on the support itself.
        public var held: Bool { stable && parts.allSatisfy { !$0.needsDirectSupport || $0.directlySupported } }
        public var lines: [String] {
            parts.map { p in
                var flag = ""
                if p.residual > tolerance { flag = "  ← UNBALANCED (would slide, tip or fall)" }
                else if p.needsDirectSupport && !p.directlySupported { flag = "  ← NOT ON THE STAND (only held by other parts)" }
                return String(format: "  %@: residual %.3f, rests on stand %.1f cm², on other parts %.1f cm², exposed underside %.1f cm²%@",
                              p.name, p.residual, p.supportContactCM2, p.partContactCM2, p.exposedUndersideCM2, flag)
            }
        }
    }

    public static let tolerance = 0.02
    /// How far the assembly dropped to land on the support in the last analysis (mm).
    nonisolated(unsafe) public static var settledDrop = 0.0
    nonisolated(unsafe) public static var debugLines: [String] = []

    /// - Parameters:
    ///   - partContactMM / supportContactMM: distance under which surfaces count as touching (gap + slack).
    public static func analyze(parts: [Body], support: Mesh, mu: Double = 0.1, maxTiltDeg: Double = 60,
                               partContactMM: Float = 0.7, supportContactMM: Float = 0.5, samplesPerContact: Int = 80) -> Result {
        let n = parts.count
        // Mass properties (uniform density; units: mm³ and mm).
        var vol = [Double](repeating: 0, count: n), com = [SIMD3<Double>](repeating: .zero, count: n)
        for (k, p) in parts.enumerated() { (vol[k], com[k]) = massProperties(p.mesh) }
        let total = vol.reduce(0, +)
        let L = 50.0 // torque normalisation length (mm)

        // Surface samples (point, area weight, outward normal) per body, and spatial hashes.
        var samples = (parts.map(\.mesh) + [support]).map { surfaceSamples($0) }
        // Settle: the assembly is placed with clearance all round; in reality it drops until it lands on the
        // support. Lower every part by the smallest vertical gap between a downward-facing part surface and
        // the support below it (robust 1st percentile, so a few stray points don't decide).
        let supportHash = SpatialHash(samples[n].map(\.p), cell: 1.0)
        var drops: [Float] = []
        for k in 0 ..< n { for smp in samples[k] where smp.n.z < -0.5 {
            guard let (j, d) = supportHash.nearest(smp.p, within: 4) else { continue }
            if samples[n][j].p.z < smp.p.z { drops.append(d / -smp.n.z) }
        } }
        drops.sort()
        let drop = drops.isEmpty ? 0 : drops[drops.count / 100]
        if ProcessInfo.processInfo.environment["MRI_SUPPORT_DEBUG"] != nil {
            for k in 0 ..< n {
                var d: [Float] = []
                for smp in samples[k] where smp.n.z < -0.5 {
                    guard let (j, dist) = supportHash.nearest(smp.p, within: 6) else { continue }
                    if samples[n][j].p.z < smp.p.z { d.append(dist / -smp.n.z) }
                }
                d.sort()
                debugLines.append(d.isEmpty ? "  \(parts[k].name): no support within 6 mm below"
                    : String(format: "  %@: vertical gap to support p1 %.2f, p10 %.2f mm (%d samples); assembly drop %.2f", parts[k].name, d[d.count / 100], d[d.count / 10], d.count, drop))
            }
        }
        settledDrop = Double(drop)
        if drop > 0 { for k in 0 ..< n { samples[k] = samples[k].map { Sample(p: $0.p - SIMD3(0, 0, drop), n: $0.n, w: $0.w) } } }
        for k in 0 ..< n { com[k].z -= Double(drop) }
        let bodies = parts.map(\.mesh) + [support]
        let hashes = samples.map { SpatialHash($0.map(\.p), cell: 1.0) }

        // Contacts: for each pair (receiver a, supporter b), points of a near b. Force on a = λ·(n_b ± μ t).
        struct Contact { let a: Int; let b: Int; let p: SIMD3<Double>; let n: SIMD3<Double>; let area: Double }
        var contacts: [Contact] = []
        var supportArea = [Double](repeating: 0, count: n), partArea = [Double](repeating: 0, count: n)
        for a in 0 ..< n {
            for b in 0 ..< bodies.count where b != a {
                // Each unordered part pair once (the force acts on both); support contacts per part.
                if b < n && b < a { continue }
                let limit = b == n ? supportContactMM : partContactMM
                var found: [Contact] = []
                found.reserveCapacity(1024)
                for s in samples[a] {
                    guard let (j, d) = hashes[b].nearest(s.p, within: limit) else { continue }
                    let nb = samples[b][j].n
                    found.append(Contact(a: a, b: b, p: SIMD3<Double>(s.p + samples[b][j].p) * 0.5, n: SIMD3<Double>(nb), area: Double(s.w)))
                    _ = d
                }
                // Keep only contacts that can carry weight: the receiving part a sits on b (b's normal points up),
                // or — for part pairs — b sits on a (normal points down; the force on a is then along n_b anyway,
                // and its reaction lifts b).
                let cosMax = cos(maxTiltDeg * .pi / 180)
                found = found.filter { abs($0.n.z) >= cosMax && (b < n || $0.n.z > 0) }
                guard !found.isEmpty else { continue }
                let area = found.reduce(0) { $0 + $1.area } / 100
                if b == n { supportArea[a] += area } else { partArea[a] += area; partArea[b] += area }
                // Subsample evenly to keep the problem small, scaling area weights isn't needed (forces are free).
                let stride = max(1, found.count / samplesPerContact)
                contacts += Swift.stride(from: 0, to: found.count, by: stride).map { found[$0] }
            }
        }

        // Linear system: rows = 6 per part (force xyz, torque xyz / L); columns = cone edges per contact.
        let m = 6 * n
        var cols: [[Double]] = []
        for c in contacts {
            let t1 = simd_normalize(abs(c.n.z) < 0.9 ? simd_cross(c.n, SIMD3(0, 0, 1)) : simd_cross(c.n, SIMD3(1, 0, 0)))
            let t2 = simd_cross(c.n, t1)
            for t in [t1, -t1, t2, -t2] {
                let f = simd_normalize(c.n + mu * t)
                var col = [Double](repeating: 0, count: m)
                func add(_ body: Int, _ f: SIMD3<Double>) {
                    let tq = simd_cross(c.p - com[body], f) / L
                    for r in 0 ..< 3 { col[6 * body + r] += f[r]; col[6 * body + 3 + r] += tq[r] }
                }
                add(c.a, f)                    // b pushes a along n_b
                if c.b < n { add(c.b, -f) }    // reaction on b (a part); the support is fixed
                cols.append(col)
            }
        }
        // Right-hand side: contact forces must cancel gravity (weight ∝ volume, normalised so total = 1).
        var rhs = [Double](repeating: 0, count: m)
        for k in 0 ..< n { rhs[6 * k + 2] = vol[k] / total }
        let x = nnls(cols, rhs)
        var res = rhs
        for (j, col) in cols.enumerated() where x[j] != 0 { for r in 0 ..< m { res[r] -= col[r] * x[j] } }
        // Exposed underside per part: downward-facing surface with no other part anywhere beneath it (a column
        // test on a 1.5 mm xy grid). Those patches can only be carried by the support itself.
        let cellXY: Float = 1.5
        func cellKey(_ p: SIMD3<Float>) -> SIMD2<Int32> { SIMD2(Int32(floor(p.x / cellXY)), Int32(floor(p.y / cellXY))) }
        var lowest = [[SIMD2<Int32>: Float]](repeating: [:], count: n) // per part: lowest surface z per column
        for k in 0 ..< n { for smp in samples[k] { let c = cellKey(smp.p); lowest[k][c] = min(lowest[k][c] ?? .greatestFiniteMagnitude, smp.p.z) } }
        var exposed = [Double](repeating: 0, count: n)
        for k in 0 ..< n { for smp in samples[k] where smp.n.z < -0.5 {
            let c = cellKey(smp.p)
            var below = false
            outer: for b in 0 ..< n where b != k {
                for dy: Int32 in -1 ... 1 { for dx: Int32 in -1 ... 1 {
                    if let z = lowest[b][c &+ SIMD2(dx, dy)], z < smp.p.z - 0.3 { below = true; break outer }
                } }
            }
            if !below { exposed[k] += Double(smp.w) / 100 }
        } }
        var out: [PartResult] = []
        for k in 0 ..< n {
            let w = vol[k] / total
            let r = sqrt((0 ..< 6).reduce(0) { $0 + res[6 * k + $1] * res[6 * k + $1] }) / w
            out.append(PartResult(name: parts[k].name, massFraction: w, residual: r, supportContactCM2: supportArea[k], partContactCM2: partArea[k], exposedUndersideCM2: exposed[k]))
        }
        let worst = out.map(\.residual).max() ?? 0
        return Result(parts: out, stable: worst <= tolerance, worst: worst)
    }

    // MARK: helpers

    static func massProperties(_ m: Mesh) -> (Double, SIMD3<Double>) {
        var v = 0.0, c = SIMD3<Double>.zero
        for t in Swift.stride(from: 0, to: m.triangles.count, by: 3) {
            let a = SIMD3<Double>(m.vertices[Int(m.triangles[t])]), b = SIMD3<Double>(m.vertices[Int(m.triangles[t + 1])]), d = SIMD3<Double>(m.vertices[Int(m.triangles[t + 2])])
            let dv = simd_dot(a, simd_cross(b, d)) / 6
            v += dv; c += dv * (a + b + d) / 4
        }
        return (v, v != 0 ? c / v : .zero)
    }

    struct Sample { let p: SIMD3<Float>; let n: SIMD3<Float>; let w: Float }

    /// Triangle centroids with area and unit outward normal.
    static func surfaceSamples(_ m: Mesh) -> [Sample] {
        var out: [Sample] = []
        out.reserveCapacity(m.triangleCount)
        for t in Swift.stride(from: 0, to: m.triangles.count, by: 3) {
            let a = m.vertices[Int(m.triangles[t])], b = m.vertices[Int(m.triangles[t + 1])], c = m.vertices[Int(m.triangles[t + 2])]
            let cr = simd_cross(b - a, c - a), len = simd_length(cr)
            guard len > 1e-9 else { continue }
            out.append(Sample(p: (a + b + c) / 3, n: cr / len, w: len / 2))
        }
        return out
    }

    struct SpatialHash {
        let pts: [SIMD3<Float>]
        let cell: Float
        var map: [SIMD3<Int32>: [Int32]] = [:]
        init(_ pts: [SIMD3<Float>], cell: Float) {
            self.pts = pts; self.cell = cell
            for (i, p) in pts.enumerated() { map[key(p), default: []].append(Int32(i)) }
        }
        func key(_ p: SIMD3<Float>) -> SIMD3<Int32> { SIMD3<Int32>(Int32(floor(p.x / cell)), Int32(floor(p.y / cell)), Int32(floor(p.z / cell))) }
        func nearest(_ p: SIMD3<Float>, within r: Float) -> (Int, Float)? {
            let k = key(p), span = Int32(ceil(r / cell))
            var best: (Int, Float)?
            for dz in -span ... span { for dy in -span ... span { for dx in -span ... span {
                guard let list = map[k &+ SIMD3(dx, dy, dz)] else { continue }
                for i in list {
                    let d = simd_length(pts[Int(i)] - p)
                    if d <= r && (best == nil || d < best!.1) { best = (Int(i), d) }
                }
            } } }
            return best
        }
    }

    /// Lawson–Hanson non-negative least squares: argmin ‖A x − b‖, x ≥ 0. `cols` are A's columns.
    static func nnls(_ cols: [[Double]], _ b: [Double], maxIter: Int = 2000) -> [Double] {
        let n = cols.count, m = b.count
        var x = [Double](repeating: 0, count: n)
        guard n > 0 else { return x }
        var passive: [Int] = [], isP = [Bool](repeating: false, count: n)
        func residual() -> [Double] {
            var r = b
            for j in passive where x[j] != 0 { for i in 0 ..< m { r[i] -= cols[j][i] * x[j] } }
            return r
        }
        func dot(_ c: [Double], _ r: [Double]) -> Double { var s = 0.0; for i in 0 ..< m { s += c[i] * r[i] }; return s }
        // Least squares on a column subset via normal equations + Cholesky (small: ≤ m columns).
        func solve(_ idx: [Int]) -> [Double]? {
            let k = idx.count
            var g = [Double](repeating: 0, count: k * k), h = [Double](repeating: 0, count: k)
            for a in 0 ..< k {
                h[a] = dot(cols[idx[a]], b)
                for c in a ..< k { let v = dot(cols[idx[a]], cols[idx[c]]); g[a * k + c] = v; g[c * k + a] = v }
                g[a * k + a] += 1e-12
            }
            // Cholesky
            var l = [Double](repeating: 0, count: k * k)
            for i in 0 ..< k { for j in 0 ... i {
                var s = g[i * k + j]
                for q in 0 ..< j { s -= l[i * k + q] * l[j * k + q] }
                if i == j { guard s > 1e-18 else { return nil }; l[i * k + i] = s.squareRoot() } else { l[i * k + j] = s / l[j * k + j] }
            } }
            var y = [Double](repeating: 0, count: k)
            for i in 0 ..< k { var s = h[i]; for q in 0 ..< i { s -= l[i * k + q] * y[q] }; y[i] = s / l[i * k + i] }
            var z = [Double](repeating: 0, count: k)
            for i in Swift.stride(from: k - 1, through: 0, by: -1) { var s = y[i]; for q in (i + 1) ..< k { s -= l[q * k + i] * z[q] }; z[i] = s / l[i * k + i] }
            return z
        }
        var iter = 0
        while iter < maxIter {
            iter += 1
            let r = residual()
            var best = -1, bestW = 1e-10
            for j in 0 ..< n where !isP[j] { let w = dot(cols[j], r); if w > bestW { bestW = w; best = j } }
            guard best >= 0, passive.count < m else { break }
            passive.append(best); isP[best] = true
            while true {
                guard let z = solve(passive) else { passive.removeLast(); isP[best] = false; return x }
                if z.allSatisfy({ $0 > 0 }) { for (a, j) in passive.enumerated() { x[j] = z[a] }; break }
                var alpha = 1.0
                for (a, j) in passive.enumerated() where z[a] <= 0 { alpha = min(alpha, x[j] / max(1e-18, x[j] - z[a])) }
                for (a, j) in passive.enumerated() { x[j] += alpha * (z[a] - x[j]) }
                let keep = passive.filter { x[$0] > 1e-12 }
                for j in passive where x[j] <= 1e-12 { isP[j] = false; x[j] = 0 }
                passive = keep
                if passive.isEmpty { break }
            }
        }
        return x
    }
}
