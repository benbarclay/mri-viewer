import Foundation
import simd

/// A display stand: a flat-bottomed oval cylinder with the underside of the brain pressed into its top, so the
/// assembled brain nests in it.
///
/// Built on its own grid aligned with the patient axes (so "up" is exactly patient superior, whatever the scan's
/// slice orientation). The indent is the brain cavity (brain + clearance) swept straight upwards: anything the
/// brain would pass through while being lowered in is removed, so there are no undercuts and the brain lifts
/// straight out.
public enum Stand {
    public struct Options: Equatable {
        /// How far the brain sinks into the stand, measured from the bottom of the cerebrum/cerebellum (mm).
        /// The brainstem, which hangs lower, gets its own deeper pocket. nil = automatic: the shallowest depth
        /// at which the opening in the top is one connected cradle (frontal lobes, temporal poles and
        /// cerebellum all supported), plus `extraMM`.
        public var depthMM: Double? = nil
        public var extraMM: Double = 3
        /// Material under the deepest point of the indent (mm).
        public var floorMM: Double = 4
        /// Oval outline = brain's widest footprint plus this margin on every side (mm).
        public var marginMM: Double = 8
        /// Grid resolution (mm).
        public var stepMM: Double = 0.5
        public init() {}
    }

    public struct Result {
        public var mesh: Mesh       // patient LPS mm
        public var log: [String]
    }

    /// - Parameters:
    ///   - cavity: field on the scan grid, positive inside brain + clearance.
    ///   - brain: brain mask on the scan grid (for the footprint and the brainstem detection).
    public static func build(_ v: Volume, cavity: [Float], brain: [UInt8], options o: Options, taubin: Int) -> Result? {
        var log: [String] = []
        // Brain extent and axial cross-section area per mm (patient coordinates).
        var lo = SIMD3<Double>(repeating: .greatestFiniteMagnitude), hi = -lo
        var area: [Int: Int] = [:]
        for z in 0 ..< v.nz { for y in 0 ..< v.ny { for x in 0 ..< v.nx where brain[v.index(x, y, z)] != 0 {
            let p = v.patient(SIMD3(Double(x), Double(y), Double(z)))
            lo = simd_min(lo, p); hi = simd_max(hi, p)
            area[Int(floor(p.z)), default: 0] += 1
        } } }
        guard lo.x < hi.x, let maxArea = area.values.max() else { return nil }
        // Bottom of the brain body: the lowest level whose cross-section is ≥ 15 % of the widest
        // (the brainstem below that is a narrow tail).
        let bodyBottom = Double(area.keys.sorted().first { Double(area[$0]!) >= 0.15 * Double(maxArea) } ?? Int(lo.z))
        // Footprint of the cavity below a given height, on a 1 mm xy grid: number of sizeable pieces.
        func openingPieces(below top: Double) -> (pieces: Int, areaCM2: Double, spanX: Double, spanY: Double) {
            let w = Int(hi.x - lo.x) + 12, hgt = Int(hi.y - lo.y) + 12
            var m = [UInt8](repeating: 0, count: w * hgt)
            for z in 0 ..< v.nz { for y in 0 ..< v.ny { for x in 0 ..< v.nx where cavity[v.index(x, y, z)] > 0 {
                let p = v.patient(SIMD3(Double(x), Double(y), Double(z)))
                guard p.z <= top else { continue }
                let i = Int(p.x - lo.x) + 6, j = Int(p.y - lo.y) + 6
                if i >= 0, j >= 0, i < w, j < hgt { m[i + w * j] = 1 }
            } } }
            let g2 = Grid(nx: w, ny: hgt, nz: 1)
            let (_, sizes) = Filters.components(m, g2)
            let total = sizes.reduce(0, +)
            var x0 = w, x1 = 0, y0 = hgt, y1 = 0
            for j in 0 ..< hgt { for i in 0 ..< w where m[i + w * j] != 0 { x0 = min(x0, i); x1 = max(x1, i); y0 = min(y0, j); y1 = max(y1, j) } }
            return (sizes.filter { $0 * 50 > total }.count, Double(total) / 100,
                    Double(max(0, x1 - x0)) / (hi.x - lo.x), Double(max(0, y1 - y0)) / (hi.y - lo.y))
        }
        var depth = o.depthMM ?? 0
        if o.depthMM == nil {
            depth = 50
            // One connected cradle that reaches from the frontal lobes to the cerebellum and across both
            // hemispheres (not just the cerebellum, which is lowest).
            for d in Swift.stride(from: 10.0, through: 50, by: 2.5) {
                let q = openingPieces(below: bodyBottom + d)
                if q.pieces == 1 && q.spanY >= 0.75 && q.spanX >= 0.6 { depth = d + o.extraMM; break }
            }
        }
        let opening = openingPieces(below: bodyBottom + depth)
        log.append(String(format: "stand: depth %.1f mm%@ → opening in %d piece(s), %.0f cm², spanning %.0f %% of the brain's length and %.0f %% of its width",
                          depth, o.depthMM == nil ? " (auto)" : "", opening.pieces, opening.areaCM2, 100 * opening.spanY, 100 * opening.spanX))
        let top = bodyBottom + depth
        let bottom = lo.z - Double(1) - o.floorMM // cavity clearance ≈ 1 mm below the lowest brain point
        let c = SIMD2((lo.x + hi.x) / 2, (lo.y + hi.y) / 2)
        let a = (hi.x - lo.x) / 2 + o.marginMM, b = (hi.y - lo.y) / 2 + o.marginMM
        log.append(String(format: "stand: oval %.0f × %.0f mm, height %.0f mm (brain sinks %.0f mm, brainstem pocket to S %.0f)",
                          2 * a, 2 * b, top - bottom, depth, lo.z))

        // Patient-aligned grid with one empty layer around the stand.
        let h = o.stepMM
        let origin = SIMD3(c.x - a - 2 * h, c.y - b - 2 * h, bottom - 2 * h)
        let nx = Int(ceil((2 * a + 4 * h) / h)) + 1, ny = Int(ceil((2 * b + 4 * h) / h)) + 1, nz = Int(ceil((top - bottom + 4 * h) / h)) + 1
        let g = Grid(nx: nx, ny: ny, nz: nz, sx: h, sy: h, sz: h)
        func point(_ i: Int, _ j: Int, _ k: Int) -> SIMD3<Double> { origin + SIMD3(Double(i), Double(j), Double(k)) * h }
        func cavityAt(_ p: SIMD3<Double>) -> Float {
            let q = v.voxel(p)
            let x0 = Int(floor(q.x)), y0 = Int(floor(q.y)), z0 = Int(floor(q.z))
            guard x0 >= 0, y0 >= 0, z0 >= 0, x0 + 1 < v.nx, y0 + 1 < v.ny, z0 + 1 < v.nz else { return -10 }
            let fx = Float(q.x - Double(x0)), fy = Float(q.y - Double(y0)), fz = Float(q.z - Double(z0))
            var acc: Float = 0
            for dz in 0 ... 1 { for dy in 0 ... 1 { for dx in 0 ... 1 {
                let w = (dx == 1 ? fx : 1 - fx) * (dy == 1 ? fy : 1 - fy) * (dz == 1 ? fz : 1 - fz)
                acc += w * cavity[v.index(x0 + dx, y0 + dy, z0 + dz)]
            } } }
            return acc
        }
        // Indent: cavity field swept upwards along each column (running maximum), so the walls are smooth
        // sub-voxel surfaces rather than a terraced binary mask.
        var indentField = [Float](repeating: -10, count: g.count)
        var indent = [UInt8](repeating: 0, count: g.count)
        for j in 0 ..< ny { for i in 0 ..< nx {
            var run: Float = -10
            for k in 0 ..< nz {
                run = max(run, cavityAt(point(i, j, k)))
                let idx = i + nx * (j + ny * k)
                indentField[idx] = run
                if run > 0 { indent[idx] = 1 }
            }
        } }
        var f = [Float](repeating: 0, count: g.count)
        let r = min(a, b)
        for k in 0 ..< nz { for j in 0 ..< ny { for i in 0 ..< nx {
            let p = point(i, j, k)
            let e = sqrt(pow((p.x - c.x) / a, 2) + pow((p.y - c.y) / b, 2))
            let oval = Float((1 - e) * r)
            let slab = Float(min(p.z - bottom, top - p.z))
            let idx = i + nx * (j + ny * k)
            f[idx] = min(min(oval, slab), -indentField[idx])
        } } }
        var mesh = Isosurface.extract(f, g, iso: 0, toPatient: { origin + $0 * h })
        MeshOps.keepLargestComponent(&mesh)
        MeshOps.taubinSmooth(&mesh, iterations: taubin)
        // How much of the indent's rim is open: share of the top face removed by the indent.
        var topCells = 0, open = 0
        let kTop = Int(((top - origin.z) / h).rounded(.down))
        for j in 0 ..< ny { for i in 0 ..< nx {
            let p = point(i, j, kTop)
            guard sqrt(pow((p.x - c.x) / a, 2) + pow((p.y - c.y) / b, 2)) < 1 else { continue }
            topCells += 1
            if indent[i + nx * (j + ny * kTop)] != 0 { open += 1 }
        } }
        log.append(String(format: "stand: indent opening covers %.0f %% of the top face", 100 * Double(open) / Double(max(1, topCells))))
        return Result(mesh: mesh, log: log)
    }
}
