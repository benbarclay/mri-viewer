import Foundation
import simd

/// The outer surface of the skull (cranium) from a T1 image, without the face.
///
/// On T1, cortical bone has almost no signal: it's the dark band between the bright scalp/fat/muscle and the
/// brain. The scalp is found by flooding inward from the skin through soft tissue (anything brighter than
/// bone) until that dark band stops the flood. Everything the flood didn't reach (bone, CSF, brain) is the
/// skull's solid outer envelope.
///
/// The flood can't enter the brain cavity's neighbourhood (`minBoneMM`), so a partial-volume gap in a thin
/// outer table makes the skull locally thinner, never open. The face is excluded by keeping only material
/// within `maxShellMM` of the brain cavity: that's the cranial vault and skull base, while the facial skeleton
/// (nose, maxilla, jaw), the eyes and all soft tissue lie further out.
public enum SkullShell {
    public struct Result {
        public var outerMask: [UInt8]        // solid skull envelope (bone + everything inside it)
        public var boneThreshold: Float
        public var log: [String]
    }

    public static func outerSkull(_ v: Volume, raw: [Float], headMask: [UInt8], cavity: [Float],
                                  airThreshold tAir: Float, boneFactor: Float = 1.5,
                                  maxScalpDepthMM: Float = 18, minBoneMM: Float = 1.5) -> Result {
        let g = Grid(v)
        var log: [String] = []
        // Light smoothing only: a 1–2 mm dark outer table must survive.
        let s = Filters.gaussian(raw, g, sigmaMM: 0.5)
        let tBone = tAir * boneFactor
        let depth = Filters.distanceSquared(headMask, g, to: 0, outsideIsTarget: true).map { $0.squareRoot() }

        var scalp = [UInt8](repeating: 0, count: g.count)
        var stack: [Int] = []
        let nx = g.nx, ny = g.ny, nz = g.nz, plane = nx * ny
        func open(_ i: Int) -> Bool {
            headMask[i] != 0 && s[i] >= tBone && depth[i] <= maxScalpDepthMM && cavity[i] < -minBoneMM
        }
        // Seeds: soft tissue at the skin (head voxels next to outside).
        let skin = Float(1.01 * max(g.sx, g.sy, g.sz)) // one voxel in from the outside, at any spacing
        for z in 0 ..< nz { for y in 0 ..< ny { for x in 0 ..< nx {
            let i = x + nx * (y + ny * z)
            guard headMask[i] != 0, depth[i] <= skin, open(i) else { continue }
            scalp[i] = 1; stack.append(i)
        } } }
        if ProcessInfo.processInfo.environment["MRI_SKULL_DEBUG"] != nil {
            var nh = 0, ns = 0, nb = 0, nc = 0
            for i in 0 ..< g.count where headMask[i] != 0 && depth[i] <= Float(1.01 * max(g.sx, g.sy, g.sz)) { ns += 1; if s[i] >= tBone { nb += 1 }; if cavity[i] < -minBoneMM { nc += 1 } }
            for i in 0 ..< g.count where headMask[i] != 0 { nh += 1 }
            let dmax = depth.max() ?? 0
            log.append("skull debug: head \(nh), skin-depth voxels \(ns), bright \(nb), outside guard \(nc), seeds \(stack.count), max depth \(dmax)")
        }
        var blocked = 0 // flood stopped by the cavity guard rather than by bone
        while let i = stack.popLast() {
            let x = i % nx, y = (i / nx) % ny, z = i / plane
            for (dx, dy, dz) in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)] {
                let a = x + dx, b = y + dy, c = z + dz
                guard a >= 0, b >= 0, c >= 0, a < nx, b < ny, c < nz else { continue }
                let j = a + nx * (b + ny * c)
                if scalp[j] != 0 { continue }
                if open(j) { scalp[j] = 1; stack.append(j) }
                else if headMask[j] != 0 && s[j] >= tBone && cavity[j] >= -minBoneMM { blocked += 1 }
            }
        }
        // Skull envelope: head minus scalp, the component holding the cavity, holes filled, spurs removed.
        var env = [UInt8](repeating: 0, count: g.count)
        for i in 0 ..< g.count where headMask[i] != 0 && scalp[i] == 0 { env[i] = 1 }
        for i in 0 ..< g.count where cavity[i] > 0 { env[i] = 1 }
        env = Filters.largestComponent(env, g)
        env = Filters.erode(Filters.dilate(env, g, radiusMM: 2), g, radiusMM: 2)   // close small dents
        env = Filters.dilate(Filters.erode(env, g, radiusMM: 1.5), g, radiusMM: 1.5) // drop thin spurs
        env = Filters.fillHoles(env, g)
        log.append(String(format: "skull: bone threshold %.1f (%.1f × air/tissue), scalp %.0f mL, envelope %.0f mL, flood stopped by cavity guard at %d faces",
                          tBone, boneFactor, Double(Filters.count(scalp)) * g.voxelVolume / 1000,
                          Double(Filters.count(env)) * g.voxelVolume / 1000, blocked))
        return Result(outerMask: env, boneThreshold: tBone, log: log)
    }

    /// Aggregate radial profile: median smoothed intensity (× air threshold) per 1 mm shell of distance
    /// from the cavity, over head voxels in the given height band. Numbers only — for tuning.
    public static func radialProfile(_ v: Volume, raw: [Float], headMask: [UInt8], cavity: [Float], airThreshold tAir: Float,
                                     zRange: ClosedRange<Double>, sigma: Double = 0.5) -> [(mm: Int, p25: Float, median: Float, p75: Float)] {
        let g = Grid(v)
        let s = Filters.gaussian(raw, g, sigmaMM: sigma)
        var bins = [[Float]](repeating: [], count: 25)
        for z in 0 ..< v.nz {
            let pz = v.patient(SIMD3(0, 0, Double(z))).z
            _ = pz
            for y in 0 ..< v.ny { for x in 0 ..< v.nx {
                let i = v.index(x, y, z)
                guard headMask[i] != 0, cavity[i] <= 0 else { continue }
                let p = v.patient(SIMD3(Double(x), Double(y), Double(z)))
                guard zRange.contains(p.z) else { continue }
                let b = Int(-cavity[i])
                if b < bins.count { bins[b].append(s[i] / tAir) }
            } }
        }
        return bins.enumerated().compactMap { k, a in
            guard a.count > 50 else { return nil }
            let q = a.sorted()
            return (k, q[q.count / 4], q[q.count / 2], q[q.count * 3 / 4])
        }
    }

    /// Per-ray tuning statistics (numbers only): rays from the brain centroid through the vault; each ray is
    /// sampled from the cavity surface to the skin. Prints the skin-aligned median profile and where along
    /// each ray the darkest point lies.
    public static func rayStats(_ v: Volume, raw: [Float], headMask: [UInt8], cavity: [Float], airThreshold tAir: Float,
                                minElevationDeg: Double) -> [String] {
        let g = Grid(v)
        let s = Filters.gaussian(raw, g, sigmaMM: 0.5)
        var c = SIMD3<Double>.zero, n = 0.0
        for z in Swift.stride(from: 0, to: v.nz, by: 2) { for y in Swift.stride(from: 0, to: v.ny, by: 2) { for x in Swift.stride(from: 0, to: v.nx, by: 2)
            where cavity[v.index(x, y, z)] > 0 { c += v.patient(SIMD3(Double(x), Double(y), Double(z))); n += 1 } } }
        c /= n
        func at(_ p: SIMD3<Double>, _ a: [Float]) -> Float? {
            let q = v.voxel(p); let x = Int(q.x.rounded()), y = Int(q.y.rounded()), z = Int(q.z.rounded())
            guard x >= 0, y >= 0, z >= 0, x < v.nx, y < v.ny, z < v.nz else { return nil }
            return a[v.index(x, y, z)]
        }
        func atM(_ p: SIMD3<Double>) -> UInt8? {
            let q = v.voxel(p); let x = Int(q.x.rounded()), y = Int(q.y.rounded()), z = Int(q.z.rounded())
            guard x >= 0, y >= 0, z >= 0, x < v.nx, y < v.ny, z < v.nz else { return nil }
            return headMask[v.index(x, y, z)]
        }
        var skinAligned = [[Float]](repeating: [], count: 30) // index = mm inward from skin
        var thick: [Double] = [], minFromSkin: [Double] = [], minVal: [Float] = []
        let N = 2000
        for i in 0 ..< N {
            let k = (Double(i) + 0.5) / Double(N), phi = acos(1 - 2 * k), th = Double.pi * (1 + sqrt(5)) * Double(i)
            let d = SIMD3(sin(phi) * cos(th), sin(phi) * sin(th), cos(phi))
            guard asin(d.z) * 180 / .pi >= minElevationDeg else { continue }
            // Find the cavity exit and the skin exit (last head voxel).
            var t = 0.0, tCav: Double?, tSkin: Double?
            while t < 150 {
                let p = c + d * t
                guard let cv = at(p, cavity), let m = atM(p) else { break }
                if tCav == nil && cv <= 0 { tCav = t }
                if tCav != nil && m == 0 { tSkin = t; break }
                t += 0.25
            }
            guard let a = tCav, let b = tSkin, b > a + 3 else { continue }
            thick.append(b - a)
            var best = Float.greatestFiniteMagnitude, bestT = a
            for k in 0 ..< 30 {
                let tt = b - Double(k) - 0.5
                if tt < a { break }
                if let x = at(c + d * tt, s) { skinAligned[k].append(x / tAir) }
            }
            var tt = a
            while tt < b - 1 { if let x = at(c + d * tt, s), x < best { best = x; bestT = tt }; tt += 0.25 }
            minFromSkin.append(b - bestT); minVal.append(best / tAir)
        }
        func q(_ a: [Double]) -> String { let s = a.sorted(); return s.isEmpty ? "-" : String(format: "%.1f / %.1f / %.1f", s[s.count / 4], s[s.count / 2], s[s.count * 3 / 4]) }
        var out = ["rays \(thick.count): cavity→skin thickness p25/med/p75 \(q(thick)) mm; darkest point depth from skin \(q(minFromSkin)) mm; darkest value ×air \(q(minVal.map(Double.init)))"]
        out.append("skin-aligned profile (mm inward from skin: p25 / median / p75 ×air):")
        for (k, a) in skinAligned.enumerated() where a.count > 30 {
            let s = a.sorted()
            out.append(String(format: "  %2d mm: %.2f / %.2f / %.2f  (n %d)", k, s[s.count / 4], s[s.count / 2], s[s.count * 3 / 4], a.count))
        }
        return out
    }

    /// Distribution of the envelope's distance from the cavity, measured at its outer surface within
    /// `maxShellMM` of the cavity (the part that's printed): bone + CSF thickness over the brain.
    public static func wallStats(envelope: [UInt8], cavity: [Float], _ g: Grid, maxShellMM: Float) -> (p5: Float, median: Float, p95: Float, n: Int) {
        var d: [Float] = []
        let nx = g.nx, ny = g.ny, nz = g.nz
        for z in 1 ..< nz - 1 { for y in 1 ..< ny - 1 { for x in 1 ..< nx - 1 {
            let i = x + nx * (y + ny * z)
            guard envelope[i] != 0, -cavity[i] < maxShellMM else { continue }
            let boundary = envelope[i - 1] == 0 || envelope[i + 1] == 0 || envelope[i - nx] == 0 || envelope[i + nx] == 0
                || envelope[i - nx * ny] == 0 || envelope[i + nx * ny] == 0
            if boundary { d.append(-cavity[i]) }
        } } }
        guard !d.isEmpty else { return (0, 0, 0, 0) }
        d.sort()
        return (d[d.count / 20], d[d.count / 2], d[d.count * 19 / 20], d.count)
    }
}
