/**
 * -------------------------------------------------------------
 * VECTOR COMPUTATION UTILITIES
 * -------------------------------------------------------------
 * Simple vector algebra helpers to keep geometric calculations 
 * clean and concise. Includes operations like addition, subtraction, 
 * dot product, cross product, rotation, and normalization.
 */ 
const V = {
    add: (a, b) => ({ x: a.x + b.x, y: a.y + b.y }),
    sub: (a, b) => ({ x: a.x - b.x, y: a.y - b.y }),
    scale: (v, s) => ({ x: v.x * s, y: v.y * s }),
    len: v => Math.sqrt(v.x * v.x + v.y * v.y),
    dist: (a, b) => V.len(V.sub(a, b)),
    norm: v => { const l = V.len(v); return l > 1e-12 ? { x: v.x / l, y: v.y / l } : { x: 0, y: 0 }; },
    perp: v => ({ x: -v.y, y: v.x }),
    dot: (a, b) => a.x * b.x + a.y * b.y,
    cross: (a, b) => a.x * b.y - a.y * b.x,
    rot: (v, a) => ({ x: v.x * Math.cos(a) - v.y * Math.sin(a), y: v.x * Math.sin(a) + v.y * Math.cos(a) }),
};

/**
 * -------------------------------------------------------------
 * GEOMETRY: CIRCLE-CIRCLE INTERSECTION (CCI)
 * -------------------------------------------------------------
 * Calculates the intersection points of two circles.
 * Used extensively to find joint locations (e.g. where the crank
 * arm meets the coupler arm, or coupler meets follower).
 * @param {Object} c1 - Center of first circle
 * @param {Number} r1 - Radius of first circle
 * @param {Object} c2 - Center of second circle
 * @param {Number} r2 - Radius of second circle
 * @returns {Array|null} Array of two intersection points, or null if no intersection
 */
function cci(c1, r1, c2, r2) {
    const d = V.dist(c1, c2);
    if (d > r1 + r2 + 1e-9 || d < Math.abs(r1 - r2) - 1e-9 || d < 1e-12) return null;
    const a = (r1 * r1 - r2 * r2 + d * d) / (2 * d);
    const hSq = r1 * r1 - a * a;
    const h = hSq > 0 ? Math.sqrt(hSq) : 0;
    const mx = c1.x + a * (c2.x - c1.x) / d;
    const my = c1.y + a * (c2.y - c1.y) / d;
    const dx = h * (c2.y - c1.y) / d;
    const dy = h * (c2.x - c1.x) / d;
    return [{ x: mx + dx, y: my - dy }, { x: mx - dx, y: my + dy }];
}

/**
 * -------------------------------------------------------------
 * GEOMETRY: PERPENDICULAR BISECTOR
 * -------------------------------------------------------------
 * Returns the midpoint and normalized directional vector of the
 * perpendicular bisector between two points. This is the core line
 * on which ground pivots (HR and HC) are constrained in PPR synthesis.
 * @param {Object} p1 - First point
 * @param {Object} p2 - Second point
 * @returns {Object} { mid, dir }
 */
function perpBisector(p1, p2) {
    const mid = { x: (p1.x + p2.x) / 2, y: (p1.y + p2.y) / 2 };
    const d = V.sub(p2, p1);
    const dir = V.norm(V.perp(d));
    return { mid, dir };
}

/**
 * -------------------------------------------------------------
 * GEOMETRY: CIRCUMCENTER
 * -------------------------------------------------------------
 * Calculates the circumcenter and circumradius of a triangle 
 * defined by three points. Used in PPR to find the follower 
 * ground pivot radius and attachment point by analyzing 3 
 * relative positions.
 */
function circumcenter(a, b, c) {
    const D = 2 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
    if (Math.abs(D) < 1e-9) return null;
    const ux = ((a.x * a.x + a.y * a.y) * (b.y - c.y) +
        (b.x * b.x + b.y * b.y) * (c.y - a.y) +
        (c.x * c.x + c.y * c.y) * (a.y - b.y)) / D;
    const uy = ((a.x * a.x + a.y * a.y) * (c.x - b.x) +
        (b.x * b.x + b.y * b.y) * (a.x - c.x) +
        (c.x * c.x + c.y * c.y) * (b.x - a.x)) / D;
    const center = { x: ux, y: uy };
    return { center, radius: V.dist(center, a) };
}

/**
 * -------------------------------------------------------------
 * KINEMATICS: RIGID TRANSFORM (INVERSION)
 * -------------------------------------------------------------
 * Computes the 2D rigid transformation (translation + rotation)
 * that maps a baseline vector (from1->from2) onto a target 
 * vector (to1->to2).
 * Used for "kinematic inversion", which holds the coupler stationary
 * to observe the relative motion of the ground pivots.
 */
function rigidXform(from1, from2, to1, to2) {
    const dFrom = V.sub(from2, from1);
    const dTo = V.sub(to2, to1);
    const angFrom = Math.atan2(dFrom.y, dFrom.x);
    const angTo = Math.atan2(dTo.y, dTo.x);
    const theta = angTo - angFrom;
    const forward = p => { const rel = V.sub(p, from1); return V.add(V.rot(rel, theta), to1); };
    const inverse = p => { const rel = V.sub(p, to1); return V.add(V.rot(rel, -theta), from1); };
    return { forward, inverse, theta };
}

/**
 * -------------------------------------------------------------
 * SYNTHESIS: POINT POSITION REDUCTION (PPR)
 * -------------------------------------------------------------
 * This is the core algorithmic engine of the application.
 * It synthesizes a four-bar linkage that passes through 4 precision
 * points (C1, C2, C3, C4) using the mathematical PPR method.
 * 
 * Algorithm flow:
 * 1. Select a reduction pair (e.g. C1 and C3).
 * 2. Constrain HR (Rocker ground pivot) on the bisector of the pair.
 * 3. Find candidate coupler attachment points B via circle intersections.
 * 4. Constrain HC (Crank ground pivot) on the bisector of inverse A points.
 * 5. Compute kinematic inversions to group the remaining points.
 * 6. Use circumcenter to solve for the exact ground pivot constraints.
 * 7. Rate candidate linkages by Grashof condition, angle separation, and precision error.
 *
 * @param {Array} C - Array of 4 precision points {x, y}
 * @param {Number} tHR - Parameter defining HR location on the bisector
 * @param {Number} R - Rocker construction radius
 * @param {Number} r - Coupler arm radius
 * @param {Number} tHC - Parameter defining HC location on the secondary bisector
 * @param {Number} pI - First reduction index
 * @param {Number} pJ - Second reduction index
 * @returns {Object} The best linkage parameters found, or errors.
 */
function synthesizePPR(C, tHR, R, r, tHC, pI = 0, pJ = 2) {
    const errors = [];
    const pbIJ = perpBisector(C[pI], C[pJ]);
    const HR = V.add(pbIJ.mid, V.scale(pbIJ.dir, tHR));

    const ptsI = cci(HR, R, C[pI], r);
    const ptsJ = cci(HR, R, C[pJ], r);

    if (!ptsI) { errors.push(`circle(HR,R) ∩ circle(C${pI+1},r) = ∅. Adjust R, r or tHR.`); return { errors, pb13: pbIJ, HR }; }
    if (!ptsJ) { errors.push(`circle(HR,R) ∩ circle(C${pJ+1},r) = ∅. Adjust R, r or tHR.`); return { errors, pb13: pbIJ, HR }; }

    const others = [0,1,2,3].filter(k => k !== pI && k !== pJ);
    const oA = others[0], oB = others[1];

    let bestResult = null;

    for (let iI = 0; iI < 2; iI++) {
        for (let iJ = 0; iJ < 2; iJ++) {
            const A_I = ptsI[iI], A_J = ptsJ[iJ];
            const pbA_IJ = perpBisector(A_I, A_J);
            const angleSep = Math.abs(V.cross(pbA_IJ.dir, pbIJ.dir));
            const HC = V.add(pbA_IJ.mid, V.scale(pbA_IJ.dir, tHC));
            const crankR = V.dist(HC, A_I);
            if (Math.abs(crankR - V.dist(HC, A_J)) > 1e-4) continue;

            const ptsOA = cci(HC, crankR, C[oA], r);
            const ptsOB = cci(HC, crankR, C[oB], r);
            if (!ptsOA || !ptsOB) continue;

            for (let ioA = 0; ioA < 2; ioA++) {
                for (let ioB = 0; ioB < 2; ioB++) {
                    const A_all = [];
                    A_all[pI] = A_I; A_all[pJ] = A_J;
                    A_all[oA] = ptsOA[ioA]; A_all[oB] = ptsOB[ioB];

                    const T = [];
                    for (let k = 0; k < 4; k++) T[k] = rigidXform(C[pI], A_I, C[k], A_all[k]);

                    const HR_inv = [0,1,2,3].map(k => T[k].inverse(HR));
                    const ccB = circumcenter(HR_inv[pI], HR_inv[oA], HR_inv[oB]);
                    if (!ccB) continue;

                    const B_ref = ccB.center, followerR = ccB.radius;
                    const errCircle = Math.abs(V.dist(B_ref, HR_inv[pJ]) - followerR);
                    const B = [0,1,2,3].map(k => T[k].forward(B_ref));

                    const couplerLen = V.dist(A_I, B_ref);
                    let cp = 0, cq = 0;
                    if (couplerLen > 1e-6) {
                        const dir0 = V.norm(V.sub(B_ref, A_I));
                        const prp0 = V.perp(dir0);
                        const rel = V.sub(C[pI], A_I);
                        cp = V.dot(rel, dir0);
                        cq = V.dot(rel, prp0);
                    }

                    let maxErr = 0;
                    for (let k = 0; k < 4; k++) {
                        const dir = V.norm(V.sub(B[k], A_all[k]));
                        const prp = V.perp(dir);
                        const Pk = { x: A_all[k].x + cp * dir.x + cq * prp.x, y: A_all[k].y + cp * dir.y + cq * prp.y };
                        maxErr = Math.max(maxErr, V.dist(Pk, C[k]));
                    }

                    const initTheta = Math.atan2(A_I.y - HC.y, A_I.x - HC.x);
                    const fkA = { x: HC.x + crankR * Math.cos(initTheta), y: HC.y + crankR * Math.sin(initTheta) };
                    const fkPts = cci(fkA, couplerLen, HR, followerR);
                    let bSign = 0;
                    if (fkPts) bSign = V.dist(fkPts[0], B[pI]) < V.dist(fkPts[1], B[pI]) ? 0 : 1;

                    const groundLen = V.dist(HC, HR);
                    const links = [crankR, couplerLen, followerR, groundLen].sort((a, b) => a - b);
                    const grashof = (links[0] + links[3] <= links[1] + links[2]) && groundLen > 1e-3;

                    const candidate = {
                        errors: [], pb13: pbIJ, pbA13: pbA_IJ, HR, HC,
                        A: A_all, B,
                        crankR, r, couplerLen, followerR, groundLen,
                        cp, cq, grashof, bSign, maxErr,
                        errCircle3: errCircle, angleSep, valid: true,
                        reductionPair: [pI, pJ]
                    };

                    if (!bestResult) { bestResult = candidate; }
                    else {
                        const curD = bestResult.angleSep > 0.1, newD = angleSep > 0.1;
                        const curV = bestResult.maxErr < 1, newV = maxErr < 1;
                        if (newV && newD && !(curV && curD)) bestResult = candidate;
                        else if (newV === curV && newD === curD) {
                            if (angleSep > bestResult.angleSep + 0.05 ||
                                (Math.abs(angleSep - bestResult.angleSep) < 0.05 && maxErr < bestResult.maxErr))
                                bestResult = candidate;
                        }
                    }
                }
            }
        }
    }

    if (!bestResult) {
        errors.push('No valid linkage found. Try adjusting R, r, tHR or tHC.');
        return { errors, pb13: pbIJ, HR };
    }
    return bestResult;
}

/**
 * -------------------------------------------------------------
 * GEOMETRY: LINE-LINE INTERSECTION
 * -------------------------------------------------------------
 * Finds the intersection of two lines, each defined by a point
 * and a normal vector. Used in 5-point synthesis to find HR
 * from two perpendicular bisectors.
 */
function lineIntersect(p1, n1, p2, n2) {
    const c1 = p1.x * n1.x + p1.y * n1.y;
    const c2 = p2.x * n2.x + p2.y * n2.y;
    const det = n1.x * n2.y - n2.x * n1.y;
    if (Math.abs(det) < 1e-6) return null; // Parallel lines
    return { x: (c1 * n2.y - c2 * n1.y) / det, y: (n1.x * c2 - n2.x * c1) / det };
}

/**
 * -------------------------------------------------------------
 * SYNTHESIS: 5-POINT POSITION REDUCTION (PPR)
 * -------------------------------------------------------------
 * Synthesizes a four-bar linkage that passes through 5 precision
 * points using the graphical PPR method from Prof. Saxena's lectures.
 *
 * Algorithm (3 Phases):
 *   Phase 1: HR = intersection of ⊥-bisector(C1,C5) ∩ ⊥-bisector(C2,C3)
 *   Phase 2: "Tracing paper" reduction → Golden Bisector
 *   Phase 3: HC on Golden Bisector, build linkage via inversion
 *
 * @param {Array} C - Array of 5 precision points {x, y}
 * @param {Number} crankLen - Crank link length
 * @param {Number} tHC - Parameter positioning HC along the Golden Bisector
 * @param {Number} thetaA - Initial crank angle for A1
 * @returns {Object} The linkage parameters, or errors.
 */
function synthesize5Point(C, crankLen, tHC, thetaA) {
    const errors = [];

    // ── PHASE 1: Find HR from bisector intersection ──
    // Perpendicular bisector of C1–C5
    const M15 = { x: (C[0].x + C[4].x) / 2, y: (C[0].y + C[4].y) / 2 };
    const n15 = { x: C[4].x - C[0].x, y: C[4].y - C[0].y };

    // Perpendicular bisector of C2–C3
    const M23 = { x: (C[1].x + C[2].x) / 2, y: (C[1].y + C[2].y) / 2 };
    const n23 = { x: C[2].x - C[1].x, y: C[2].y - C[1].y };

    const HR = lineIntersect(M15, n15, M23, n23);
    if (!HR) {
        errors.push('Bisectors of C₁C₅ and C₂C₃ are parallel. Adjust point positions.');
        return { errors, pb15: { mid: M15, dir: V.norm(V.perp(n15)) }, pb23: { mid: M23, dir: V.norm(V.perp(n23)) } };
    }

    // Store bisector info for rendering
    const pb15 = { mid: M15, dir: V.norm(V.perp(n15)) };
    const pb23 = { mid: M23, dir: V.norm(V.perp(n23)) };

    // ── PHASE 2: Tracing Paper Reduction ──
    // Bisector directions (perpendicular to segment direction = along bisector)
    const v15 = { x: -n15.y, y: n15.x };
    const v23 = { x: -n23.y, y: n23.x };

    // Beta = rotation angle to align c15 with c23 (the "spin")
    const beta = Math.atan2(v23.y, v23.x) - Math.atan2(v15.y, v15.x);

    // Rotate C2 back through the tracing paper rotation
    const C2_prime = V.add(HR, V.rot(V.sub(C[1], HR), -beta));

    // Angles of rays HR→C1 and HR→C2'
    const alpha1 = Math.atan2(C[0].y - HR.y, C[0].x - HR.x);
    const alpha2 = Math.atan2(C2_prime.y - HR.y, C2_prime.x - HR.x);

    // Golden Bisector angle (average of the two ray angles)
    const dx = Math.cos(alpha1) + Math.cos(alpha2);
    const dy = Math.sin(alpha1) + Math.sin(alpha2);
    const theta_GB = Math.atan2(dy, dx);

    // Store the Golden Bisector for rendering
    const goldenBisector = {
        mid: HR,
        dir: { x: Math.cos(theta_GB), y: Math.sin(theta_GB) }
    };

    // ── PHASE 3: Build the Linkage ──
    // HC slides along the Golden Bisector
    const HC = {
        x: HR.x + tHC * Math.cos(theta_GB),
        y: HR.y + tHC * Math.sin(theta_GB)
    };

    // A1 at the given crank angle
    const A1 = {
        x: HC.x + crankLen * Math.cos(thetaA),
        y: HC.y + crankLen * Math.sin(thetaA)
    };

    // Coupler arm length = distance C1 to A1
    const lenAC = V.dist(C[0], A1);
    if (lenAC < 1e-6) {
        errors.push('A₁ coincides with C₁. Adjust crank angle or crank length.');
        return { errors, HR, HC, pb15, pb23, goldenBisector };
    }

    // Find A2 and A4 via circle-circle intersection
    const A2_opts = cci(HC, crankLen, C[1], lenAC);
    const A4_opts = cci(HC, crankLen, C[3], lenAC);
    if (!A2_opts) { errors.push('No intersection for A₂. Adjust crank length or θ_A.'); return { errors, HR, HC, pb15, pb23, goldenBisector }; }
    if (!A4_opts) { errors.push('No intersection for A₄. Adjust crank length or θ_A.'); return { errors, HR, HC, pb15, pb23, goldenBisector }; }

    // Also find A3 (for verification / rendering)
    const A3_opts = cci(HC, crankLen, C[2], lenAC);

    // Try all branch combinations for A2, A4
    let bestResult = null;

    for (let iA2 = 0; iA2 < 2; iA2++) {
        for (let iA4 = 0; iA4 < 2; iA4++) {
            const A2 = A2_opts[iA2];
            const A4 = A4_opts[iA4];

            // Kinematic inversion to find B1
            const T2 = rigidXform(C[0], A1, C[1], A2);
            const T4 = rigidXform(C[0], A1, C[3], A4);

            const point2 = T2.inverse(HR);
            const point4 = T4.inverse(HR);

            // B1 = circumcenter of (HR, point2, point4)
            const ccB = circumcenter(HR, point2, point4);
            if (!ccB) continue;

            const B1 = ccB.center;
            const rockerLen = ccB.radius;
            const couplerLen = V.dist(A1, B1);

            // Coupler point offset (P is at C1 relative to coupler A1-B1)
            let cp = 0, cq = 0;
            if (couplerLen > 1e-6) {
                const dir0 = V.norm(V.sub(B1, A1));
                const prp0 = V.perp(dir0);
                const rel = V.sub(C[0], A1);
                cp = V.dot(rel, dir0);
                cq = V.dot(rel, prp0);
            }

            // Determine bSign by checking which FK branch matches B1 at the initial angle
            const initTheta = Math.atan2(A1.y - HC.y, A1.x - HC.x);

            // Sweep the FK coupler curve and find closest approach to each precision point
            // Try both bSign values and pick the better one
            for (let bSign = 0; bSign < 2; bSign++) {
                // Verify: does FK at initTheta reproduce C1?
                const fk1 = fkForward(HC, HR, crankLen, couplerLen, rockerLen, cp, cq, initTheta, bSign);
                if (!fk1 || V.dist(fk1.P, C[0]) > 2) continue; // This bSign doesn't match position 1

                let closestDist = [Infinity, Infinity, Infinity, Infinity, Infinity];
                closestDist[0] = fk1 ? V.dist(fk1.P, C[0]) : Infinity;

                // Sweep 720 angles to find closest approach to each Ci
                const N = 720;
                for (let i = 0; i <= N; i++) {
                    const th = (i / N) * 2 * Math.PI;
                    const fk = fkForward(HC, HR, crankLen, couplerLen, rockerLen, cp, cq, th, bSign);
                    if (!fk) continue;
                    for (let k = 0; k < 5; k++) {
                        const d = V.dist(fk.P, C[k]);
                        if (d < closestDist[k]) closestDist[k] = d;
                    }
                }

                const maxErr = Math.max(...closestDist);
                const passCount = closestDist.filter(d => d < 2).length;

                // Build A and B arrays for rendering
                const A_all = [A1, A2, null, A4, null];
                const B_all = [B1, T2.forward(B1), null, T4.forward(B1), null];

                // Find A3, A5 and their B counterparts
                for (const k of [2, 4]) {
                    const Ak_opts = cci(HC, crankLen, C[k], lenAC);
                    if (!Ak_opts) continue;
                    let bestE = Infinity;
                    for (let ib = 0; ib < 2; ib++) {
                        const Ak = Ak_opts[ib];
                        const Tk = rigidXform(C[0], A1, C[k], Ak);
                        const Bk = Tk.forward(B1);
                        // Verify via FK at the corresponding crank angle
                        const thk = Math.atan2(Ak.y - HC.y, Ak.x - HC.x);
                        const fkk = fkForward(HC, HR, crankLen, couplerLen, rockerLen, cp, cq, thk, bSign);
                        const e = fkk ? V.dist(fkk.P, C[k]) : Infinity;
                        if (e < bestE) {
                            bestE = e;
                            A_all[k] = Ak;
                            B_all[k] = Bk;
                        }
                    }
                }

                // Fill in any missing B values
                for (let k = 0; k < 5; k++) {
                    if (!B_all[k] && A_all[k]) {
                        const Tk = rigidXform(C[0], A1, C[k], A_all[k]);
                        B_all[k] = Tk.forward(B1);
                    }
                }

                // Grashof check
                const groundLen = V.dist(HC, HR);
                const links = [crankLen, couplerLen, rockerLen, groundLen].sort((a, b) => a - b);
                const grashof = (links[0] + links[3] <= links[1] + links[2]) && groundLen > 1e-3;

                const candidate = {
                    errors: [], HR, HC, pb15, pb23, goldenBisector,
                    A: A_all, B: B_all,
                    crankR: crankLen, r: lenAC, couplerLen, followerR: rockerLen, groundLen,
                    cp, cq, grashof, bSign, maxErr, passCount,
                    valid: true, mode5: true,
                    C2_prime, point2, point4,
                    label: `A2:${iA2} A4:${iA4} bs:${bSign}`
                };

                if (!bestResult || passCount > bestResult.passCount ||
                    (passCount === bestResult.passCount && maxErr < bestResult.maxErr)) {
                    bestResult = candidate;
                }
            }
        }
    }

    if (!bestResult) {
        errors.push('No valid 5-point linkage found. Adjust parameters.');
        return { errors, HR, HC, pb15, pb23, goldenBisector };
    }
    return bestResult;
}

/**
 * -------------------------------------------------------------
 * FORWARD KINEMATICS
 * -------------------------------------------------------------
 * Given a set of linkage parameters and a crank angle (theta), 
 * calculates the absolute positions of all joints (A, B) and the
 * coupler point P. Used for animation and evaluating crank limits.
 * @returns {Object|null} Node coordinates {A, B, P} or null if the linkage breaks
 */
function fkForward(HC, HR, crankR, couplerLen, followerR, cp, cq, theta, bSign) {
    const A = { x: HC.x + crankR * Math.cos(theta), y: HC.y + crankR * Math.sin(theta) };
    const pts = cci(A, couplerLen, HR, followerR);
    if (!pts) return null;
    const B = pts[bSign || 0];
    const dir = V.norm(V.sub(B, A));
    const prp = V.perp(dir);
    const P = { x: A.x + cp * dir.x + cq * prp.x, y: A.y + cp * dir.y + cq * prp.y };
    return { A, B, P };
}

/**
 * -------------------------------------------------------------
 * MAIN APPLICATION CONTROLLER
 * -------------------------------------------------------------
 * Manages the UI state, canvas rendering, user interaction, 
 * and animation loop. Connects the geometric engine (PPR) 
 * to the DOM.
 */
class App {
    constructor() {
        this.canvas = document.getElementById('canvas');
        this.ctx = this.canvas.getContext('2d');
        this.pts = [];
        this.result = null;
        this.allBranches = [];
        this.selectedBranch = 0;
        this.crankAngle = 0;
        this.animating = false;
        this.animId = null;
        this.animDir = 1;
        this.dragIdx = -1;
        this.hovIdx = -1;
        this.zoom = 1;
        this.panX = 0;
        this.panY = 0;
        this.isPanning = false;
        this.lastPan = null;
        this.showGrid = true;
        this.showConst = true;
        this.showCurve = true;
        this.showLabels = true;
        this.snapToGrid = false;
        this.showCrankPath = true;
        this.boldConstruction = false;
        this.mode = 4; // 4 or 5 point mode
        this.resize();
        window.addEventListener('resize', () => this.resize());
        this.bindEvents();
        this.updateCursor();
        this.render();
    }

    resize() {
        const r = this.canvas.parentElement.getBoundingClientRect();
        this.canvas.width = r.width * devicePixelRatio;
        this.canvas.height = r.height * devicePixelRatio;
        this.canvas.style.width = r.width + 'px';
        this.canvas.style.height = r.height + 'px';
        this.ctx.setTransform(devicePixelRatio, 0, 0, devicePixelRatio, 0, 0);
        this.W = r.width;
        this.H = r.height;
        this.render();
    }

    w2c(wx, wy) {
        return {
            x: wx * this.zoom + this.W / 2 + this.panX,
            y: -wy * this.zoom + this.H / 2 + this.panY
        };
    }

    c2w(cx, cy) {
        return {
            x: (cx - this.W / 2 - this.panX) / this.zoom,
            y: -(cy - this.H / 2 - this.panY) / this.zoom
        };
    }

    /**
     * Binds mouse, keyboard, and DOM element event listeners.
     */
    bindEvents() {
        this.canvas.addEventListener('mousedown', e => this.onDown(e));
        this.canvas.addEventListener('mousemove', e => this.onMove(e));
        this.canvas.addEventListener('mouseup', e => this.onUp(e));
        this.canvas.addEventListener('mouseleave', () => { this.hovIdx = -1; this.isPanning = false; this.updateCursor(); this.render(); });
        this.canvas.addEventListener('wheel', e => this.onWheel(e), { passive: false });

        document.getElementById('clearBtn').onclick = () => this.clearAll();
        document.getElementById('clearAllPtsBtn').onclick = () => this.clearAll();
        document.getElementById('fitBtn').onclick = () => this.fitToView();

        const up = () => { this.allBranches = []; this.updateSynthesis(); this.render(); };
        document.getElementById('tHRSlider').oninput = e => { document.getElementById('tHRVal').textContent = e.target.value; up(); };
        document.getElementById('RSlider').oninput = e => { document.getElementById('rVal').textContent = e.target.value; up(); };
        document.getElementById('rSmallSlider').oninput = e => { document.getElementById('rrVal').textContent = e.target.value; up(); };
        document.getElementById('tHCSlider').oninput = e => { document.getElementById('tHCVal').textContent = e.target.value; up(); };
        document.getElementById('reductionPair').onchange = () => up();

        // 5-point sliders
        const up5 = () => { this.allBranches = []; this.updateSynthesis(); this.render(); };
        document.getElementById('crankLenSlider').oninput = e => { document.getElementById('crankLenVal').textContent = e.target.value; up5(); };
        document.getElementById('tHC5Slider').oninput = e => { document.getElementById('tHC5Val').textContent = e.target.value; up5(); };
        document.getElementById('thetaASlider').oninput = e => { document.getElementById('thetaAVal').textContent = e.target.value + '°'; up5(); };

        // Mode toggle
        document.getElementById('mode4Btn').onclick = () => this.setMode(4);
        document.getElementById('mode5Btn').onclick = () => this.setMode(5);

        document.getElementById('playBtn').onclick = () => this.togglePlay();
        document.getElementById('resetAnimBtn').onclick = () => this.resetAnim();
        document.getElementById('speedSlider').oninput = e => { document.getElementById('speedValue').textContent = e.target.value; };
        document.getElementById('angleSlider').oninput = e => {
            this.crankAngle = parseFloat(e.target.value) * Math.PI / 180;
            document.getElementById('angleDisplay').textContent = e.target.value + '°';
            if (!this.animating) this.render();
        };

        document.getElementById('showGrid').onchange = e => { this.showGrid = e.target.checked; this.render(); };
        document.getElementById('showConstruction').onchange = e => { this.showConst = e.target.checked; this.render(); };
        document.getElementById('showCurve').onchange = e => { this.showCurve = e.target.checked; this.render(); };
        document.getElementById('showLabels').onchange = e => { this.showLabels = e.target.checked; this.render(); };
        document.getElementById('snapToGrid').onchange = e => { this.snapToGrid = e.target.checked; };
        document.getElementById('showCrankPath').onchange = e => { this.showCrankPath = e.target.checked; this.render(); };
        document.getElementById('boldConstruction').onchange = e => { this.boldConstruction = e.target.checked; this.render(); };

        // Keyboard shortcuts
        document.addEventListener('keydown', e => {
            if (e.target.tagName === 'INPUT' || e.target.tagName === 'TEXTAREA') return;
            switch (e.key) {
                case ' ': e.preventDefault(); this.togglePlay(); break;
                case 'f': case 'F': this.fitToView(); break;
                case 'Delete': case 'Backspace': this.clearAll(); break;
            }
        });
    }

    /**
     * Switch between 4-point and 5-point synthesis modes.
     */
    setMode(m) {
        if (this.mode === m) return;
        this.mode = m;
        this.clearAll();
        const maxPts = m === 5 ? 5 : 4;
        document.getElementById('mode4Btn').classList.toggle('active', m === 4);
        document.getElementById('mode5Btn').classList.toggle('active', m === 5);
        document.getElementById('titleLabel').textContent = m === 5 ? '5 Point Coupler' : '4 Point Coupler';
        document.getElementById('onboardingText').textContent = m === 5
            ? 'Click anywhere on the grid to place precision points C₁ through C₅.'
            : 'Click anywhere on the grid to place precision points C₁ through C₄.';
        this.updatePointsUI();
    }

    cpos(e) {
        const r = this.canvas.getBoundingClientRect();
        return { x: e.clientX - r.left, y: e.clientY - r.top };
    }

    onWheel(e) {
        e.preventDefault();
        const cp = this.cpos(e);
        const wp = this.c2w(cp.x, cp.y);
        // Smooth zoom with smaller steps
        const delta = -e.deltaY;
        const factor = 1 + Math.sign(delta) * 0.08;
        const newZoom = Math.max(0.05, Math.min(20, this.zoom * factor));
        this.panX = cp.x - wp.x * newZoom - this.W / 2;
        this.panY = cp.y + wp.y * newZoom - this.H / 2;
        this.zoom = newZoom;
        this.updateZoomDisplay();
        this.render();
    }

    updateZoomDisplay() {
        document.getElementById('zoomDisplay').textContent = `${(this.zoom * 100).toFixed(0)}%`;
    }

    fitToView() {
        if (this.pts.length === 0) {
            this.zoom = 1; this.panX = 0; this.panY = 0;
        } else {
            let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
            const allPts = [...this.pts];
            if (this.result && this.result.HR) allPts.push(this.result.HR);
            if (this.result && this.result.HC) allPts.push(this.result.HC);
            for (const p of allPts) {
                minX = Math.min(minX, p.x); maxX = Math.max(maxX, p.x);
                minY = Math.min(minY, p.y); maxY = Math.max(maxY, p.y);
            }
            const pad = 80;
            const rangeX = maxX - minX + pad * 2;
            const rangeY = maxY - minY + pad * 2;
            this.zoom = Math.min(this.W / rangeX, this.H / rangeY, 3);
            const cx = (minX + maxX) / 2, cy = (minY + maxY) / 2;
            this.panX = -cx * this.zoom;
            this.panY = cy * this.zoom;
        }
        this.updateZoomDisplay();
        this.render();
    }

    snapPoint(wp) {
        if (!this.snapToGrid) return { x: Math.round(wp.x), y: Math.round(wp.y) };
        // Snap to nearest grid unit (50)
        const gs = 50;
        return { x: Math.round(wp.x / gs) * gs, y: Math.round(wp.y / gs) * gs };
    }

    updateCursor() {
        const maxPts = this.mode === 5 ? 5 : 4;
        this.canvas.classList.remove('cursor-grab', 'cursor-grabbing', 'cursor-crosshair');
        if (this.isPanning || this.dragIdx >= 0) {
            this.canvas.classList.add('cursor-grabbing');
        } else if (this.hovIdx >= 0) {
            this.canvas.classList.add('cursor-grab');
        } else if (this.pts.length >= maxPts) {
            this.canvas.classList.add('cursor-grab');
        } else {
            this.canvas.classList.add('cursor-crosshair');
        }
    }

    onDown(e) {
        const cp = this.cpos(e);
        const wp = this.c2w(cp.x, cp.y);

        if (e.button === 1 || e.button === 2) {
            e.preventDefault();
            this.isPanning = true;
            this.lastPan = { x: e.clientX, y: e.clientY };
            this.updateCursor();
            return;
        }

        for (let i = 0; i < this.pts.length; i++) {
            const pp = this.w2c(this.pts[i].x, this.pts[i].y);
            if (Math.hypot(pp.x - cp.x, pp.y - cp.y) < 14) {
                this.dragIdx = i;
                this.updateCursor();
                return;
            }
        }

        // If max points already placed, left-click pans
        const maxPts = this.mode === 5 ? 5 : 4;
        if (this.pts.length >= maxPts) {
            this.isPanning = true;
            this.lastPan = { x: e.clientX, y: e.clientY };
            this.updateCursor();
            return;
        }

        if (this.pts.length < maxPts) {
            const sp = this.snapPoint(wp);
            this.pts.push(sp);
            const ob = document.getElementById('onboarding');
            if (ob) ob.classList.add('hidden');
            this.onPointsChanged();
            this.updateCursor();
        }
    }

    onMove(e) {
        const cp = this.cpos(e);
        const wp = this.c2w(cp.x, cp.y);
        document.getElementById('coordDisplay').textContent = `x: ${Math.round(wp.x)}  y: ${Math.round(wp.y)}`;

        if (this.isPanning) {
            this.panX += e.clientX - this.lastPan.x;
            this.panY += e.clientY - this.lastPan.y;
            this.lastPan = { x: e.clientX, y: e.clientY };
            this.render();
            return;
        }

        if (this.dragIdx >= 0) {
            const sp = this.snapPoint(wp);
            this.pts[this.dragIdx] = sp;
            this.allBranches = [];
            this.onPointsChanged();
            return;
        }

        let h = -1;
        for (let i = 0; i < this.pts.length; i++) {
            const pp = this.w2c(this.pts[i].x, this.pts[i].y);
            if (Math.hypot(pp.x - cp.x, pp.y - cp.y) < 14) { h = i; break; }
        }
        if (h !== this.hovIdx) {
            this.hovIdx = h;
            this.updateCursor();
            this.render();
        }
    }

    onUp(e) {
        this.dragIdx = -1;
        this.isPanning = false;
        this.lastPan = null;
        this.updateCursor();
    }

    /**
     * Called whenever points are added, moved, or removed.
     * Triggers UI updates and re-runs synthesis when enough points exist.
     */
    onPointsChanged() {
        this.updatePointsUI();
        const maxPts = this.mode === 5 ? 5 : 4;
        if (this.pts.length >= maxPts) {
            if (this.mode === 5) {
                document.getElementById('designPanel').style.display = 'none';
                document.getElementById('designPanel5').style.display = 'block';
            } else {
                document.getElementById('designPanel').style.display = 'block';
                document.getElementById('designPanel5').style.display = 'none';
            }
            document.getElementById('designEmpty').style.display = 'none';
            document.getElementById('statusPanel').style.display = 'block';
            this.autoSetSliders();
            this.updateSynthesis();
        } else {
            document.getElementById('designPanel').style.display = 'none';
            document.getElementById('designPanel5').style.display = 'none';
            document.getElementById('designEmpty').style.display = '';
            document.getElementById('statusPanel').style.display = 'none';
            document.getElementById('animBar').style.display = 'none';
            document.getElementById('branchPanel').style.display = 'none';
            this.result = null;
            this.allBranches = [];
        }
        this.render();
    }

    autoSetSliders() {
        const n = this.pts.length;
        const cx = this.pts.reduce((s, p) => s + p.x, 0) / n;
        const cy = this.pts.reduce((s, p) => s + p.y, 0) / n;
        const spread = Math.max(...this.pts.map(p => V.dist(p, { x: cx, y: cy })), 30);
        const r4 = Math.round(spread * 4);
        const r6 = Math.round(spread * 6);

        if (this.mode === 5) {
            // 5-point: auto-search the parameter space
            const sCL = document.getElementById('crankLenSlider');
            const sHC5 = document.getElementById('tHC5Slider');
            const sTA = document.getElementById('thetaASlider');
            sCL.min = 10; sCL.max = r6;
            sHC5.min = -r6; sHC5.max = r6;

            // Grid search for best starting parameters
            let bestErr = Infinity, bestCL = spread * 1.5, bestHC = spread, bestTA = 45;
            const clVals = [spread * 0.8, spread * 1.2, spread * 1.8, spread * 2.5];
            const hcVals = [-spread * 2, -spread, -spread * 0.5, spread * 0.5, spread, spread * 1.5, spread * 2];
            const taVals = [0, 45, 90, 135, 180, 225, 270, 315];

            for (const cl of clVals) {
                for (const hc of hcVals) {
                    for (const ta of taVals) {
                        const res = synthesize5Point(this.pts, cl, hc, ta * Math.PI / 180);
                        if (res.errors && res.errors.length > 0) continue;
                        if (res.maxErr < bestErr) {
                            bestErr = res.maxErr;
                            bestCL = cl; bestHC = hc; bestTA = ta;
                        }
                    }
                }
            }

            sCL.value = Math.round(bestCL);
            sHC5.value = Math.round(bestHC);
            sTA.value = Math.round(bestTA);
            document.getElementById('crankLenVal').textContent = sCL.value;
            document.getElementById('tHC5Val').textContent = sHC5.value;
            document.getElementById('thetaAVal').textContent = sTA.value + '°';
        } else {
            // 4-point sliders
            const sHR = document.getElementById('tHRSlider');
            sHR.min = -r4; sHR.max = r4;
            if (parseFloat(sHR.value) === 0) sHR.value = Math.round(-spread * 0.8);
            document.getElementById('tHRVal').textContent = sHR.value;

            const sR = document.getElementById('RSlider');
            sR.min = 10; sR.max = r6;
            if (parseFloat(sR.value) === 100) sR.value = Math.round(spread * 1.5);
            document.getElementById('rVal').textContent = sR.value;

            const sr = document.getElementById('rSmallSlider');
            sr.min = 10; sr.max = r6;
            if (parseFloat(sr.value) === 80) sr.value = Math.round(spread * 1.2);
            document.getElementById('rrVal').textContent = sr.value;

            const sHC = document.getElementById('tHCSlider');
            sHC.min = -r4; sHC.max = r4;
            if (parseFloat(sHC.value) === 0) sHC.value = Math.round(spread * 0.5);
            document.getElementById('tHCVal').textContent = sHC.value;
        }
    }

    /**
     * Core trigger for synthesis. Pulls parameters from UI sliders,
     * calls synthesizePPR, and handles the output (success vs error rendering).
     */
    updateSynthesis() {
        const maxPts = this.mode === 5 ? 5 : 4;
        if (this.pts.length < maxPts) return;

        if (this.mode === 5) {
            // 5-point synthesis
            const crankLen = parseFloat(document.getElementById('crankLenSlider').value);
            const tHC = parseFloat(document.getElementById('tHC5Slider').value);
            const thetaA = parseFloat(document.getElementById('thetaASlider').value) * Math.PI / 180;
            this.result = synthesize5Point(this.pts, crankLen, tHC, thetaA);
        } else {
            // 4-point synthesis
            const tHR = parseFloat(document.getElementById('tHRSlider').value);
            const R = parseFloat(document.getElementById('RSlider').value);
            const r = parseFloat(document.getElementById('rSmallSlider').value);
            const tHC = parseFloat(document.getElementById('tHCSlider').value);
            const rpVal = document.getElementById('reductionPair').value.split(',').map(Number);
            const pI = rpVal[0], pJ = rpVal[1];

            if (this.allBranches.length === 0) {
                this.result = synthesizePPR(this.pts, tHR, R, r, tHC, pI, pJ);
                this.synthesizeAllBranches();
            } else if (!this.result) {
                this.result = synthesizePPR(this.pts, tHR, R, r, tHC, pI, pJ);
            }
        }

        this._crankLimits = null;

        const sm = document.getElementById('statusMsg');
        const li = document.getElementById('linkageInfo');

        if (this.result.errors && this.result.errors.length > 0) {
            sm.className = 'synth-msg synth-error';
            sm.textContent = '⚠ ' + this.result.errors[0];
            sm.style.display = 'block';
            li.style.display = 'none';
            document.getElementById('animPanel').style.display = 'none';
        } else {
            const res = this.result;
            sm.className = 'synth-msg synth-success';
            const nPts = this.mode === 5 ? 5 : 4;
            const errStr = res.maxErr < 0.5
                ? `✓ Passes all ${nPts} precision points!`
                : `⚠ Max error: ${res.maxErr.toFixed(2)} px`;
            const mechType = res.grashof ? 'Grashof' : 'Rocker-Rocker';
            sm.textContent = errStr + ` (${mechType})`;
            sm.style.display = 'block';
            li.style.display = 'block';
            li.innerHTML = `
                <h3>Link Lengths</h3>
                <div class="param-row"><span class="param-label">Crank</span><span class="param-value">${res.crankR.toFixed(1)}</span></div>
                <div class="param-row"><span class="param-label">Coupler</span><span class="param-value">${res.couplerLen.toFixed(1)}</span></div>
                <div class="param-row"><span class="param-label">Follower</span><span class="param-value">${res.followerR.toFixed(1)}</span></div>
                <div class="param-row"><span class="param-label">Ground</span><span class="param-value">${res.groundLen.toFixed(1)}</span></div>
                <h3 style="margin-top:4px">Pivots</h3>
                <div class="param-row"><span class="param-label">H<sub>C</sub> (crank)</span><span class="param-value">(${res.HC.x.toFixed(0)}, ${res.HC.y.toFixed(0)})</span></div>
                <div class="param-row"><span class="param-label">H<sub>R</sub> (rocker)</span><span class="param-value">(${res.HR.x.toFixed(0)}, ${res.HR.y.toFixed(0)})</span></div>`;
            document.getElementById('animBar').style.display = 'block';
            this.crankAngle = Math.atan2(res.A[0].y - res.HC.y, res.A[0].x - res.HC.x);
            const deg = ((this.crankAngle * 180 / Math.PI) % 360 + 360) % 360;
            document.getElementById('angleSlider').value = deg;
            document.getElementById('angleDisplay').textContent = Math.round(deg) + '°';
        }
    }

    updatePointsUI() {
        const list = document.getElementById('pointsList');
        const colors = ['#89b4fa', '#cba6f7', '#f38ba8', '#a6e3a1', '#f9e2af'];
        const maxPts = this.mode === 5 ? 5 : 4;
        list.innerHTML = this.pts.map((p, i) => `
            <div class="point-item">
                <div class="point-dot" style="background:${colors[i]};box-shadow:0 0 6px ${colors[i]}44"></div>
                <span class="point-label">C${i + 1}</span>
                <div class="point-coords">
                    <input class="point-coord-input" type="number" value="${p.x}" data-idx="${i}" data-axis="x">
                    <input class="point-coord-input" type="number" value="${p.y}" data-idx="${i}" data-axis="y">
                </div>
                <button class="point-delete" data-idx="${i}">✕</button>
            </div>`).join('');

        list.querySelectorAll('.point-coord-input').forEach(inp => {
            inp.addEventListener('change', e => {
                this.pts[parseInt(e.target.dataset.idx)][e.target.dataset.axis] = parseFloat(e.target.value) || 0;
                this.onPointsChanged();
            });
        });
        list.querySelectorAll('.point-delete').forEach(btn => {
            btn.addEventListener('click', e => {
                this.pts.splice(parseInt(e.target.dataset.idx), 1);
                this.result = null;
                this.onPointsChanged();
            });
        });

        document.getElementById('pointCount').textContent = `${this.pts.length} / ${maxPts}`;
        document.getElementById('pointHint').style.display = this.pts.length >= maxPts ? 'none' : '';
    }

    clearAll() {
        this.pts = [];
        this.result = null;
        this.allBranches = [];
        this.selectedBranch = 0;
        this.animating = false;
        if (this.animId) cancelAnimationFrame(this.animId);
        document.getElementById('designPanel').style.display = 'none';
        document.getElementById('designPanel5').style.display = 'none';
        document.getElementById('designEmpty').style.display = '';
        document.getElementById('statusPanel').style.display = 'none';
        document.getElementById('animBar').style.display = 'none';
        document.getElementById('branchPanel').style.display = 'none';
        document.getElementById('tHRSlider').value = 0; document.getElementById('tHRVal').textContent = '0';
        document.getElementById('RSlider').value = 100; document.getElementById('rVal').textContent = '100';
        document.getElementById('rSmallSlider').value = 80; document.getElementById('rrVal').textContent = '80';
        document.getElementById('tHCSlider').value = 0; document.getElementById('tHCVal').textContent = '0';
        document.getElementById('crankLenSlider').value = 100; document.getElementById('crankLenVal').textContent = '100';
        document.getElementById('tHC5Slider').value = 100; document.getElementById('tHC5Val').textContent = '100';
        document.getElementById('thetaASlider').value = 45; document.getElementById('thetaAVal').textContent = '45°';
        const ob = document.getElementById('onboarding');
        if (ob) ob.classList.remove('hidden');
        this.updatePointsUI();
        this.updateCursor();
        this.render();
    }

    togglePlay() {
        if (this.animating) {
            this.animating = false;
            document.getElementById('playBtn').textContent = '▶ Play';
            if (this.animId) cancelAnimationFrame(this.animId);
        } else {
            this.animating = true;
            document.getElementById('playBtn').textContent = '⏸ Pause';
            this.lastT = performance.now();
            this.animate();
        }
    }

    resetAnim() {
        this.animating = false;
        if (this.animId) cancelAnimationFrame(this.animId);
        document.getElementById('playBtn').textContent = '▶ Play';
        if (this.result && this.result.valid) {
            this.crankAngle = Math.atan2(this.result.A[0].y - this.result.HC.y, this.result.A[0].x - this.result.HC.x);
        } else this.crankAngle = 0;
        const deg = ((this.crankAngle * 180 / Math.PI) % 360 + 360) % 360;
        document.getElementById('angleSlider').value = deg;
        document.getElementById('angleDisplay').textContent = Math.round(deg) + '°';
        this.render();
    }

    /**
     * computeCrankLimits
     * Computes the absolute minimum and maximum crank angle boundaries
     * for a non-Grashof (rocker-rocker) linkage. It scans the entire 360
     * degrees to find the contiguous valid segment containing the initial angle.
     */
    computeCrankLimits() {
        const res = this.result;
        if (!res || !res.valid) return null;
        const { HC, HR, crankR, couplerLen, followerR } = res;
        const N = 3600;
        const step = (2 * Math.PI) / N;
        // Build array of valid/invalid flags
        const valid = [];
        for (let i = 0; i < N; i++) {
            const th = i * step;
            const fk = fkForward(HC, HR, crankR, couplerLen, followerR, res.cp, res.cq, th, res.bSign);
            valid.push(!!fk);
        }
        // Find contiguous segments of valid angles
        const segments = [];
        let seg = null;
        for (let i = 0; i < N; i++) {
            if (valid[i]) {
                if (!seg) seg = { start: i, end: i };
                else seg.end = i;
            } else {
                if (seg) { segments.push(seg); seg = null; }
            }
        }
        if (seg) segments.push(seg);
        // Check if first and last segments wrap around and should merge
        if (segments.length >= 2 && valid[0] && valid[N - 1]) {
            segments[0].start = segments[segments.length - 1].start - N;
            segments.pop();
        }
        if (segments.length === 0) return null;
        // Find which segment contains the initial crank angle
        const initAngle = Math.atan2(res.A[0].y - HC.y, res.A[0].x - HC.x);
        const initIdx = Math.round(((initAngle % (2 * Math.PI) + 2 * Math.PI) % (2 * Math.PI)) / step);
        let bestSeg = segments[0];
        for (const s of segments) {
            const si = s.start < 0 ? s.start + N : s.start;
            const ei = s.end;
            if ((si <= initIdx && initIdx <= ei) || (s.start < 0 && (initIdx >= si || initIdx <= ei))) {
                bestSeg = s;
                break;
            }
        }
        return { min: bestSeg.start * step, max: bestSeg.end * step };
    }

    /**
     * The master animation loop.
     * Uses requestAnimationFrame to step the crank angle forward (or backward
     * if it hits a rocker-rocker limit), then triggers a re-render.
     */
    animate() {
        if (!this.animating) return;
        const now = performance.now();
        const dt = (now - this.lastT) / 1000;
        this.lastT = now;
        const spd = parseInt(document.getElementById('speedSlider').value) / 30;
        const res = this.result;

        if (res && res.valid && !res.grashof) {
            // Rocker-rocker: oscillate between extremes
            if (!this._crankLimits) this._crankLimits = this.computeCrankLimits();
            const lim = this._crankLimits;
            if (lim) {
                this.crankAngle += this.animDir * spd * dt * 2;
                if (this.crankAngle >= lim.max) { this.crankAngle = lim.max; this.animDir = -1; }
                if (this.crankAngle <= lim.min) { this.crankAngle = lim.min; this.animDir = 1; }
            }
        } else {
            // Grashof: full rotation
            this.crankAngle += spd * dt * 2;
            if (this.crankAngle > 2 * Math.PI) this.crankAngle -= 2 * Math.PI;
        }

        const deg = ((this.crankAngle * 180 / Math.PI) % 360 + 360) % 360;
        document.getElementById('angleSlider').value = deg;
        document.getElementById('angleDisplay').textContent = Math.round(deg) + '°';
        this.render();
        this.animId = requestAnimationFrame(() => this.animate());
    }

    /**
     * -------------------------------------------------------------
     * RENDERING ENGINE
     * -------------------------------------------------------------
     * The main draw call. Clears the canvas, draws the background gradient,
     * and sequentially layers the grid, construction lines, coupler curve,
     * linkage nodes/arms, and precision points on top.
     */
    render() {
        const ctx = this.ctx, W = this.W, H = this.H;
        ctx.clearRect(0, 0, W, H);
        const bgGrad = ctx.createLinearGradient(0, 0, 0, H);
        bgGrad.addColorStop(0, '#11111b');
        bgGrad.addColorStop(1, '#0e0e16');
        ctx.fillStyle = bgGrad;
        ctx.fillRect(0, 0, W, H);

        if (this.showGrid) this.drawGrid();
        if (this.result && this.showConst) this.drawConstruction();
        if (this.result && this.result.valid && this.showCrankPath) this.drawCrankPath();
        if (this.result && this.result.valid && this.showCurve) this.drawCouplerCurve();
        if (this.result && this.result.valid) this.drawLinkage();
        this.drawPrecisionPoints();
    }

    drawGrid() {
        const ctx = this.ctx, W = this.W, H = this.H;
        let gs = 50 * this.zoom;
        while (gs < 25) gs *= 2;
        while (gs > 100) gs /= 2;

        const ox = this.W / 2 + this.panX;
        const oy = this.H / 2 + this.panY;

        ctx.strokeStyle = 'rgba(69, 71, 90, 0.4)';
        ctx.lineWidth = 0.5;
        for (let x = ox % gs; x < W; x += gs) { ctx.beginPath(); ctx.moveTo(x, 0); ctx.lineTo(x, H); ctx.stroke(); }
        for (let y = oy % gs; y < H; y += gs) { ctx.beginPath(); ctx.moveTo(0, y); ctx.lineTo(W, y); ctx.stroke(); }

        // Axes
        ctx.strokeStyle = 'rgba(108, 112, 134, 0.4)';
        ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(0, oy); ctx.lineTo(W, oy); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(ox, 0); ctx.lineTo(ox, H); ctx.stroke();

        if (this.showLabels) {
            const gs2 = gs * 2;
            ctx.fillStyle = 'rgba(108, 112, 134, 0.5)';
            ctx.font = '9px JetBrains Mono, monospace';
            ctx.textAlign = 'center';
            for (let x = ox % gs2; x < W; x += gs2) {
                const v = Math.round((x - ox) / this.zoom);
                if (!v) continue;
                ctx.fillText(v, x, oy + 12);
            }
            ctx.textAlign = 'right';
            for (let y = oy % gs2; y < H; y += gs2) {
                const v = Math.round((oy - y) / this.zoom);
                if (!v) continue;
                ctx.fillText(v, ox - 5, y + 3);
            }
        }
    }

    drawConstruction() {
        const ctx = this.ctx, res = this.result;
        if (!res) return;
        ctx.save();
        const bold = this.boldConstruction;

        const drawBisector = (pb, color, boldColor, label) => {
            const ext = 4000;
            const p1 = V.add(pb.mid, V.scale(pb.dir, -ext));
            const p2 = V.add(pb.mid, V.scale(pb.dir, ext));
            const cp1 = this.w2c(p1.x, p1.y);
            const cp2 = this.w2c(p2.x, p2.y);
            ctx.setLineDash([6, 4]);
            ctx.strokeStyle = bold ? boldColor : color;
            ctx.lineWidth = bold ? 2 : 1;
            ctx.beginPath(); ctx.moveTo(cp1.x, cp1.y); ctx.lineTo(cp2.x, cp2.y); ctx.stroke();
            ctx.setLineDash([]);
            if (this.showLabels) {
                ctx.fillStyle = bold ? boldColor : color;
                ctx.font = '10px Inter, sans-serif';
                ctx.textAlign = 'left';
                const lp = this.w2c(pb.mid.x + 8, pb.mid.y + 8);
                ctx.fillText(label, lp.x, lp.y);
            }
        };

        // Draw bisector lines (mode-dependent)
        if (this.mode === 5) {
            // 5-point mode: c₁₅, c₂₃, and Golden Bisector
            if (res.pb15) drawBisector(res.pb15, 'rgba(249, 226, 175, 0.3)', 'rgba(249, 226, 175, 0.75)', 'c₁₅');
            if (res.pb23) drawBisector(res.pb23, 'rgba(148, 226, 213, 0.3)', 'rgba(148, 226, 213, 0.75)', 'c₂₃');
            if (res.goldenBisector) {
                // Golden Bisector in a distinctive gold color
                const gb = res.goldenBisector;
                const ext = 4000;
                const gp1 = V.add(gb.mid, V.scale(gb.dir, -ext));
                const gp2 = V.add(gb.mid, V.scale(gb.dir, ext));
                const gc1 = this.w2c(gp1.x, gp1.y);
                const gc2 = this.w2c(gp2.x, gp2.y);
                ctx.setLineDash([10, 4]);
                ctx.strokeStyle = bold ? 'rgba(250, 179, 135, 0.8)' : 'rgba(250, 179, 135, 0.4)';
                ctx.lineWidth = bold ? 2.5 : 1.5;
                ctx.beginPath(); ctx.moveTo(gc1.x, gc1.y); ctx.lineTo(gc2.x, gc2.y); ctx.stroke();
                ctx.setLineDash([]);
                if (this.showLabels) {
                    ctx.fillStyle = bold ? 'rgba(250, 179, 135, 0.9)' : 'rgba(250, 179, 135, 0.6)';
                    ctx.font = 'bold 10px Inter, sans-serif';
                    ctx.textAlign = 'left';
                    const gbp = this.w2c(gb.mid.x + 12, gb.mid.y + 12);
                    ctx.fillText('Golden Bisector', gbp.x, gbp.y);
                }
            }
            // Draw C₂' (rotated C2) if available
            if (res.C2_prime) {
                const c2p = this.w2c(res.C2_prime.x, res.C2_prime.y);
                ctx.fillStyle = 'rgba(203, 166, 247, 0.5)';
                ctx.beginPath(); ctx.arc(c2p.x, c2p.y, 4, 0, Math.PI * 2); ctx.fill();
                ctx.strokeStyle = 'rgba(203, 166, 247, 0.3)'; ctx.lineWidth = 0.8; ctx.stroke();
                if (this.showLabels) {
                    ctx.fillStyle = 'rgba(203, 166, 247, 0.6)'; ctx.font = '9px Inter, sans-serif';
                    ctx.fillText("C₂'", c2p.x + 6, c2p.y - 5);
                }
            }
        } else {
            // 4-point mode: original bisectors
            if (res.pb13) drawBisector(res.pb13, 'rgba(249, 226, 175, 0.3)', 'rgba(249, 226, 175, 0.75)', 'c₁₃');
            if (res.pbA13) drawBisector(res.pbA13, 'rgba(137, 180, 250, 0.25)', 'rgba(137, 180, 250, 0.65)', 'a₁₃');
        }

        // HR (rocker ground pivot)
        if (res.HR) {
            const hr = this.w2c(res.HR.x, res.HR.y);
            this.drawGround(hr.x, hr.y, '#89b4fa');
            if (this.showLabels) {
                ctx.fillStyle = '#89b4fa'; ctx.font = 'bold 11px Inter, sans-serif'; ctx.textAlign = 'left';
                ctx.fillText('Hᴿ', hr.x + 12, hr.y + 4);
            }
        }

        // HC (crank ground pivot) + crank circle
        if (res.HC) {
            const hc = this.w2c(res.HC.x, res.HC.y);
            this.drawGround(hc.x, hc.y, '#f38ba8');
            if (this.showLabels) {
                ctx.fillStyle = '#f38ba8'; ctx.font = 'bold 11px Inter, sans-serif'; ctx.textAlign = 'left';
                ctx.fillText('Hc', hc.x + 12, hc.y + 4);
            }
            if (res.crankR) {
                ctx.strokeStyle = bold ? 'rgba(243, 139, 168, 0.35)' : 'rgba(243, 139, 168, 0.12)';
                ctx.lineWidth = bold ? 1.5 : 1;
                ctx.beginPath(); ctx.arc(hc.x, hc.y, res.crankR * this.zoom, 0, Math.PI * 2); ctx.stroke();
            }
        }

        // Follower circle
        if (res.HR && res.followerR) {
            const hr = this.w2c(res.HR.x, res.HR.y);
            ctx.strokeStyle = bold ? 'rgba(137, 180, 250, 0.35)' : 'rgba(137, 180, 250, 0.12)';
            ctx.lineWidth = bold ? 1.5 : 1;
            ctx.beginPath(); ctx.arc(hr.x, hr.y, res.followerR * this.zoom, 0, Math.PI * 2); ctx.stroke();
        }

        if (!res.A) { ctx.restore(); return; }

        // A points (crank-side)
        const aColors = ['#f38ba8', '#fab387', '#f9e2af', '#eba0ac', '#94e2d5'];
        res.A.forEach((a, i) => {
            if (!a) return;
            if (i >= this.pts.length) return;
            const ac = this.w2c(a.x, a.y);
            ctx.fillStyle = aColors[i];
            ctx.beginPath(); ctx.arc(ac.x, ac.y, bold ? 4.5 : 3.5, 0, Math.PI * 2); ctx.fill();
            ctx.strokeStyle = 'rgba(255,255,255,0.15)'; ctx.lineWidth = 0.8; ctx.stroke();
            // Dashed line Ci → Ai
            const cc = this.w2c(this.pts[i].x, this.pts[i].y);
            ctx.strokeStyle = aColors[i] + (bold ? '88' : '33'); ctx.lineWidth = bold ? 1.5 : 0.8; ctx.setLineDash([3, 3]);
            ctx.beginPath(); ctx.moveTo(cc.x, cc.y); ctx.lineTo(ac.x, ac.y); ctx.stroke();
            ctx.setLineDash([]);
            if (this.showLabels) {
                ctx.fillStyle = aColors[i]; ctx.font = 'bold 9px Inter, sans-serif';
                ctx.fillText(`A${i + 1}`, ac.x + 6, ac.y - 5);
            }
        });

        // B points (follower-side)
        if (res.B) {
            const bColors = ['#89b4fa', '#94e2d5', '#a6e3a1', '#74c7ec', '#cba6f7'];
            res.B.forEach((b, i) => {
                if (!b) return;
                const bc = this.w2c(b.x, b.y);
                ctx.fillStyle = bColors[i];
                ctx.beginPath(); ctx.arc(bc.x, bc.y, bold ? 4.5 : 3.5, 0, Math.PI * 2); ctx.fill();
                ctx.strokeStyle = 'rgba(255,255,255,0.15)'; ctx.lineWidth = 0.8; ctx.stroke();
                if (this.showLabels) {
                    ctx.fillStyle = bColors[i]; ctx.font = 'bold 9px Inter, sans-serif';
                    ctx.fillText(`B${i + 1}`, bc.x + 6, bc.y + 12);
                }
            });
        }
        ctx.restore();
    }

    drawGround(x, y, color) {
        const ctx = this.ctx, s = 10;
        ctx.fillStyle = color;
        ctx.beginPath(); ctx.arc(x, y, 5, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = 'rgba(255,255,255,0.15)'; ctx.lineWidth = 1; ctx.stroke();
        ctx.strokeStyle = color + '88'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(x - s, y + s); ctx.lineTo(x + s, y + s); ctx.stroke();
        for (let i = -s; i <= s; i += 4) {
            ctx.beginPath(); ctx.moveTo(x + i, y + s); ctx.lineTo(x + i - 3, y + s + 4); ctx.stroke();
        }
    }

    /**
     * Draws the full trajectory of the coupler point P as the crank rotates 360 degrees.
     * Validates linkage existence at 720 intervals and strokes the continuous path.
     */
    drawCouplerCurve() {
        const ctx = this.ctx, res = this.result;
        if (!res || !res.valid) return;
        ctx.save();
        const pts = [];
        for (let i = 0; i <= 720; i++) {
            const th = (i / 720) * 2 * Math.PI;
            const fk = fkForward(res.HC, res.HR, res.crankR, res.couplerLen, res.followerR, res.cp, res.cq, th, res.bSign);
            pts.push(fk ? fk.P : null);
        }

        const drawPass = (color, width) => {
            ctx.strokeStyle = color; ctx.lineWidth = width; ctx.lineJoin = 'round'; ctx.lineCap = 'round';
            ctx.beginPath();
            let started = false;
            for (const pt of pts) {
                if (!pt) { started = false; continue; }
                const c = this.w2c(pt.x, pt.y);
                if (!started) { ctx.moveTo(c.x, c.y); started = true; }
                else ctx.lineTo(c.x, c.y);
            }
            ctx.stroke();
        };

        drawPass('rgba(203, 166, 247, 0.06)', 16);
        drawPass('rgba(203, 166, 247, 0.2)', 6);
        drawPass('#cba6f7', 2);
        ctx.restore();
    }

    /**
     * Draws a subtle indicator of the crank constraint (the circular path
     * or partial arc that the input link follows around HC).
     */
    drawCrankPath() {
        const ctx = this.ctx, res = this.result;
        if (!res || !res.valid || !res.HC) return;
        const hc = this.w2c(res.HC.x, res.HC.y);
        const r = res.crankR * this.zoom;
        ctx.save();
        // Outer glow
        ctx.strokeStyle = 'rgba(243, 139, 168, 0.06)';
        ctx.lineWidth = 10;
        ctx.beginPath(); ctx.arc(hc.x, hc.y, r, 0, Math.PI * 2); ctx.stroke();
        // Main dashed circle
        ctx.setLineDash([8, 5]);
        ctx.strokeStyle = 'rgba(243, 139, 168, 0.35)';
        ctx.lineWidth = 2;
        ctx.beginPath(); ctx.arc(hc.x, hc.y, r, 0, Math.PI * 2); ctx.stroke();
        ctx.setLineDash([]);
        // Direction arrow on circle showing current crank angle
        const arrowAngle = -this.crankAngle; // flip for canvas Y
        const ax = hc.x + r * Math.cos(arrowAngle);
        const ay = hc.y + r * Math.sin(arrowAngle);
        // tangent direction (perpendicular to radius)
        const tx = -Math.sin(arrowAngle);
        const ty = Math.cos(arrowAngle);
        const as = 8;
        ctx.fillStyle = 'rgba(243, 139, 168, 0.7)';
        ctx.beginPath();
        ctx.moveTo(ax + tx * as, ay + ty * as);
        ctx.lineTo(ax - tx * as * 0.3 + Math.cos(arrowAngle) * as * 0.5, ay - ty * as * 0.3 + Math.sin(arrowAngle) * as * 0.5);
        ctx.lineTo(ax - tx * as * 0.3 - Math.cos(arrowAngle) * as * 0.5, ay - ty * as * 0.3 - Math.sin(arrowAngle) * as * 0.5);
        ctx.closePath();
        ctx.fill();
        ctx.restore();
    }


    /**
     * Renders the active links (crank, coupler, follower).
     * Calculates the forward kinematics for the current `this.crankAngle`
     * and draws thick, stylized lines and pivot joints.
     */
    drawLinkage() {
        const ctx = this.ctx, res = this.result;
        if (!res || !res.valid) return;
        const fk = fkForward(res.HC, res.HR, res.crankR, res.couplerLen, res.followerR, res.cp, res.cq, this.crankAngle, res.bSign);
        if (!fk) return;

        const hr = this.w2c(res.HR.x, res.HR.y);
        const hc = this.w2c(res.HC.x, res.HC.y);
        const ac = this.w2c(fk.A.x, fk.A.y);
        const bc = this.w2c(fk.B.x, fk.B.y);
        const pc = this.w2c(fk.P.x, fk.P.y);

        ctx.save(); ctx.lineCap = 'round';

        // Ground link (dashed)
        ctx.setLineDash([6, 4]); ctx.strokeStyle = 'rgba(108, 112, 134, 0.3)'; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.moveTo(hr.x, hr.y); ctx.lineTo(hc.x, hc.y); ctx.stroke();
        ctx.setLineDash([]);

        // Helper: draw a simple link bar (thin line + glow)
        const drawSimpleLink = (p1, p2, color) => {
            ctx.strokeStyle = color + '33'; ctx.lineWidth = 12;
            ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.stroke();
            ctx.strokeStyle = color; ctx.lineWidth = 4;
            ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.stroke();
        };

        // Helper: draw a rigid bar (rectangular mechanical link)
        const drawRigidBar = (p1, p2, color, barWidth) => {
            const dx = p2.x - p1.x, dy = p2.y - p1.y;
            const len = Math.sqrt(dx * dx + dy * dy);
            if (len < 1) return;
            const nx = -dy / len * barWidth / 2;
            const ny = dx / len * barWidth / 2;

            // Bar body
            const corners = [
                { x: p1.x + nx, y: p1.y + ny },
                { x: p2.x + nx, y: p2.y + ny },
                { x: p2.x - nx, y: p2.y - ny },
                { x: p1.x - nx, y: p1.y - ny }
            ];

            // Shadow
            ctx.fillStyle = 'rgba(0,0,0,0.3)';
            ctx.beginPath();
            ctx.moveTo(corners[0].x + 2, corners[0].y + 2);
            for (let i = 1; i < 4; i++) ctx.lineTo(corners[i].x + 2, corners[i].y + 2);
            ctx.closePath(); ctx.fill();

            // Main bar fill with gradient
            const grad = ctx.createLinearGradient(
                p1.x + nx * 1.5, p1.y + ny * 1.5,
                p1.x - nx * 1.5, p1.y - ny * 1.5
            );
            grad.addColorStop(0, color + 'dd');
            grad.addColorStop(0.4, color);
            grad.addColorStop(0.6, color);
            grad.addColorStop(1, color + '99');
            ctx.fillStyle = grad;
            ctx.beginPath();
            ctx.moveTo(corners[0].x, corners[0].y);
            for (let i = 1; i < 4; i++) ctx.lineTo(corners[i].x, corners[i].y);
            ctx.closePath(); ctx.fill();

            // Border
            ctx.strokeStyle = 'rgba(255,255,255,0.15)';
            ctx.lineWidth = 1;
            ctx.beginPath();
            ctx.moveTo(corners[0].x, corners[0].y);
            for (let i = 1; i < 4; i++) ctx.lineTo(corners[i].x, corners[i].y);
            ctx.closePath(); ctx.stroke();

            // Center line (mechanical hatching)
            ctx.strokeStyle = 'rgba(255,255,255,0.3)';
            ctx.lineWidth = 0.5;
            ctx.setLineDash([3, 3]);
            ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.stroke();
            ctx.setLineDash([]);
        };

        // Crank (simple bar)
        drawSimpleLink(hc, ac, '#f38ba8');

        // === COUPLER — Professional rigid-body shape ===
        drawRigidBar(ac, bc, '#a6e3a1', 8);

        // Coupler extension to P (rigid triangle — DARKER fill)
        ctx.fillStyle = 'rgba(203, 166, 247, 0.25)';
        ctx.beginPath();
        ctx.moveTo(ac.x, ac.y); ctx.lineTo(pc.x, pc.y); ctx.lineTo(bc.x, bc.y);
        ctx.closePath(); ctx.fill();
        ctx.strokeStyle = 'rgba(203, 166, 247, 0.6)'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(ac.x, ac.y); ctx.lineTo(pc.x, pc.y); ctx.lineTo(bc.x, bc.y); ctx.closePath(); ctx.stroke();
        ctx.setLineDash([]);

        // Follower (simple bar)
        drawSimpleLink(hr, bc, '#89b4fa');

        // Joints — larger pins with mechanical look
        const drawJoint = (p, color, isGround) => {
            ctx.fillStyle = '#1e1e2e';
            ctx.beginPath(); ctx.arc(p.x, p.y, isGround ? 6 : 5, 0, Math.PI * 2); ctx.fill();
            ctx.strokeStyle = color; ctx.lineWidth = 2;
            ctx.stroke();
            ctx.fillStyle = color;
            ctx.beginPath(); ctx.arc(p.x, p.y, 2, 0, Math.PI * 2); ctx.fill();
        };

        drawJoint(hc, '#f38ba8', true);
        drawJoint(hr, '#89b4fa', true);
        drawJoint(ac, '#f38ba8', false);
        drawJoint(bc, '#89b4fa', false);

        // Coupler point P with glow
        const grd = ctx.createRadialGradient(pc.x, pc.y, 0, pc.x, pc.y, 18);
        grd.addColorStop(0, 'rgba(203, 166, 247, 0.6)');
        grd.addColorStop(1, 'rgba(203, 166, 247, 0)');
        ctx.fillStyle = grd; ctx.beginPath(); ctx.arc(pc.x, pc.y, 18, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = '#cba6f7'; ctx.beginPath(); ctx.arc(pc.x, pc.y, 5, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = '#1e1e2e'; ctx.lineWidth = 1.5; ctx.stroke();

        if (this.showLabels) {
            ctx.font = 'bold 10px Inter, sans-serif'; ctx.textAlign = 'left';
            ctx.fillStyle = '#f38ba8'; ctx.fillText('A', ac.x + 8, ac.y - 8);
            ctx.fillStyle = '#a6e3a1'; ctx.fillText('B', bc.x + 8, bc.y - 8);
            ctx.fillStyle = '#cba6f7'; ctx.fillText('P', pc.x + 10, pc.y - 10);
        }
        ctx.restore();
    }

    drawPrecisionPoints() {
        const ctx = this.ctx;
        const colors = ['#89b4fa', '#cba6f7', '#f38ba8', '#a6e3a1', '#f9e2af'];
        this.pts.forEach((pt, i) => {
            const cp = this.w2c(pt.x, pt.y);
            const grd = ctx.createRadialGradient(cp.x, cp.y, 0, cp.x, cp.y, 18);
            grd.addColorStop(0, colors[i] + '55');
            grd.addColorStop(1, colors[i] + '00');
            ctx.fillStyle = grd;
            ctx.beginPath(); ctx.arc(cp.x, cp.y, 18, 0, Math.PI * 2); ctx.fill();
            ctx.fillStyle = colors[i];
            ctx.beginPath(); ctx.arc(cp.x, cp.y, this.hovIdx === i ? 7 : 5, 0, Math.PI * 2); ctx.fill();
            ctx.strokeStyle = '#11111b'; ctx.lineWidth = 1.5; ctx.stroke();
            if (this.showLabels) {
                ctx.fillStyle = colors[i];
                ctx.font = 'bold 11px Inter, sans-serif';
                ctx.textAlign = 'left';
                ctx.fillText(`C${i + 1}`, cp.x + 9, cp.y - 9);
                ctx.font = '9px JetBrains Mono, monospace';
                ctx.fillStyle = 'rgba(166, 172, 200, 0.5)';
                ctx.fillText(`(${pt.x}, ${pt.y})`, cp.x + 9, cp.y + 4);
            }
        });
    }

    // ===== BRANCH SELECTION =====
    /**
     * Finds and categorizes every possible valid PPR linkage branch for the 
     * given 4 precision points. Renders them in the "Branches" UI list so the
     * user can click and instantly preview different linkage topologies.
     */
    synthesizeAllBranches() {
        if (this.pts.length < 4) return;
        const tHR = parseFloat(document.getElementById('tHRSlider').value);
        const R = parseFloat(document.getElementById('RSlider').value);
        const r = parseFloat(document.getElementById('rSmallSlider').value);
        const tHC = parseFloat(document.getElementById('tHCSlider').value);
        const rpVal = document.getElementById('reductionPair').value.split(',').map(Number);
        const pI = rpVal[0], pJ = rpVal[1];
        const C = this.pts;
        const pbIJ = perpBisector(C[pI], C[pJ]);
        const HR = V.add(pbIJ.mid, V.scale(pbIJ.dir, tHR));
        const ptsI = cci(HR, R, C[pI], r);
        const ptsJ = cci(HR, R, C[pJ], r);
        if (!ptsI || !ptsJ) return;
        const others = [0,1,2,3].filter(k => k !== pI && k !== pJ);
        const oA = others[0], oB = others[1];
        const branches = [];
        for (let iI = 0; iI < 2; iI++) {
            for (let iJ = 0; iJ < 2; iJ++) {
                const A_I = ptsI[iI], A_J = ptsJ[iJ];
                const pbA_IJ = perpBisector(A_I, A_J);
                const HC = V.add(pbA_IJ.mid, V.scale(pbA_IJ.dir, tHC));
                const crankR = V.dist(HC, A_I);
                if (Math.abs(crankR - V.dist(HC, A_J)) > 1e-4) continue;
                const ptsOA = cci(HC, crankR, C[oA], r);
                const ptsOB = cci(HC, crankR, C[oB], r);
                if (!ptsOA || !ptsOB) continue;
                for (let ioA = 0; ioA < 2; ioA++) {
                    for (let ioB = 0; ioB < 2; ioB++) {
                        const A_all = [];
                        A_all[pI] = A_I; A_all[pJ] = A_J;
                        A_all[oA] = ptsOA[ioA]; A_all[oB] = ptsOB[ioB];
                        const T = [];
                        for (let k = 0; k < 4; k++) T[k] = rigidXform(C[pI], A_I, C[k], A_all[k]);
                        const HR_inv = [0,1,2,3].map(k => T[k].inverse(HR));
                        const ccB = circumcenter(HR_inv[pI], HR_inv[oA], HR_inv[oB]);
                        if (!ccB) continue;
                        const B_ref = ccB.center, followerR = ccB.radius;
                        const B = [0,1,2,3].map(k => T[k].forward(B_ref));
                        const couplerLen = V.dist(A_I, B_ref);
                        let cp = 0, cq = 0;
                        if (couplerLen > 1e-6) {
                            const dir0 = V.norm(V.sub(B_ref, A_I));
                            const prp0 = V.perp(dir0);
                            const rel = V.sub(C[pI], A_I);
                            cp = V.dot(rel, dir0); cq = V.dot(rel, prp0);
                        }
                        let maxErr = 0;
                        let passCount = 0;
                        const ptErrs = [];
                        for (let k = 0; k < 4; k++) {
                            const dir = V.norm(V.sub(B[k], A_all[k]));
                            const prp = V.perp(dir);
                            const Pk = { x: A_all[k].x + cp * dir.x + cq * prp.x, y: A_all[k].y + cp * dir.y + cq * prp.y };
                            const e = V.dist(Pk, C[k]);
                            ptErrs.push(e);
                            maxErr = Math.max(maxErr, e);
                            if (e < 2) passCount++;
                        }
                        const initTheta = Math.atan2(A_I.y - HC.y, A_I.x - HC.x);
                        const fkA = { x: HC.x + crankR * Math.cos(initTheta), y: HC.y + crankR * Math.sin(initTheta) };
                        const fkPts = cci(fkA, couplerLen, HR, followerR);
                        let bSign = 0;
                        if (fkPts) bSign = V.dist(fkPts[0], B[pI]) < V.dist(fkPts[1], B[pI]) ? 0 : 1;
                        const groundLen = V.dist(HC, HR);
                        const links = [crankR, couplerLen, followerR, groundLen].sort((a, b) => a - b);
                        const grashof = (links[0] + links[3] <= links[1] + links[2]) && groundLen > 1e-3;
                        if (maxErr < 5) {
                            branches.push({
                                errors: [], pb13: pbIJ, pbA13: pbA_IJ, HR, HC,
                                A: A_all, B, crankR, r, couplerLen, followerR, groundLen,
                                cp, cq, grashof, bSign, maxErr, passCount, ptErrs, valid: true,
                                reductionPair: [pI, pJ],
                                label: `${iI}${iJ}${ioA}${ioB}`
                            });
                        }
                    }
                }
            }
        }
        this.allBranches = branches;
        this.selectedBranch = 0;
        if (branches.length > 0) {
            // Sort: most points passed first, then lowest maxErr
            branches.sort((a, b) => {
                if (b.passCount !== a.passCount) return b.passCount - a.passCount;
                return a.maxErr - b.maxErr;
            });
            this.result = branches[0];
        }
        this.updateBranchUI();
    }

    updateBranchUI() {
        const panel = document.getElementById('branchPanel');
        const list = document.getElementById('branchList');
        const count = document.getElementById('branchCount');
        if (this.allBranches.length <= 1) { panel.style.display = 'none'; return; }
        panel.style.display = 'block';
        count.textContent = this.allBranches.length;
        list.innerHTML = this.allBranches.map((b, i) => {
            return `
            <div class="branch-item ${i === this.selectedBranch ? 'active' : ''}" data-idx="${i}">
                <span class="branch-tag">#${i + 1}</span>
                <span>${b.grashof ? 'Grashof' : 'Non-Grashof'}</span>
            </div>`;
        }).join('');
        list.querySelectorAll('.branch-item').forEach(el => {
            el.addEventListener('click', () => {
                this.selectedBranch = parseInt(el.dataset.idx);
                this.result = this.allBranches[this.selectedBranch];
                this._crankLimits = null;
                this.updateBranchUI();
                this.updateSynthesis();
                this.render();
            });
        });
    }
}

window.addEventListener('DOMContentLoaded', () => new App());
