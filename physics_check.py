#!/usr/bin/env python3
"""
Pure-python validation of the Kerr geodesic machinery used by index.html.

Formulation: Kerr in ingoing Kerr-Schild Cartesian coordinates,
    g_mn = eta_mn + 2 F l_m l_n,   F = M r^3 / (r^4 + a^2 z^2),  M = 1,
    l_m = (1, (r x + a y)/(r^2+a^2), (r y - a x)/(r^2+a^2), z/r),
with r^2 = (rho^2 - a^2 + sqrt((rho^2-a^2)^2 + 4 a^2 z^2))/2.

Null geodesics are integrated as the Hamiltonian system
    H = 1/2 eta^mn p_m p_n - F (l^m p_m)^2 = 0,   p_0 = const,
    dx^i/dlam = p_i - 2 F L l_i,   dp_i/dlam = (d_i F) L^2 + 2 F L (d_i l . p),
    L = -p_0 + l.p.

Rays are launched from a ZAMO tetrad at the camera (works inside the
ergosphere), and traced BACKWARD in affine parameter (arriving photons):
initial local spatial direction = -d (d = pixel look direction).

Checks:
  1. analytic gradients of F and l vs central finite differences
  2. ZAMO 4-velocity normalization u.u = -1 in the KS metric
     (validates the Boyer-Lindquist -> KS Cartesian conversion)
  3. null constraint H = 0 and E, Lz conservation along integration
  4. critical impact parameter b: a=0 -> 3*sqrt(3) both sides;
     a=1 -> 2 (prograde) and 7 (retrograde); a=0.9 sanity range
  5. redshift of disc material seen by an on-axis static camera, a=0:
     g = sqrt(1 - 3/r_disc) / sqrt(1 - 2/r_cam)   (Lz = 0 by symmetry)
  6. disc gas with spin: u.u = -1 for the circular orbit the shader uses,
     evaluated in the KS metric at the point the ray hits. Fails if the KS
     distance sqrt(x^2+y^2) = sqrt(r^2+a^2) is mistaken for the radius r.
  7. compare the shader capture rule with a smaller-step reference trace
  8. check the shader's ray budget and stepping near the shadow boundary
"""
import math

# ---------------------------------------------------------------- geometry

def ks_aux(x, y, z, a):
    rho2 = x*x + y*y + z*z
    S = math.sqrt((rho2 - a*a)**2 + 4.0*a*a*z*z)
    r2 = 0.5*(rho2 - a*a + S)
    return rho2, S, r2, math.sqrt(max(r2, 1e-300))

def ks_F(x, y, z, a):
    _, _, r2, r = ks_aux(x, y, z, a)
    return r2*r/(r2*r2 + a*a*z*z)

def ks_l(x, y, z, a):
    _, _, r2, r = ks_aux(x, y, z, a)
    Q = r2 + a*a
    return ((r*x + a*y)/Q, (r*y - a*x)/Q, z/r)

def ks_grad(x, y, z, a):
    rho2, S, r2, r = ks_aux(x, y, z, a)
    drx = x*r/S
    dry = y*r/S
    drz = z*(S + rho2 + a*a)/(2.0*r*S)
    D = r2*r2 + a*a*z*z
    W = (3.0*a*a*z*z - r2*r2)/(D*D)
    dF = (drx*r2*W,
          dry*r2*W,
          drz*r2*W - 2.0*a*a*z*r2*r/(D*D))
    Q = r2 + a*a
    Q2 = Q*Q
    rxpay = r*x + a*y
    rymax = r*y - a*x
    rr = r*r
    # dl[k][comp] = d_k l_comp   (rows = coordinate derivative, Hamilton force
    # needs d_i L = sum_j (d_i l_j) p_j)
    dlx = ((drx*x + r)/Q        - rxpay*2.0*r*drx/Q2,   # d_x l_x
           (drx*y - a)/Q        - rymax*2.0*r*drx/Q2,   # d_x l_y
           -z*drx/rr)                                   # d_x l_z
    dly = ((dry*x + a)/Q        - rxpay*2.0*r*dry/Q2,   # d_y l_x
           (dry*y + r)/Q        - rymax*2.0*r*dry/Q2,   # d_y l_y
           -z*dry/rr)                                   # d_y l_z
    dlz = ((drz*x)/Q            - rxpay*2.0*r*drz/Q2,   # d_z l_x
           (drz*y)/Q            - rymax*2.0*r*drz/Q2,   # d_z l_y
           1.0/r - z*drz/rr)                            # d_z l_z
    return dF, (dlx, dly, dlz)

# ---------------------------------------------------------------- ZAMO / tetrad

def zamo_u(x, y, z, a):
    """ZAMO 4-velocity, contravariant KS Cartesian components."""
    _, _, r2, r = ks_aux(x, y, z, a)
    cth2 = z*z/r2
    st2 = max(1.0 - cth2, 1e-8)
    Sig = r2 + a*a*cth2
    gtt = -(1.0 - 2.0*r/Sig)
    gtph = -2.0*a*r*st2/Sig
    gphph = st2*((r2 + a*a) + 2.0*a*a*r*st2/Sig)
    omega = 2.0*a*r/((r2 + a*a)*Sig + 2.0*a*a*r*st2)
    ut = 1.0/math.sqrt(gtph*gtph/gphph - gtt)
    return (ut, -ut*omega*y, ut*omega*x, 0.0), omega, ut

def make_tetrad(x, y, z, a):
    """ZAMO 4-velocity + orthonormal spatial triad (contravariant 4-vecs)."""
    F = ks_F(x, y, z, a)
    ell = ks_l(x, y, z, a)
    u, omega, ut = zamo_u(x, y, z, a)
    lu = u[0] + ell[0]*u[1] + ell[1]*u[2] + ell[2]*u[3]   # l_m u^m, l_0 = 1
    ucov = (-u[0] + 2.0*F*lu,
            u[1] + 2.0*F*lu*ell[0],
            u[2] + 2.0*F*lu*ell[1],
            u[3] + 2.0*F*lu*ell[2])

    def g4(va, vb):
        eta = -va[0]*vb[0] + va[1]*vb[1] + va[2]*vb[2] + va[3]*vb[3]
        la = va[0] + ell[0]*va[1] + ell[1]*va[2] + ell[2]*va[3]
        lb = vb[0] + ell[0]*vb[1] + ell[1]*vb[2] + ell[2]*vb[3]
        return eta + 2.0*F*la*lb

    seeds = [(0.0, 1.0, 0.0, 0.0),
             (0.0, 0.0, 1.0, 0.0),
             (0.0, 0.0, 0.0, 1.0)]
    ns = []
    for i in range(3):
        v = list(seeds[i])
        wu = ucov[i+1]                      # w_i . u  (w_i = coordinate seed)
        v = [v[k] + wu*u[k] for k in range(4)]   # project: v = w + (w.u) u
        for n in ns:
            c = g4(v, n)
            v = [v[k] - c*n[k] for k in range(4)]
        nrm = math.sqrt(abs(g4(v, v)))
        ns.append(tuple(vk/nrm for vk in v))
    return u, ns, F, ell, omega, ut

def init_ray(cam, dloc, a):
    """Future-directed photon with local spatial direction dloc (ZAMO frame).
    Returns (p0, p_spatial_covariant)."""
    x, y, z = cam
    u, ns, F, ell, _, _ = make_tetrad(x, y, z, a)
    pcon = [u[k] + dloc[0]*ns[0][k] + dloc[1]*ns[1][k] + dloc[2]*ns[2][k]
            for k in range(4)]
    lp = pcon[0] + ell[0]*pcon[1] + ell[1]*pcon[2] + ell[2]*pcon[3]
    p0 = -pcon[0] + 2.0*F*lp
    pc = (pcon[1] + 2.0*F*lp*ell[0],
          pcon[2] + 2.0*F*lp*ell[1],
          pcon[3] + 2.0*F*lp*ell[2])
    return p0, pc

def hamiltonian(x, y, z, pc, p0, a):
    F = ks_F(x, y, z, a)
    ell = ks_l(x, y, z, a)
    L = -p0 + ell[0]*pc[0] + ell[1]*pc[1] + ell[2]*pc[2]
    return 0.5*(-p0*p0 + pc[0]*pc[0] + pc[1]*pc[1] + pc[2]*pc[2]) - F*L*L, L

def rhs(x, y, z, px, py, pz, p0, a):
    F = ks_F(x, y, z, a)
    ell = ks_l(x, y, z, a)
    L = -p0 + ell[0]*px + ell[1]*py + ell[2]*pz
    dF, dl = ks_grad(x, y, z, a)
    dL = (dl[0][0]*px + dl[0][1]*py + dl[0][2]*pz,
          dl[1][0]*px + dl[1][1]*py + dl[1][2]*pz,
          dl[2][0]*px + dl[2][1]*py + dl[2][2]*pz)
    dx = (px - 2.0*F*L*ell[0], py - 2.0*F*L*ell[1], pz - 2.0*F*L*ell[2])
    dp = (dF[0]*L*L + 2.0*F*L*dL[0],
          dF[1]*L*L + 2.0*F*L*dL[1],
          dF[2]*L*L + 2.0*F*L*dL[2])
    return dx, dp

def rhs_fast(x, y, z, px, py, pz, p0, a):
    """rhs() with shared terms factored out - the form used by the shader."""
    a2 = a*a
    b = x*x + y*y + z*z - a2
    az2 = a2*z*z
    S = math.sqrt(b*b + 4.0*az2)
    r2 = 0.5*(b + S)
    r = math.sqrt(r2)
    Q = r2 + a2
    F = r/S
    dr = (x*r/S, y*r/S, z*Q/(r*S))
    xp = x*px + y*py
    A = r*xp + a*(y*px - x*py)
    L = -p0 + A/Q + z*pz/r
    dLdr = xp/Q - 2.0*r*A/(Q*Q) - z*pz/r2
    dL = ((r*px - a*py)/Q + dLdr*dr[0],
          (r*py + a*px)/Q + dLdr*dr[1],
          pz/r + dLdr*dr[2])
    W = (3.0*az2 - r2*r2)/(r2*S*S)
    dF = (W*dr[0], W*dr[1], W*dr[2] - 2.0*a2*z/(r*S*S))
    k = 2.0*F*L
    ell = ((r*x + a*y)/Q, (r*y - a*x)/Q, z/r)
    dx = (px - k*ell[0], py - k*ell[1], pz - k*ell[2])
    dp = tuple(dF[j]*L*L + k*dL[j] for j in range(3))
    return dx, dp

# ---------------------------------------------------------------- integrator

def integrate(cam, dloc, a, rplus, sign=+1.0, maxsteps=8000, r_esc=90.0):
    """RK4 with adaptive step. sign=-1 traces the past of an arriving photon.
    Returns (status, maxH, maxLz_drift, E, Lz)."""
    p0, p = init_ray(cam, dloc, a)
    E = -p0
    x = list(cam)
    Lz0 = x[0]*p[1] - x[1]*p[0]
    maxH = 0.0
    maxLz = 0.0
    status = 'maxsteps'
    for i in range(maxsteps):
        r = ks_aux(x[0], x[1], x[2], a)[3]
        if r < rplus*1.0005:
            status = 'captured'
            break
        dx0, _ = rhs(x[0], x[1], x[2], p[0], p[1], p[2], p0, a)
        sp = math.sqrt(dx0[0]**2 + dx0[1]**2 + dx0[2]**2)
        radout = x[0]*dx0[0] + x[1]*dx0[1] + x[2]*dx0[2]
        if r > r_esc and radout*sign > 0.0:
            status = 'escaped'
            break
        dlam = sign * min(0.4, max(0.004, 0.05*(r - 0.8*rplus)))/max(sp, 0.2)
        # RK4
        def add(s, k, f):
            return tuple(s[j] + f*k[j] for j in range(6))
        s = (x[0], x[1], x[2], p[0], p[1], p[2])

        def F_(st):
            dx, dp = rhs(st[0], st[1], st[2], st[3], st[4], st[5], p0, a)
            return (dx[0], dx[1], dx[2], dp[0], dp[1], dp[2])

        k1 = F_(s)
        k2 = F_(add(s, k1, 0.5*dlam))
        k3 = F_(add(s, k2, 0.5*dlam))
        k4 = F_(add(s, k3, dlam))
        s = tuple(s[j] + (dlam/6.0)*(k1[j] + 2.0*k2[j] + 2.0*k3[j] + k4[j])
                  for j in range(6))
        x = [s[0], s[1], s[2]]
        p = (s[3], s[4], s[5])
        # monitors
        H, _ = hamiltonian(x[0], x[1], x[2], p, p0, a)
        maxH = max(maxH, abs(H))
        Lz = x[0]*p[1] - x[1]*p[0]
        if abs(Lz0) > 1e-12:
            maxLz = max(maxLz, abs(Lz - Lz0)/abs(Lz0))
    return status, maxH, maxLz, E, Lz0

# ---------------------------------------------------------------- checks

def check_gradients():
    import random
    random.seed(7)
    worst = 0.0
    for _ in range(300):
        a = random.choice([0.0, 0.5, 0.9, 0.998])
        x = random.uniform(-9, 9)
        y = random.uniform(-9, 9)
        z = random.uniform(-9, 9)
        if x*x + y*y < 1.0 and abs(z) < 1.0:
            continue
        dF, dl = ks_grad(x, y, z, a)
        h = 1e-6
        for comp, (Fp, Fm) in enumerate([
            (ks_F(x+h, y, z, a), ks_F(x-h, y, z, a)),
            (ks_F(x, y+h, z, a), ks_F(x, y-h, z, a)),
            (ks_F(x, y, z+h, a), ks_F(x, y, z-h, a))]):
            fd = (Fp - Fm)/(2*h)
            worst = max(worst, abs(fd - dF[comp])/(1.0 + abs(fd)))
        for comp in range(3):
            for k, (pp, mm) in enumerate([
                ((x+h, y, z), (x-h, y, z)),
                ((x, y+h, z), (x, y-h, z)),
                ((x, y, z+h), (x, y, z-h))]):
                lp = ks_l(pp[0], pp[1], pp[2], a)[comp]
                lm = ks_l(mm[0], mm[1], mm[2], a)[comp]
                fd = (lp - lm)/(2*h)
                an = dl[k][comp]
                worst = max(worst, abs(fd - an)/(1.0 + abs(fd)))
    return worst

def check_zamo_norm():
    import random
    random.seed(11)
    worst = 0.0
    for _ in range(300):
        a = random.choice([0.0, 0.5, 0.9, 0.998])
        x = random.uniform(-9, 9)
        y = random.uniform(-9, 9)
        z = random.uniform(-9, 9)
        r = ks_aux(x, y, z, a)[3]
        if r < 1.05*(1.0 + math.sqrt(1.0 - a*a)):
            continue
        u, ns, F, ell, _, _ = make_tetrad(x, y, z, a)
        lu = u[0] + ell[0]*u[1] + ell[1]*u[2] + ell[2]*u[3]
        uu = -u[0]*u[0] + u[1]*u[1] + u[2]*u[2] + u[3]*u[3] + 2.0*F*lu*lu
        worst = max(worst, abs(uu + 1.0))
        # tetrad orthonormality
        for i in range(3):
            for j in range(3):
                g = sum(ns[i][k]*ns[j][k]*sgn[k] for k in range(4))
                la = ns[i][0] + sum(ell[k-1]*ns[i][k] for k in range(1, 4))
                lb = ns[j][0] + sum(ell[k-1]*ns[j][k] for k in range(1, 4))
                g += 2.0*F*la*lb
                expect = 1.0 if i == j else 0.0
                worst = max(worst, abs(g - expect))
    return worst

sgn = (-1.0, 1.0, 1.0, 1.0)  # eta signature for the tetrad check above

def check_conservation(a, alpha=0.12, incl=0.0):
    rplus = 1.0 + math.sqrt(1.0 - a*a)
    cam = (0.0, -30.0, 6.0 if incl else 0.0)
    n = math.sqrt(math.sin(alpha)**2 + math.cos(alpha)**2 + incl*incl)
    d = (math.sin(alpha)/n, math.cos(alpha)/n, incl/n)
    st, maxH, maxLz, E, _ = integrate(cam, d, a, rplus, maxsteps=6000)
    return st, maxH/(E*E), maxLz

def bcrit(a, retro=False, R=30.0):
    """Estimate the threshold from a bracket of confirmed capture and escape."""
    rplus = 1.0 + math.sqrt(1.0 - a*a)
    sgn2 = -1.0 if retro else 1.0
    max_width = 0.025 if a == 1.0 else 0.001

    def trace(alpha, maxsteps):
        d = (sgn2*math.sin(alpha), math.cos(alpha), 0.0)
        st, _, _, _, _ = integrate((0.0, -R, 0.0), d, a, rplus,
                                   maxsteps=maxsteps, r_esc=80.0)
        return st

    def impact(alpha):
        d = (sgn2*math.sin(alpha), math.cos(alpha), 0.0)
        p0, p = init_ray((0.0, -R, 0.0), d, a)
        return abs(R*p[0])/(-p0)

    lo, hi = 1e-4, 0.7
    if trace(lo, 9000) != 'captured' or trace(hi, 9000) != 'escaped':
        return float('nan')
    for _ in range(26):
        mid = 0.5*(lo + hi)
        status = trace(mid, 9000)
        if status == 'maxsteps' and impact(hi) - impact(lo) > max_width:
            status = trace(mid, 60000)
        if status == 'captured':
            lo = mid
        elif status == 'escaped':
            hi = mid
        else:
            break
    b_lo, b_hi = impact(lo), impact(hi)
    return 0.5*(b_lo + b_hi) if b_hi - b_lo <= max_width else float('nan')

def redshift_axis_test2(a=0.0, rcam=100.0, target_r=8.0):
    rplus = 2.0
    cam = (0.0, 0.0, rcam)
    tgt = (target_r, 0.0, 0.0)
    dl = math.sqrt(sum((tgt[i]-cam[i])**2 for i in range(3)))
    d = tuple((tgt[i]-cam[i])/dl for i in range(3))
    p0, p = init_ray(cam, (-d[0], -d[1], -d[2]), a)
    E = -p0
    x = list(cam)
    prev = list(x)
    for i in range(30000):
        r = ks_aux(x[0], x[1], x[2], a)[3]
        if r < rplus*1.0005:
            return None, 'captured early'
        dx0, _ = rhs(x[0], x[1], x[2], p[0], p[1], p[2], p0, a)
        sp = math.sqrt(sum(v*v for v in dx0))
        dlam = -min(0.4, max(0.004, 0.05*(r - 0.8*rplus)))/max(sp, 0.2)
        prev = list(x)
        s = (x[0], x[1], x[2], p[0], p[1], p[2])
        def F_(st):
            ddx, ddp = rhs(st[0], st[1], st[2], st[3], st[4], st[5], p0, a)
            return (ddx[0], ddx[1], ddx[2], ddp[0], ddp[1], ddp[2])
        k1 = F_(s)
        k2 = F_([s[j] + 0.5*dlam*k1[j] for j in range(6)])
        k3 = F_([s[j] + 0.5*dlam*k2[j] for j in range(6)])
        k4 = F_([s[j] + dlam*k3[j] for j in range(6)])
        s = [s[j] + (dlam/6.0)*(k1[j] + 2*k2[j] + 2*k3[j] + k4[j]) for j in range(6)]
        x = [s[0], s[1], s[2]]
        p = (s[3], s[4], s[5])
        if prev[2]*x[2] < 0.0:
            t = prev[2]/(prev[2] - x[2])
            hx = (1-t)*prev[0] + t*x[0]
            hy = (1-t)*prev[1] + t*x[1]
            rh = math.sqrt(hx*hx + hy*hy)
            Lz = hx*s[4] - hy*s[3]
            # g factor pipeline
            _, omega_cam, ut_cam = zamo_u(cam[0], cam[1], cam[2], a)
            Om = 1.0/(rh**1.5 + a)
            gtt = -(1.0 - 2.0/rh)
            gtph = -2.0*a/rh
            gphph = rh*rh + a*a + 2.0*a*a/rh
            utem = 1.0/math.sqrt(max(-(gtt + 2.0*Om*gtph + Om*Om*gphph), 1e-9))
            g = (ut_cam*(E - omega_cam*Lz))/(utem*(E - Om*Lz))
            g_exp = math.sqrt(1.0 - 3.0/rh)/math.sqrt(1.0 - 2.0/rcam)
            return (rh, Lz, g, g_exp), None
    return None, 'no crossing'

def check_fast_rhs():
    import random
    random.seed(3)
    worst = 0.0
    for _ in range(5000):
        a = random.choice([0.0, 0.5, 0.9, 0.998])
        x = [random.uniform(-12, 12) for _ in range(3)]
        if ks_aux(x[0], x[1], x[2], a)[3] < 1.02:
            continue
        p = [random.uniform(-2, 2) for _ in range(3)]
        d0, f0 = rhs(*x, *p, -1.0, a)
        d1, f1 = rhs_fast(*x, *p, -1.0, a)
        for u, v in zip(d0 + f0, d1 + f1):
            worst = max(worst, abs(u - v)/(1.0 + abs(u)))
    return worst

def r_photon(a):
    return 2.0*(1.0 + math.cos(2.0/3.0*math.acos(-a)))

def r_isco(a):
    z1 = 1.0 + (1.0 - a*a)**(1/3)*((1.0 + a)**(1/3) + (1.0 - a)**(1/3))
    z2 = math.sqrt(3.0*a*a + z1*z1)
    return 3.0 + z2 - math.sqrt((3.0 - z1)*(3.0 + z1 + 2.0*z2))

def check_disc_orbits():
    worst = 0.0
    for a in (0.0, 0.5, 0.7, 0.9, 0.998):
        for k in range(40):
            # where a ray meets the disc: KS Cartesian distance rho from the axis
            rho = math.sqrt(r_isco(a)**2 + a*a) + 0.4*k
            ang = 0.7*k
            x, y = rho*math.cos(ang), rho*math.sin(ang)
            # shader formulas
            rc = math.sqrt(x*x + y*y - a*a)
            Om = 1.0/(rc**1.5 + a)
            gtt = -(1.0 - 2.0/rc)
            gtph = -2.0*a/rc
            gphph = rc*rc + a*a + 2.0*a*a/rc
            ut = 1.0/math.sqrt(max(-(gtt + 2.0*Om*gtph + Om*Om*gphph), 1e-9))
            # independent evaluation in the KS metric
            u = (ut, -ut*Om*y, ut*Om*x, 0.0)
            F = ks_F(x, y, 0.0, a)
            ell = ks_l(x, y, 0.0, a)
            lu = u[0] + ell[0]*u[1] + ell[1]*u[2] + ell[2]*u[3]
            uu = -u[0]**2 + u[1]**2 + u[2]**2 + 2.0*F*lu*lu
            worst = max(worst, abs(uu + 1.0))
    return worst

def fast_step(state, k1, h, p0, a):
    def stage(derivative, distance):
        q = tuple(v + distance*d for v, d in zip(state, derivative))
        dx, dp = rhs_fast(*q, p0, a)
        return dx + dp

    k2 = stage(k1, 0.5*h)
    k3 = stage(k2, 0.5*h)
    k4 = stage(k3, h)
    return tuple(v + h/6*(d1 + 2*d2 + 2*d3 + d4)
                 for v, d1, d2, d3, d4 in zip(state, k1, k2, k3, k4))

def check_capture_rule(n=250):
    """Compare the shader capture rule with the finer reference trace."""
    import random
    random.seed(5)
    wrong = flagged_n = captured_n = escaped_n = exhausted_n = 0
    for _ in range(n):
        a = random.choice([0.0, 0.5, 0.7, 0.9, 0.998])
        rp, rph = 1.0 + math.sqrt(1.0 - a*a), r_photon(a)
        inc, R = random.uniform(-1.2, 1.2), 30.0
        cam = (0.0, -math.sqrt(R*R + a*a)*math.cos(inc), R*math.sin(inc))
        aim = (random.uniform(-9, 9), 0.0, random.uniform(-9, 9))
        d = [aim[i] - cam[i] for i in range(3)]
        nd = math.sqrt(sum(c*c for c in d))
        p0, p = init_ray(cam, tuple(-c/nd for c in d), a)
        s, prev, flagged = cam + p, 0.0, False

        for _ in range(40000):   # near-extremal spin spirals in slowly
            r = ks_aux(s[0], s[1], s[2], a)[3]
            if r < rph and r < prev:
                flagged = True
            if r < rp + 0.05*(rph - rp):
                captured_n += 1
                break
            if r > 60.0 and r > prev:
                escaped_n += 1
                wrong += flagged
                break
            prev = r
            dx, dp = rhs_fast(*s, p0, a)
            sp = math.hypot(*dx)
            h = -0.03*max(r - 0.8*rp, 0.02)/max(sp, 0.2)
            s = fast_step(s, dx + dp, h, p0, a)
        else:
            exhausted_n += 1
        flagged_n += flagged
    return wrong, flagged_n, captured_n, escaped_n, exhausted_n

def trace_shader_ray(cam, direction, a, accuracy, interactive=False, maxsteps=None):
    """Mirror shader ray geometry without gas opacity or pixel sampling."""
    p0, p = init_ray(cam, direction, a)
    rp, rph = 1.0 + math.sqrt(1.0 - a*a), r_photon(a)
    r_esc = max(80.0, 1.05*ks_aux(*cam, a)[3])
    scale = min(0.8/accuracy, 5.0)
    if interactive:
        steps = math.floor(max(150, min(2000, 484/scale)) + 0.5)
    else:
        scale = 1 + 0.075*(scale - 1) if scale > 1 else scale
        budget = 600 + 360*min(1.0, max(0.0, (a - 0.8)/0.19))
        steps = min(4096, math.floor(budget/min(scale, 1.0) + 0.5))
    if maxsteps is not None:
        steps = maxsteps
    s, prev = cam + p, 0.0
    for i in range(steps):
        r = ks_aux(*s[:3], a)[3]
        if r < rph and r < prev:
            return 'captured', i
        dx, dp = rhs_fast(*s, p0, a)
        if r > r_esc and sum(x*v for x, v in zip(s, dx)) < 0:
            return 'escaped', i
        prev = r
        h = -scale*min(6.0, max(0.006, 0.05*(r - 0.8*rp)))/max(math.hypot(*dx), 0.2)
        s = fast_step(s, dx + dp, h, p0, a)
    if steps > 0 and r > 12.0 and sum(x*v for x, v in zip(s, dx)) < 0:
        return 'outbound approximation', steps
    return 'exhausted', steps

def check_shader_rays():
    cases = (
        (0.0, -0.10, 0.1, False, 'captured'),
        (0.0, 0.00005, 0.1, False, 'escaped'),
        (0.0, 0.00001, 0.7, False, 'outbound approximation'),
        (0.7, 0.01, 0.7, False, 'escaped'),
        (0.998, -0.10, 0.7, False, 'exhausted'),
        (0.998, 0.10, 0.7, True, 'exhausted'),
        (0.998, 0.10, 0.1, False, 'escaped'),
        (0.998, 0.10, 0.7, False, 'escaped'),
        (0.998, 0.10, 3.0, False, 'escaped'),
    )
    ok = True
    for a, offset, accuracy, interactive, expected in cases:
        rph = r_photon(a)
        cam = (math.hypot(30*rph, a), 0.0, 0.0)
        target_b = (a + rph**1.5)*(1 + offset)
        lo, hi = 0.0, 0.7
        for _ in range(45):
            angle = 0.5*(lo + hi)
            direction = (math.cos(angle), math.sin(angle), 0.0)
            p0, p = init_ray(cam, direction, a)
            if cam[0]*p[1]/(-p0) < target_b:
                lo = angle
            else:
                hi = angle
        status, steps = trace_shader_ray(cam, direction, a, accuracy, interactive)
        good = status == expected
        ok &= good
        mode = 'preview' if interactive else 'settled'
        print(f"[8] {mode} a={a} b/b_crit={1 + offset:.5f} acc={accuracy} "
              f"{status} in {steps} steps (expected {expected}) ->", "PASS" if good else "FAIL")
    status, _ = trace_shader_ray((90.0, 0.0, 0.0), (1.0, 0.0, 0.0), 0.0, 0.7, maxsteps=1)
    good = status == 'exhausted'
    print(f"[8] one-step budget: {status} ->", "PASS" if good else "FAIL")
    return ok and good

if __name__ == '__main__':
    ok = True
    w = check_gradients()
    print(f"[1] gradient fd-check worst rel err: {w:.3e}  ->",
          "PASS" if w < 1e-5 else "FAIL")
    ok &= w < 1e-5

    w = check_fast_rhs()
    print(f"[1b] shader's compact force formula vs rhs(): {w:.3e} ->",
          "PASS" if w < 1e-11 else "FAIL")
    ok &= w < 1e-11

    w = check_zamo_norm()
    print(f"[2] ZAMO u.u = -1 & tetrad orthonormality worst err: {w:.3e} ->",
          "PASS" if w < 1e-6 else "FAIL")
    ok &= w < 1e-6

    for a in (0.0, 0.9, 0.998):
        for incl in (0.0, -0.15):
            st, hrel, lzrel = check_conservation(a, incl=incl)
            good = st in ('captured', 'escaped') and hrel < 1e-6 and lzrel < 1e-6
            tag = "equat" if incl == 0.0 else "incl "
            print(f"[3] a={a:<5} {tag} conservation: status={st} "
                  f"max|H|/E^2={hrel:.2e} max|dLz|/|Lz|={lzrel:.2e} ->",
                  "PASS" if good else "FAIL")
            ok &= good

    b0p = bcrit(0.0, retro=False)
    b0r = bcrit(0.0, retro=True)
    ref = 3.0*math.sqrt(3.0)
    good = abs(b0p - ref) < 0.02 and abs(b0r - ref) < 0.02
    print(f"[4] a=0   b_crit pro={b0p:.5f} retro={b0r:.5f} (ref {ref:.5f}) ->",
          "PASS" if good else "FAIL")
    ok &= good

    b1p = bcrit(1.0, retro=False)
    b1r = bcrit(1.0, retro=True)
    good = abs(b1p - 2.0) < 0.06 and abs(b1r - 7.0) < 0.06
    print(f"[4] a=1   b_crit pro~{b1p:.3f} (ref 2) retro={b1r:.5f} (ref 7) ->",
          "PASS" if good else "FAIL")
    ok &= good

    b9p = bcrit(0.9, retro=False)
    b9r = bcrit(0.9, retro=True)
    good = 2.4 < b9p < 3.3 and 6.0 < b9r < 6.9 and b9p < ref < b9r
    print(f"[4] a=0.9 b_crit pro={b9p:.5f} retro={b9r:.5f} (sanity range) ->",
          "PASS" if good else "FAIL")
    ok &= good

    res, err = redshift_axis_test2()
    if res and not err:
        rh, Lz, g, gexp = res
        good = rh >= r_isco(0.0) and abs(Lz) < 1e-6 and abs(g - gexp) < 5e-4
        print(f"[5] redshift on-axis a=0: r_hit={rh:.4f} Lz={Lz:.2e} "
              f"g={g:.6f} expected={gexp:.6f} ->", "PASS" if good else "FAIL")
        ok &= good
    else:
        print("[5] redshift on-axis a=0:", err or res, "-> FAIL")
        ok = False

    w = check_disc_orbits()
    print(f"[6] disc orbit u.u = -1 with spin, worst err: {w:.3e} ->",
          "PASS" if w < 1e-9 else "FAIL")
    ok &= w < 1e-9

    wrong, nflag, ncapture, nesc, exhausted = check_capture_rule()
    good = wrong == exhausted == 0 and nflag == ncapture > 0 and ncapture + nesc == 250
    print(f"[7] capture rule: {ncapture} captured, {nesc} escaped, "
          f"{exhausted} exhausted, {wrong} false captures ->", "PASS" if good else "FAIL")
    ok &= good

    ok &= check_shader_rays()

    print("\nALL CHECKS:", "PASS" if ok else "FAIL")
    raise SystemExit(0 if ok else 1)
