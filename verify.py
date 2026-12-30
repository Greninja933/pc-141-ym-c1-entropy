"""Rational checks for the PC-141 YM-C1 estimates. No optimizer or external data."""
from fractions import Fraction as F
from math import factorial
from walks import codegrees, compute


def demand(condition, label):
    if not condition:
        raise ArithmeticError(str(label))


def spin_ratio(d, x):
    lower, upper = F(0), F(1, d+16)
    for k in range(d+14, d-1, -2):
        lower, upper = 1/(k+x*upper), 1/(k+x*lower)
    return lower, upper


def exp_lower(x):
    demand(x >= 0, "nonnegative exponent")
    return sum(x**m/factorial(m) for m in range(33))


def exp_upper(x):
    demand(0 <= x < 34, "exponential tail")
    return exp_lower(x) + x**33/factorial(33)/(1-x/34)


K = F("1.015")
C = F("1.302")
R = F(17, 3)
DM = F(".36")
P0 = F(".2254")
OB = F(".052")
ETA = F(".93")
TH = F(".4")
DEC = F(".56")
KILL = F(".985")
PEAK = F(".47")
GRID = 500
CELLS = 19 * GRID
ROWS = [
    (".720", ".9972", ".322",  ".18255", 780,   70_000_000_000),
    (".721", ".9985", ".323",  ".18300", 1900, 130_000_000_000),
    (".722", ".9997", ".3235", ".18340", 13000, 700_000_000_000),
]


def spin_check():
    for index in range(CELLS):
        left, right = F(index, GRID), F(index+1, GRID)
        (q, Q), (h, H), (j, J) = [
            (spin_ratio(d, right)[0], spin_ratio(d, left)[1]) for d in (4, 6, 8)]
        u, U = left*q*q, right*Q*Q
        p, pmax = 1-3*Q-U, 1-3*q-u
        z, Z = 1-2*H-right*H*H, 1-2*h-left*h*h
        bmax = Z-3*h
        xi = max(0, 1-right*(Q-h))
        aa = max(abs(3*q*(q-H)-2*Q*pmax), abs(3*Q*(Q-h)-2*q*p))
        bb = Q*(Q-h)
        # Bernstein coefficients of the third-moment comparison.
        k2 = F(".42")**2
        checks = {
            "positive": q > H > 0 and p > 0 and z-3*H > 0,
            "sphere mean": U < PEAK and 16*Q*Q*U < F(".191"),
            "mean denominator": 8*h+left*h*h > C,
            "scalar loss": 12*h+8*(K-1)+(K-1)*left*h > 16*J,
            "direction": 16*q*q*(q-H+F(".15")*q*xi**2) > F(".083")-F(".0062")*left,
            "longitudinal": p + DM*u > P0,
            "ball": z > F(".44") and right*H*H < F(".55")**2 and 1-2*h < F(".76"),
            "ball trace": H*H-h*j/3 < PEAK*q*q and h*h-H*J/3 > 0,
            "ball variance": 4*H*(2*J-h) < F(1,17),
            "sphere Frobenius": 3*Q*Q+pmax**2 < F(".276")*(1-U)**2,
            "ball Frobenius": 3*H*H+bmax**2 < F(".276")*z*z,
            "third moment": min(k2*q*q-right*bb*bb,
                                k2*p*p-right*aa*aa,
                                k2*p*q-right*(aa*bb+2*bb*bb)) > 0,
        }
        for name, passed in checks.items():
            demand(passed, (name, index))
    print(f"Tilted spin checks: {CELLS} closed rational intervals on [0,19]")


def losses(s):
    demand(36*s <= 19 and s/12 < F(".045"), "field domain")
    demand(F("5.76")+F(3,17) < F("5.94"), "diagonal variance")
    demand(2*F(".276")*F(5,6) == F(".46"), "Frobenius")
    lo = F("2.29")
    d = 12/s+4*K
    # e(V) is convex, and e(V)/V >= -1.70 K by AM-GM.
    def e(x):
        return K*(F("5.94")-5*x+F(".46")*x*x)
    demand(max(e(lo),e(R)) < 0 and 4*F("5.94")*F(".46") > F("3.3")**2,
           "shift comparison")
    demand((d-F("3.4")*K)/(d+K*(R+2))**2 > F(".019"), "shift slope")

    def f(z):
        return z/(12/s+K*(F("1.46")*z-1+F("5.94")/z))
    # x^2 / (A x^2 + B x + D): second derivative sign D^2-3AD x^2-AB x^3.
    A, B, D = F("1.46")*K, 12/s-K, F("5.94")*K
    demand(B>0 and D**2 < 3*A*D*lo**2 + A*B*lo**3, "concavity")
    demand((B*lo**2+2*D*lo)/(A*lo**2+B*lo+D)**2 < F(".045"), "Lipschitz")
    demand(F(".53")*F("4.5")-F(".09")>=lo and
           F(".53")*6-F(".09") >= 3, "minimum traces")

    # The direction is frozen after the ball draw.
    n = F("2.965")
    demand(F("1.415")**2>2 and F(".69")**2>PEAK and F(".82")**2>F(2,3)
           and 4*F(".62")**2*F(2,3)>1, "roots and tangent")
    coeff = F(".0062")*s
    cost = lambda x, t: x+7+F(".84")*(t+F(".69"))+(4*x+1+5*PEAK)/10
    demand(coeff*max(n*n+15,cost(n*n,n)) < F(".083"), "direction positivity")
    demand(F(".083")-coeff*cost(F(2,3), F(".82")) >= OB and
           coeff*(1+F(".84")*F(".62")+F(".4")) < F(".0064"), "direction average")
    demand(F(".019")>F(".0064")*s*F(5,4) and F(".038")>s*OB*F(5,4),
           "absorption")

    # Four private inputs.
    demand(8*PEAK+F(3,17) < 4 and 12/s > 5*K, "private variance")
    def private(z):
        return z/(12/s+K*(z+F("1.5")+4/z))
    x = 4*F(".53")-F(".09")
    # Derivative is bounded by s/12 since 12/s multiplies
    # 12/s+1.5K+8K/z and the denominator is (12/s+1.5K+4K/z+Kz)^2.
    demand(1-private(x)<ETA and F(".91")*(1-private(x))>6*F(".53")*s/12,
           "private inputs")
    return f


def path_check(a, y, v):
    s, rho = a*a, y*y
    b = 9*s/4
    r = rho/b
    h0 = 1-DEC*(PEAK-v)
    f = losses(s)
    demand(0 < v < PEAK and 0<y<1 and F(1,2)<r<1 and
           F(".91")<h0<1 and 0<TH<1 and 0<KILL<1, "path domain")
    demand(b/(rho*v*h0) < 4, "norm conversion")
    demand(5/(6*h0*KILL)<ETA and 1-h0/6 < min(r,ETA), "damped weights")
    demand(F("4.5")/(6*h0*KILL)<r and
           (1-f(F("2.29")))*5/(6*h0*KILL)<r, "boundary rows")
    slope = (f(R)-f(3))/(R-3)
    L = slope+F(".045")*F(".53")+OB*s*P0
    cost = 6*(slope+OB*s*DM)
    base = (1-f(R)+slope*(5*v+PEAK*(1-r)/C)-OB*s*5*(P0-DM*v))
    demand(1-f(R)-OB*s*5*P0+slope*PEAK*(1-2*r)/C>0, "mass coefficient")
    demand(slope>0 and L<base*h0/6 and cost<base*DEC*(1-TH), "spatial payment")
    demand(base < r, "path contraction")
    z = ETA*6*s/r
    arg = z*(1+5*v)
    value = arg/(16+C*arg)
    derivative = 5*z*16/(16+C*arg)**2
    demand(F(".191")/r < v and value < v and derivative < TH, "field contraction")
    print("  mass, moment, spatial slacks:",
          *[f"{float(x):.9f}" for x in (r-base, v-value, base*DEC*(1-TH)-cost)])
    return 1/(3*(1-y))


def marginal(a, t, diag, cap):
    s, kt = a*a, F(".672")
    penalty = (2*(1+s/24)/3)**2
    color = F(".551")
    demand(color**3 > F(1,6) and 2*color < 1+penalty and
           (1+penalty+color)/3 < kt and penalty < 1, "tree comparison")
    l = max(diag)
    z = 25*t*t
    demand(0<z<1 and t>0 and l==16, "tail ratio")
    tail = 12*cap*t**l*z/(1-z)
    A = 12*sum(v*t**m for m,v in diag.items()) + tail
    B = 12*sum(m*v*t**m for m,v in diag.items()) + tail*(l+2/(1-z))
    demand(kt*B<1 and a*spin_ratio(4,s)[1]*exp_upper(kt*A)<t, "tree sums")
    H = 4*B/(1-kt*B)
    z = 4*A
    G = F(28,15)*(3-z+z*z/2-z**3/6)-H
    demand(G>F(1,4) and H>2, "invariant entropy estimate")
    print("  A, B, H, lower G:", *[f"{float(x):.9f}" for x in (A,B,H,G)])
    return G,H


def conclusion(a, y, CF, G, H, target, entropy):
    s = a*a
    m = F(".30")
    z = 6*s*(1+5*m)
    demand(z/(16+C*z)<m, "equilibrium spin")
    J = H+12*a*(m+a/4*(1-m))
    x = (target-CF)*G-1-J*CF
    demand(x>0 and x*x>4*J*CF and 3*target>=32, "Poincare")
    # Sum of the spatial weights after averaging pin orders.
    gap = 1-y
    demand(exp_lower(F(9))*gap > 1 and 2*3**4*factorial(4)==3888, "random ordering")
    budget = 3888 + 6*5*9/(1-KILL)
    demand(budget==21888, "visits")
    cr = F(".82")
    demand(cr**2>F(2,3) and F("1.48")**2>1+(3*a/2)**2 and
           exp_upper(12*a)<5800, "entropy factors")
    Rmix = cr*12*a*(1+2*F("1.48")/gap)
    DB = F(8)
    demand(4+1/G <= DB, "gauge orbit cost")
    norm_squared = (cr*2*a)**2*budget/gap
    room = (entropy-2*DB*(1+Rmix**2))/5800-1-norm_squared
    demand(room>0 and room**2>4*norm_squared, "log-Sobolev")
    print(f"  certified arithmetic: C <= {target}, D <= {entropy}")


def main():
    spin_check()
    domains = codegrees()
    demand(domains==(512,2), "common neighbors")
    print("Local geometry cases and largest codegree:", *domains)
    diag, cap = compute()
    demand(diag=={4:1,6:29,8:369,10:7908,12:182289,14:4239736,16:102864929}
           and cap==104962792, "walks")
    print("Return bounds:", diag)
    print("Any entry at length 16:", cap)
    for aa, yy, vv, tt, target, entropy in ROWS:
        print("Wilson cap", aa)
        a, y, v, t = map(F, (aa,yy,vv,tt))
        CF = path_check(a,y,v)
        G, H = marginal(a,t,diag,cap)
        conclusion(a,y,CF,G,H,target,entropy)
    print("All finite comparisons passed. The analytic proof requires review.")


if __name__ == "__main__":
    main()
