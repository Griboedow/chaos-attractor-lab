"""Global period-two analysis, outer escape and rigorous higher returns.

Run from the root with python-flint 0.9.0. All decisive tests use Arb intervals.
See docs/step-closures.md.
"""
import json
from pathlib import Path
from flint import arb as A, arb_mat as Mat, ctx

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT/"results/sinkhorn-unequal-rates/selected-100m/3x2-rows0000.json"


def require(test, message):
    if not test:
        raise ValueError(message)


def dyadic(x):
    p, q = x.as_integer_ratio()
    return A(p)/q


class Iteration:
    def __init__(self, row=None):
        if row is None:
            self.alpha, self.beta = A(4039)/2000, A(19)/10
            self.K = [[A(2), A(4)], [A(3), A(0)], [A(0), A(3)]]
        else:
            self.alpha, self.beta = dyadic(row["wx"]), dyadic(row["wy"])
            self.K = [[dyadic(x).exp() for x in r] for r in row["log_kernel"]]
        self.p = [b/(a+b) for a,b in self.K]
        self.C = (sum(r[1] for r in self.K)/sum(r[0] for r in self.K)).log()
        self.a, self.b = self.alpha-1, self.beta-1

    def rows(self, y):
        v = y.exp()
        u = [1-p+p*v for p in self.p]
        t = [p*v/h for p,h in zip(self.p,u)]
        return [(u[0]/u[j]).log() for j in (1,2)], [t[0]-t[j] for j in (1,2)]

    def columns(self, x, z):
        X, Z = x.exp(), z.exp()
        (a,b),(c,d),(e,f) = self.K
        l, r = a+c*X+e*Z, b+d*X+f*Z
        return self.C+(l/r).log(), [c*X/l-d*X/r, e*Z/l-f*Z/r]

    def step(self, u):
        x,z,y = u
        (f,g),(h,k) = self.rows(y)
        X,Z = -self.a*x+self.alpha*f, -self.a*z+self.alpha*g
        G,(p,q) = self.columns(X,Z)
        Y = -self.b*y+self.beta*G
        h,k,p,q = self.alpha*h, self.alpha*k, self.beta*p, self.beta*q
        return [X,Z,Y], Mat([[-self.a,0,h],[0,-self.a,k],
                            [-self.a*p,-self.a*q,-self.b+p*h+q*k]])


def two(m):
    """Force every distinct two-cycle into the far box and check contraction."""
    w, v, p = m.alpha, m.beta, m.p
    a, b = m.a, m.b
    c, d = 1/(w-2), v/(2-v)
    require(9 < c < 51 and 8 < d < 20 and p[1] < p[0] < p[2], "order")
    ell = [(r[0]/r[1]).log()+m.C for r in m.K]
    require(-13 < ell[2] < ell[0] < ell[1] < 13, "column limits")
    for j in range(-128,128):
        t = A(2*j+1,1)/256
        (_, _), (fx,fz) = m.rows(t)
        _, (gx,gz) = m.columns(t,-t)
        require(fx > A(1)/8 and -fz > A(1)/8, "row slopes")
        require(gx-gz > A(1)/4, "column slope")
    for s in (-1,1):
        (f,g), _ = m.rows(A(s))
        require(s*c*f > 4 and -s*c*g > 3, "unit separation")
        require(s*m.columns(A(4*s),A(-3*s))[0] > 3, "column separation")
    (lo,lz), _ = m.rows(A(-24))
    (hi,hz), _ = m.rows(A(24))
    require(c*(hi-lo) > 50 and c*(lz-hz) > 50, "remote row separation")
    # Uniform row derivatives beyond |y|=23 and limiting F_1 error at |y|>=24.
    # Column derivatives beyond |x|,|z|>=49 with opposite signs.
    u = A(-23).exp()
    for j in (1,2):
        for vals in (p, [1-t for t in p]):
            err = u*sum((1-vals[i])/vals[i] for i in (0,j))
            require(err < A("0.001"), "tail slope")
            if j == 1:
                require(err/A(1).exp() < A("0.000001"), "tail row gap")
    for i in (1,2):
        # For each column, every other row weight is tiny relative to row i.
        t = A(-49).exp()
        leakage = sum((m.K[0][j]*t + m.K[3-i][j]*t*t)/m.K[i][j] for j in (0,1))
        require(2*leakage < A("1e-12"), "tail column gradient")
    require(d*(1+2*c)*A("0.001")*A("1e-12") < A("1e-10"), "contraction")
    # Root location in the column coordinates using the extreme G limits.
    Y = [((1+s*d)*ell[1]+(1-s*d)*ell[2])/2 for s in (-1,1)]
    for sign, y in zip((-1,1),Y):
        require(sign*y > 25, "outer column location")
    require(a > A("1.019") and b < A("0.901") and w < 3 and v < 2, "rates")
    require((1+2*c)*A("0.000001") < A("0.001"), "escape reach")
    require(A("1.01")/a + w/a*A("0.001") < 1 and
            b + v*A("1e-12") < 1, "boundary-value contraction")
    print("Sole period-two column coordinates within 1e-9 of", [float(t) for t in Y])



# Seeds guide the search only. The proof reruns the entire interval calculation.
SEEDS = {
    150: {
        4: "0.3422760571862357 -0.7029485220973618 0.45930088269649794",
        6: "-0.06405827078540961 4.108881095647636 -3.1977426216845597",
        8: "-2.1259449132490986 0.6943867275408008 -0.5847395106650543",
        12: "0.1810351937941642 0.6434472204857211 0.5400570304836414",
        40: "-1.3751340108548489 0.8439136379425183 -0.7203828899621132",
        80: "0.10036827359153959 0.5147629543583719 0.5729501533515236",
    },
    987: {
        24: "-0.7168210369192477 -1.0687528137977245 -0.019440767689110034",
        28: "-0.529967453018585 -0.9857347394635052 -0.0037278686673906064",
        40: "-0.5449527485470393 -0.37061759366825475 -0.11671202092148256",
        76: "-0.4789195829778379 -0.6052565376657206 0.016822168485909842",
    },
    "sparse": {
        138: "0.355208060102801 0.536474690616847 -0.038411804207109844",
        278: "0.479837492762523 0.6675195202507255 -0.002284540858523192",
    },
}


def orbit(m, u, n):
    jac = Mat([[1,0,0],[0,1,0],[0,0,1]])
    states = []
    for _ in range(n):
        states.append(u)
        u, J = m.step(u)
        jac = J*jac
    return u, jac, states


def diag3():
    return Mat([[1,0,0],[0,1,0],[0,0,1]])


def delta(u, v):
    return Mat([[x-y] for x,y in zip(u,v)])


def stability(D):
    # Map the unit disk to the open left half-plane by s=(z-1)/(z+1).
    # Cubic Routh array first column counts roots in the right half-plane.
    q0, q1, q2, q3 = D.charpoly().coeffs()
    a0 = q0+q1+q2+q3
    a1 = -3*q0-q1+q2+3*q3
    a2 = 3*q0-q1-q2+3*q3
    a3 = -q0+q1-q2+q3
    signs=[]
    for val in (a3,a2,(a2*a1-a3*a0)/a2,a0):
        require(val > 0 or val < 0, "Routh sign unresolved")
        signs.append(1 if val > 0 else -1)
    return sum(i!=j for i,j in zip(signs,signs[1:]))


def certify(m, n, seed, expected=None):
    p = [A(t).mid() for t in seed.split()]
    I = diag3()
    for _ in range(7):
        v,J,_ = orbit(m,p,n)
        q = (J-I).solve(delta(v,p))
        p = [(x-q[i,0]).mid() for i,x in enumerate(p)]
    # The preconditioner and center are dyadic points. The input box
    # encloses the ideal infinity ball of radius r.
    v,J,_ = orbit(m,p,n)
    B = (J-I).inv().mid()
    r = A(2)**(-(4*n+80))
    shift = B*delta(v,p)
    X = [x+A(0,r) for x in p]
    _,D,Z = orbit(m,X,n)
    L = I-B*(D-I)
    require(all(abs(x) < r/4 for x in shift.entries()), "Newton shift")
    require(all(sum(abs(x) for x in row) < A(1)/4 for row in L.tolist()), "contraction")
    for d in range(1,n):
        if n%d == 0:
            require(any(abs(x)>0 for x in delta(Z[d],X).entries()), "period divisor")
    unstable = stability(D)
    if expected is not None:
        require(unstable==expected, "saddle index")
    print("Period",n,"unstable", unstable, "near", [float(t) for t in p])
    return Z


def phase(states):
    # All constants are the decimal rationals in the archived classifier.
    def dot(u,v):
        return sum(a*A(b) for a,b in zip(u,v.split()))

    def decide(x,t):
        require(x < t or x > t, "threshold ambiguity")
        return x > t

    n = len(states)
    vote=0
    for i in range(1000):
        val=dot(states[i%n],"9.0413057113 16.6581047648 -0.7839534600")
        code=0 if decide(val,A("1.7239426096")) else 1
        vote+=1 if i%2==code else -1
    require(vote != 0, "parity alignment")
    directions = ["9.5321383451 -6.8051391366 -12.5212672795",
                  "-6.2900956803 5.7301053976 1.1515290807"]
    hi = [A("0.4765420257"),A("-0.1640339899")]
    lo = [A("-0.0518565981"),A("-0.6720895127")]
    low = [A("0.308"),A("0.400"),A("-0.030")]
    high = [A("0.327"),A("0.444"),A("-0.021")]
    previous = [None,None]
    flips, markers = [[],[]], []
    for i in range(-n,n):
        j = i%2 ^ (vote<0)
        u = states[i%n]
        score = dot(u, directions[j])
        if decide(score,hi[j]):
            bit=0
        elif not decide(score,lo[j]):
            bit=1
        else:
            bit=None
        if bit is not None:
            current = bit ^ ((i//2)&1)
            if i>=0 and previous[j] is not None and current!=previous[j]:
                flips[j].append(i)
            previous[j]=current
        if i<0 or any(x<l or x>h for x,l,h in zip(u,low,high)):
            continue
        require(all(l<x<h for x,l,h in zip(u,low,high)), "marker ambiguity")
        dist2=sum((x-y)**2 for x,y in zip(u,states[(i+4)%n]))
        if not decide(dist2,A("0.0452")**2):
            markers.append(i)
    expected={138:([[12],[15]],[128]),278:([[136],[135]],[118])}
    require((flips,markers)==expected[n], "phase report")
    print("Phase changes",flips,"markers",markers)


if __name__ == "__main__":
    runs = json.loads(RUNS.read_text(encoding="utf-8"))["runs"]
    require([r["case"] for r in runs] == [150,987], "source identifiers")
    for case, seeds in SEEDS.items():
        row = next((r for r in runs if r['case']==case), None)
        print(case)
        if row is not None:
            ctx.prec = 256
            two(Iteration(row))
        for n, seed in seeds.items():
            ctx.prec = 12*n+400
            Z = certify(Iteration(row), n, seed, expected=1 if case==150 and n in (8,12) else 2)
            if case == "sparse":
                phase(Z)
