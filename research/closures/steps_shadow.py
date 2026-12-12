"""Binary symbolic dynamics for two overrelaxed Sinkhorn maps.

Python 3.12 with NumPy, SciPy and python-flint. Run in the source checkout.
The floating sparse solves only suggest centers and dyadic preconditioners.
Arb and integer matrix products perform all proof tests. See docs/step-closures.md.
"""
import json
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from flint import arb as A, ctx

if __package__:
    from .steps_sinkhorn import Iteration, ROOT, RUNS, dyadic, require, SEEDS, certify
else:
    from steps_sinkhorn import Iteration, ROOT, RUNS, dyadic, require, SEEDS, certify


W = 1024
H = 1 << 23
P = 1 << 25
S = H*P
EPS = A(2)**(-34)
LENGTH = {150:2960, 987:1520}


def approximate(row, X):
    """Floating proposals only. No directed rounding assumed here."""
    K = np.exp(np.asarray(row['log_kernel']))
    p,q,r = K[:,1]/K.sum(axis=1)
    (a,b),(c,d),(e,f) = K
    w,v = row["wx"],row["wy"]
    x,z,y = X.T
    t = np.expm1(y)
    h = np.log1p(p*t)
    U = (1-w)*x+w*(h-np.log1p(q*t))
    V = (1-w)*z+w*(h-np.log1p(r*t))
    X1, Z1 = np.exp(U),np.exp(V)
    l, rr = a+c*X1+e*Z1,b+d*X1+f*Z1
    Y = (1-v)*y+v*(np.log(K[:,1].sum()/K[:,0].sum())+np.log(l/rr))
    J = np.zeros((len(X),3,3))
    J[:,0,0] = J[:,1,1] = 1-w
    dh = p*(t+1)/(1+p*t)
    J[:,0,2] = w*(dh-q*(t+1)/(1+q*t))
    J[:,1,2] = w*(dh-r*(t+1)/(1+r*t))
    J[:,2,:] = v*((c*X1/l-d*X1/rr)[:,None]*J[:,0,:] +
                  (e*Z1/l-f*Z1/rr)[:,None]*J[:,1,:])
    J[:,2,2] += 1-v
    return np.stack((U,V,Y),axis=1),J


def system(frame, J):
    """Three boundary conditions, then three recurrence equations per step."""
    n = len(J)
    rows = np.concatenate([np.arange(3,3*n+3).repeat(3), np.arange(3,3*n+3),
                           np.arange(3).repeat(3)])
    cols = np.concatenate([np.repeat(np.arange(3*n).reshape(-1,3),3,axis=0).ravel(),
                           np.arange(3,3*n+3), np.arange(3), np.tile(np.arange(3*n,3*n+3),2)])
    vals = np.concatenate([-J.ravel(),np.ones(3*n),frame.ravel()])
    return csc_matrix((vals,[rows,cols]),shape=(3*n+3,3*n+3))


def templates(row, data):
    n = LENGTH[row['case']]
    frame = np.array(data['frame'], dtype=np.int64)
    require(frame.shape==(3,3) and np.all((frame>=-H)&(frame<=H)), "bad frame")
    (a,b,c),(d,e,f),(g,h,k) = frame.tolist()
    require(a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)!=0, "singular frame")
    L = frame/H
    period = np.array(data["period"])
    repeat = lambda m: np.tile(period,(m,1))
    first = np.vstack([repeat(n//40), period[0]])
    second = np.vstack([repeat(data["before"]), data["excursion"],
                        repeat(data["after"]), period[0]])
    require(first.shape==second.shape==(n+1,3), "template lengths")
    for _ in range(7):
        y,J = approximate(row,second[:-1])
        mismatch = np.r_[L[0]@(second[0]-period[0]), L[1:]@(second[-1]-period[0]),
                         (second[1:]-y).ravel()]
        second -= splu(system(L,J)).solve(mismatch).reshape(-1,3)
    return frame, [first,second]


def centered(m, paths, frame):
    """Arb checks of all internal and boundary defects and partial derivatives."""
    centers = [[[dyadic(float(x)) for x in t] for t in X] for X in paths]
    T = [[A(k)/H for k in r] for r in frame.tolist()]
    for path in centers:
        for alt in centers:
            for direction in T:
                err = sum(t*(x-y) for t,x,y in zip(direction,path[0],alt[-1]))
                require(abs(err)<EPS/4, "boundary mismatch")
    require(any(abs(x-y)>A(1)/5 for a,b in zip(*centers)
                for x,y in zip(a,b)), "indistinct paths")
    require(m.a < A("1.11") and m.alpha < A("2.11") and m.beta < 2, "derivative constants")
    require(A(3)/H+45*100*EPS < A("1e-6"), "Jacobian rounding bound")
    for path in centers:
        nearest=[]
        for x,y in zip(path,path[1:]):
            f,J = m.step(x)
            require(all(abs(j-k)<EPS/(4*W) for j,k in zip(f,y)), "internal mismatch")
            D = []
            for v in J.entries():
                j = round(float(v)*H)
                require(abs(j)<10*H and abs(v*H-j)<1, "derivative rounding")
                D.append(j)
            nearest.append(D)
        yield np.array(nearest,dtype=np.int64).reshape(-1,3,3)


def prove_inverse(D, frame, batch=48):
    """B = M/P, all row norms and the residual of B checked with integers."""
    n = len(D)
    size=3*(n+1)
    require(size < 10000 and 3<=batch<=64, "size guard")
    lu = splu(system(frame/H,D/H))
    # Weighted absolute row sums. The first three input columns are boundary
    # variables, so they have weight W relative to interior inputs.
    bound = np.zeros(size, dtype=np.int64)
    residual = np.zeros(size, dtype=np.int64)
    transfer = np.zeros(3, dtype=np.int64)
    for start in range(0,size,batch):
        end=min(start+batch,size)
        j = np.arange(start,end)
        E = np.zeros((size,len(j)),order='F')
        E[j,j-start] = 1
        candidate = np.rint(lu.solve(E)*P)
        require(np.all(np.abs(candidate)<400*P), "inverse entry size")
        M = candidate.astype(np.int64)
        weights = np.where(j<3, W, 1)
        bound += np.abs(M)@weights
        require(np.all(bound<=100*P*W), "inverse row norm")
        U = M.reshape(n+1,3,-1)
        # Each product fits int64. A recurrence entry is at most
        # (1+3*10)*400*S + S in absolute value, including the identity.
        R = np.empty_like(M)
        R[0,:] = frame[0]@U[0]
        R[1:3,:] = frame[1:]@U[-1]
        R[3:,:] = (H*U[1:]-D@U[:-1]).reshape(3*n,-1)
        R[j,j-start] -= S
        C = np.empty_like(R[:3])
        C[0,:] = frame[0]@U[-1]
        C[1:3,:] = frame[1:]@U[0]
        require(np.all(np.abs(R)<S) and np.all(np.abs(C)<np.where(j<3,S,256*S)),
                "residual entry size")
        # A chunk contributes < (3*1024+64*256)*S to any row. Previously
        # accumulated sums are checked after every chunk and below W*S.
        residual += np.abs(R)@weights
        transfer += np.abs(C)@weights
        require(np.all(residual[3:]<S//3), "internal residual")
        require(np.all(residual[:3]<W*S//12), "boundary residual")
        require(np.all(transfer<W*S//4), "transferred boundary norm")
    return (float(bound.max())/(W*P), float(residual[3:].max())/S,
            float(residual[:3].max())/(W*S), float(transfer.max())/(W*S))


def verify(row):
    case = row['case']
    data = json.loads((ROOT/f"records/steps-{case}.json").read_text(encoding="utf-8"))
    require(data['case']==case, "parameter mismatch")
    frame, paths = templates(row, data)
    print("Case",case,"length",LENGTH[case],flush=True)
    # Anchor template A to the validated period-40 saddle, with two unstable
    # directions. All comparisons use exact binary64 centers or Arb balls.
    ctx.prec = 880
    cycle = certify(Iteration(row),40,SEEDS[case][40],expected=2)
    for i, t in enumerate(paths[0]):
        require(all(abs(x-dyadic(float(y)))<EPS for x,y in zip(cycle[i%40],t)),
                "period-40 anchor")
    ctx.prec = 128
    for name,D in zip("AB",centered(Iteration(row),paths,frame),strict=True):
        print(name, "inverse, residuals, transfer", prove_inverse(D,frame),flush=True)


if __name__=="__main__":
    ctx.prec = 128
    rows = json.loads(RUNS.read_text(encoding="utf-8"))["runs"]
    require([r["case"] for r in rows]==[150,987], "source identifiers")
    for row in rows:
        verify(row)
