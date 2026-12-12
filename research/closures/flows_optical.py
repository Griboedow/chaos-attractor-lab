"""Interval shooting and first-event certificates for the ideal optical relays.

Python 3.12 and python-flint 0.9.0. The literals locate the centers of test
boxes. All shooting, crossing order and multiplier decisions use Arb.
"""
from pathlib import Path
import json
from flint import arb as A, arb_mat as Mat, ctx

ROOT = Path(__file__).resolve().parents[2]
# Target section after each flight (0 is minus and 3 is plus).
# Unknowns: the five free section coordinates and the flight durations.
TESTS = [
    (1026, [3,3,3,0,3,0], """
        1.459381651844939 0.4516432998280643 0.5348452041767757
        0.4978162662819421 0.48138851677657857
        0.41580097313401426 0.31114006403246014 0.16531606317188555
        0.42681517850420764 0.24632492317018165 0.2724889384316245""",
        None),
    (3054, [0,3,3,0], """
        0.7798972522812787 0.8685503321039794 0.8595868678460545
        -0.5129385197420165 0.8638681935047525
        0.02527774723343311 0.008753900737017269 0.023611403952968298
        0.1146724339927409""",
        [(-3.29,-3.28),(-1.20,-1.19)]),
    (3054, [0,3,3,0], """
        0.3835972296068255 0.8679417067537232 0.8507355747018355
        -0.22208710147671357 0.8556633630209426
        0.01543342945805467 0.016978625501813987 0.013682213311956242
        0.05624208689313102""",
        [(-14.29,-14.28),(-3.79,-3.78)]),
]


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def eye(n):
    return Mat(n,n,[int(i==j) for i in range(n) for j in range(n)])


def column(xs):
    return Mat(len(xs),1,xs)


def norm(matrix):
    return max(float(sum(abs(x) for x in row).upper()) for row in matrix.tolist())


def verify(case, events, text, unstable):
    data = json.loads((ROOT / f'results/light-operators/coupled-cpu-{case}.json').read_text(),
                      parse_float=str)
    k,b,dm,dp = (A(x).union(A(float(x))) for x in data["parameters"])
    # F = D' + D - W + U. Both archived states start exactly on x_-=dm.
    start = data["initial_state"]
    require(start[0]==data["parameters"][2], 'wrong initial section')
    _,v,hm,yp,w,hp = (A(z).union(A(float(z))) for z in start)
    y = yp-dp
    am,ap = k*(hm-dm)-b*v,k*(hp-yp)-b*w
    require(b>1 and 0<dm<1 and 0<dp<1 and abs(y)>0, 'optical identity')
    U = k*(int(y>0)-dm)*y
    flux = -y*am-y*v-am*w+ap*v+U
    lo = A('2.61') if case==1026 else A('60.39')
    require(lo<flux<lo+A('.01'), 'archived singularity exclusion')
    alpha = b/2
    w = (k-alpha**2).sqrt()
    gain = k/(k-b+1)
    threshold = {0:dm,3:dp}
    width = A('1e-10')
    center = [A(s) for s in text.split()]
    size = len(center)
    require(size==len(events)+5 and events[-1]==0, 'bad word')
    F = Mat([[0,1,0],[-k,-b,k],[0,0,-1]])
    L = Mat(6,6)
    for i in range(6):
        for j in range(6):
            if i//3==j//3:
                L[i,j] = F[i%3,j%3]

    def P(t):
        s,c = (w*t).sin_cos()
        e,h = (-alpha*t).exp(),(-t).exp()
        a,d = e*(c+alpha*s/w),e*s/w
        u,v = -k*d,e*(c-alpha*s/w)
        B = [[a,d,gain*(h-a+d)], [u,v,gain*(-h-u+v)], [0,0,h]]
        return Mat(6,6,[B[i%3][j%3] if i//3==j//3 else 0
                        for i in range(6) for j in range(6)])

    def shooting(z):
        x0 = column([dm,*z[:5]])
        eq = column([1,0,1,0,0,0])
        jumps = [x0-eq]
        flights = []
        values = []
        jac = []
        for i,axis in enumerate(events):
            t = z[5+i]
            x = eq
            D = Mat(6,size)
            for j, jump in enumerate(jumps):
                E = P(sum(z[5+j:6+i]))
                term = E*jump
                x = x+term
                v = L*term
                for r in range(6):
                    if j==0:
                        for c in range(5):
                            D[r,c] = E[r,c+1]
                    for s in range(j,i+1):
                        D[r,s+5] += v[r,0]
            values.append(x[axis,0]-threshold[axis])
            jac.append(D.tolist()[axis])
            flights.append((x,eq))
            new = Mat(eq.tolist())
            u = 3-axis
            new[u,0] = 1-eq[u,0]
            new[u+2,0] = new[u,0]
            jumps.append(eq-new)
            eq = new
        for r in range(1,6):
            values.append(x[r,0]-x0[r,0])
            D[r,r-1] -= 1
            jac.append(D.tolist()[r])
        return column(values),Mat(jac),flights

    require(center[2]>dp and center[0]>0, 'bad start')
    residual, J, _ = shooting(center)
    box = [x+A(0,width) for x in center]
    _, dJ, _ = shooting(box)
    C = J.mid().inv()
    defect = eye(size)-C*dJ
    update = C*residual
    delta = column([A(0,width)]*size)
    corr = defect*delta-update
    for row in defect.tolist():
        require(sum(abs(y) for y in row)<A('.5'), 'contraction')
    require(all(abs(y)<width for y in corr.entries()), ('shooting',corr))
    for _ in range(3):
        _, dJ, _ = shooting([x+y.union(A(0)) for x,y in zip(center,corr.entries())])
        corr = (eye(size)-C*dJ)*corr-update
    root = [x+y for x,y in zip(center,corr.entries())]
    _, _, flights = shooting(root)
    x0 = column([dm,*root[:5]])
    x = x0
    M = eye(6)
    prev = 0
    count = 0
    require(root[0]>0 and root[2]>dp, 'section')
    for axis,T,(end,eq) in zip(events,root[5:],flights):
        require(T>0, 'flight time')
        signs = {0:1-2*eq[3,0], 3:2*eq[0,0]-1}
        require(signs[prev]*x[prev+1,0]>0 and signs[axis]*end[axis+1,0]<0,
                'wrong crossing')
        # Strict signs on both sides of each interior time. Near a crossing
        # use monotonicity on the segment adjacent to its certified zero.
        todo = [(0,1)]
        while todo:
            i,n = todo.pop()
            state = eq+P(T*A(i).union(A(i+1))/n)*(x-eq)
            ok = True
            for j,s in signs.items():
                if s*(state[j,0]-threshold[j])>0:
                    continue
                if i==0 and j==prev and s*state[j+1,0]>0:
                    continue
                if i+1==n and j==axis and s*state[j+1,0]<0:
                    continue
                ok = False
            if ok:
                count += 1
            else:
                require(n<2**28, ('extra switch',case,axis,i,n,state))
                todo += [(2*i,2*n),(2*i+1,2*n)]
        f = L*(end-eq)
        row = Mat(1,6,[int(i==axis) for i in range(6)])
        M = (eye(6)-(f*row)/f[axis,0])*P(T)*M
        x,prev = end,axis
    D = Mat([row[1:] for row in M.tolist()[1:]])
    print('Case', case, 'period',sum(root[5:]),'flight cells',count)
    if unstable is None:
        Q = eye(5)
        for n in range(1,41):
            Q = D*Q
            if all(sum(abs(y) for y in row)<A('.9') for row in Q.tolist()):
                print('Attracting cycle. Derivative power',n,'row sums below 0.9')
                return
        raise ArithmeticError(('power bound',norm(D),norm(Q)))
    p = D.charpoly()
    for lo,hi in unstable:
        require(p(A(str(lo)))*p(A(str(hi)))<0, ('multiplier sign',lo,hi,p))
    print('Two unstable real multipliers:',unstable)


if __name__ == '__main__':
    ctx.prec = 180
    for test in TESTS:
        verify(*test)
