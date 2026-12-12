"""Case 847. Two separated return bands and lower bounds on inverse separation."""
from optimizer_crown import A, DATA, Matrix, column, ctx, json, require, wings


def constants(parameters):
    b, c, e = parameters
    a = 1-b
    require((1+a*A("3.1"))/b < 9)
    d, low, high = a*c/b, A(".075"), A(".23")
    require(d > (1+c/b)*high)
    require((d-(1+c)*low-low**2)/A(".04") < 17)
    require(17/c < 40)
    require(((1+a*(1+1/low+17/low))/b+40*a)/b < 1300)
    rate = A(".0407")
    w = (-rate*A(11700).log()).exp()
    require(w+w**3 > 1)


def verify(index, parameters):
    b, c, e = parameters
    a = 1-b
    center, frame, r, h, _, strips = wings.CASES[847]
    Z, B, R, H = column(*center, 0), Matrix(frame), A(r), A(h)
    C = B.inv()
    strip = strips[index]
    steps, orientation, _, lo, hi = strip
    require((index, steps) in [(7, 3), (8, 9)])
    wings.verify(Z, B, C, R, H, parameters, strip)
    left, right = A(lo), A(hi)
    basis = wings.frames(Z, B, (left+right)/2, parameters, steps)
    signs = [1, -1, 0, 1, -1, 0, -1, 1, 0]

    def cell(t, y):
        residual = column(t-t.mid(), y-y.mid())
        z = Z+B*column(t.mid(), y.mid(), 0)
        J = Matrix([[1, 0], [0, 1], [0, 0]])
        phases = []
        for P, Q, inverse in basis:
            point = z+P*J*residual
            D = wings.update(point, parameters)
            z = wings.update(z, parameters, False)
            if D is None or z is None:
                return False
            J = (inverse*D*P)*J
            phases.append((point, z+Q*J*residual))
        T, Y, _ = C*(orientation*z-Z)+C*Q*J*residual*orientation
        if abs(T) > R:
            return True
        gap = Y-A(".57")*T*T
        if index == 7 and not gap > A("-.002"):
            return False
        if index == 8 and not gap < A("-.0025"):
            return False
        for i, (before, after) in enumerate(phases):
            x, _, u = before
            X, M, U = after
            if i % 3 == 2:
                if not abs(x)+e < c*u:
                    return False
                X *= signs[i-1]
                M *= signs[i-1]
                if not (A(".075") < U < A(".23") and abs(M) < A(".075")
                        and 3*U/c-X-e > 0):
                    return False
                if not 3*U*U/c-2*e*U+X*(a*c/b-2*U)-M*(1+c/b) > A(".04"):
                    return False
            else:
                if not signs[i]*x+e > c*u:
                    return False
                if i % 3 == 0 and not (U < A(".55") and 2*U-e-signs[i]*X > A(".5")):
                    return False
        return True

    queue = [(left, right, -H, H)]
    count = 0
    while queue:
        p, q, l, u = queue.pop()
        count += 1
        if cell(p.union(q), l.union(u)):
            continue
        require(q-p+u-l > A("1e-10"))
        if q-p > (u-l)/5:
            queue.extend([(p, (p+q)/2, l, u), ((p+q)/2, q, l, u)])
        else:
            queue.extend([(p, q, l, (l+u)/2), (p, q, (l+u)/2, u)])
    print(steps, "updates,", count, "boxes")


def main():
    ctx.prec = 160
    row = json.loads((DATA / "render/analysis.json").read_text())["runs"][0]
    require(row["id"] == 847)
    parameters = [A(t)+A(0, "1e-15") for t in row["parameters"]]
    constants(parameters)
    verify(7, parameters)
    verify(8, parameters)
    print("Crown attracting set. Hausdorff dimension > 1.0407.")


if __name__ == "__main__":
    main()
