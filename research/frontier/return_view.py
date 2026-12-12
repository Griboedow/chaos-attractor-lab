"""Small diagnostic table for the normalized return diagram on the website.

For each window use its exact dyadic midpoint B, transverse coordinates zero
and 65 initial positions in the certified box. Store normalized outputs in
millionths. The precision and the final radius test are independent of the
interval proof over the box in cascade.py.
"""
import argparse
from fractions import Fraction
import json

from cascade import A, DATA, ctx, prepare, require

OUT = DATA.with_name('frontier-return-view.json')


def record(entry):
    k = entry[0]
    _,scale,_ = prepare(entry)
    ctx.prec = 12*k+200
    H = 1 << (7*k+80)
    B,x,y,z,u,v = [A(int(n,16))/H for n in entry[1:]]
    values = []
    a = -(A(1)/4).asin()
    for i in range(65):
        w = (A(-949)+A(3799)*i/64)/1000
        X,Y,Z = x+scale*w*u,y+scale*w*v,z+scale*w
        for _ in range(k):
            s,c = (B*Z+a).sin_cos()
            X,Y,Z = Z/4,((3+X)*c-Y*s)/4,((3+X)*s+Y*c)/4
        projected = (Z-z)/scale
        q = int(round(1000000*float(projected)))
        require(abs(projected-A(q)/1000000)<A(1)/1000000,(k,i,'diagram accuracy'))
        values.append(q)
    delta = Fraction(int(entry[1],16),H)-Fraction(4.164316659596123)
    return dict(id=k,scale=float(scale),b=float(B),offset=float(delta),values=values)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    rows = [record(entry) for entry in json.loads(DATA.read_text())]
    if args.write:
        OUT.write_text('[\n'+',\n'.join('  '+json.dumps(row) for row in rows)+'\n]\n')
    else:
        require(json.loads(OUT.read_text())==rows,'stale return view')
    print(len(rows),'bounded diagnostic curves of 65 samples each')
