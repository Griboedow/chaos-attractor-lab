"""Reproduce the two-basin graph from exact real initial states.

Each stored value is a clipped base-ten logarithm of Euclidean distance
to the sink, in thousandths. Each plotted value has error under 0.001.
"""
import argparse
import json

from islands import A, DATA, ctx, fields, require, vector, verify

OUT = DATA/'frontier-basins.json'


def samples():
    source = json.loads((DATA/'frontier-islands.json').read_text(encoding='ascii'))
    verify(next(row for row in source if row['case']==37302686))
    ctx.prec = 2048
    r,a,b = A(238)/384,19*A.pi()/32,A(415)/32

    def advance(P):
        x,y,z = fields(P)
        s,c = (a+b*z).sin_cos()
        l,m = 1-r+r*x,r*y
        return vector(r*z,c*l-s*m,s*l+c*m)

    # The eighth iterate contracts by less than 3/10 in max norm.
    fixed = vector(*[A(j)/10**17 for j in
                   (-16832111422465187,-6187898292921071,-27157692379103493)])
    for _ in range(8*50):
        fixed = advance(fixed)
    e = A(0,(A(3)/10)**50/A(10)**10)
    fixed += vector(e,e,e)

    records = []
    for label,q in enumerate([-140,-131,520,153,-95,247,-166,385]):
        P = vector(*[A(j/10) if label&(1<<(j-1)) else A(j)/10 for j in (1,2,3)])
        curve = []
        for n in range(551):
            differences = fields(P-fixed)
            d2 = sum(t*t for t in differences)
            if abs(d2)<A(1)/10**30:
                val = -15000
            else:
                log = d2.log()/(2*A(10).log())
                val = round(1000*float(log))
                require(abs(log-A(val)/1000)<A(1)/1000,(label,n))
            curve.append(val)
            P = advance(P)
        records.append(dict(id=label+1,entry=q,values=curve))
    return records


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    rows = samples()
    if parser.parse_args().write:
        OUT.write_text('[\n'+',\n'.join('  '+json.dumps(row) for row in rows)+'\n]\n')
    else:
        require(json.loads(OUT.read_text())==rows,'stale two-basin diagram')
    print('All eight basin curves verified')
