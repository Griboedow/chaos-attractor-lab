"""Check small integer Hénon examples by expanding the polynomial in Arb."""
import argparse
import json
from math import prod
from pathlib import Path
from flint import arb as A, arb_poly, ctx
from polynomial import require, square

DATA = Path(__file__).resolve().parents[2]/'records/frontier-integers.json'
# Each entry lists (component count, halfwidth in units of 10^-8) by center.
INPUTS = {
    1464: [(1,193562529),(2,80217805)],
    1524: [(1,187963434),(2,82056245)],
    1742: [(1,185314460),(2,81571014)],
    33043: [(3,20001493),(2,77473847),(1,199536968)],
    100237: [(2,81301015),(3,18867267),(1,192700017)],
    42741557: [(3, 18471199), (4, 4753053), (2, 77795027), (1, 199986520)],
    84345824: [(2, 81891769), (1, 199937050), (4, 4482328), (3, 20709649)],
    86300599: [(3, 19082539), (2, 81130922), (1, 195352773), (4, 4572325)],
    105814127: [(2, 81003242), (3, 20823792), (4, 4731949), (1, 182351548)],
    168556977: [(4, 5004414), (1, 199605128), (3, 19596430), (2, 83297636)],
    222685615: [(2, 81849660), (3, 20462122), (4, 4989737), (1, 192630075)],
    242697438: [(3, 19932429), (2, 82240936), (4, 4538840), (1, 198522936)],
    255601724: [(3, 19595076), (2, 81778493), (1, 191585717), (4, 4942024)],
    310624297: [(1, 199336538), (4, 4881358), (3, 20669911), (2, 79021618)],
    311950694: [(1, 194945582), (2, 80914595), (4, 4941444), (3, 18571201)],
    369121549: [(4, 4826942), (3, 20019113), (1, 198005979), (2, 83655403)],
    393347540: [(1, 194545975), (3, 20394672), (2, 83385513), (4, 4862282)],
    495472980: [(2, 78398593), (3, 18926906), (4, 4938271), (1, 198828198)],
    533003769: [(1, 195190168), (3, 19807713), (2, 81556335), (4, 4387975)],
    573605789: [(4, 4842070), (3, 19504958), (1, 192870230), (2, 83215990)],
    574712355: [(1, 196767687), (2, 82269011), (3, 18674988), (4, 5032004)],
    575687596: [(4, 4775527), (3, 20780604), (1, 199937229), (2, 81589477)],
    612344468: [(2, 77555832), (3, 18566272), (4, 4680509), (1, 199826799)],
    653728974: [(4, 4705384), (3, 21091596), (1, 199854577), (2, 82446363)],
    655810781: [(4, 4912217), (3, 19815364), (1, 193482265), (2, 80821170)],
    709050188: [(2, 83137455), (4, 4834788), (3, 18951102), (1, 182207406)],
    740654042: [(4, 4432319), (3, 19507920), (2, 77341795), (1, 191739093)],
    740666499: [(3, 20827507), (1, 199883072), (2, 79757000), (4, 4823822)],
    780785266: [(2, 77440220), (4, 4874274), (1, 197621135), (3, 20580408)],
    785460881: [(2, 83265770), (4, 4685418), (3, 20582485), (1, 199543876)],
    815733775: [(4, 4865680), (3, 18521588), (2, 77302489), (1, 187732941)],
    827220889: [(3, 20164441), (4, 4485164), (2, 81365505), (1, 192629519)],
    830094918: [(1, 199883370), (2, 78259588), (4, 4623787), (3, 20381050)],
    860295021: [(4, 4756793), (3, 19708610), (1, 197655882), (2, 80383071)],
    862376828: [(4, 4860802), (3, 20984641), (1, 197961551), (2, 78761819)],
    889275654: [(3, 19189878), (2, 77166560), (4, 4698236), (1, 192851392)],
    940418206: [(4, 4620112), (3, 20887526), (1, 199468897), (2, 79615855)],
    942500013: [(4, 4997497), (3, 19611678), (1, 186494112), (2, 77996217)],
    958847233: [(1, 187724372), (3, 18855630), (4, 4775626), (2, 81113686)],
    960535758: [(1, 195460890), (3, 20564908), (4, 4759197), (2, 83402584)],
    982105981: [(1, 183734187), (2, 78784252), (4, 5023995), (3, 20024363)],
}


def check(n, targets):
    ctx.prec = 256
    m = len(targets)
    M = m+2
    y = arb_poly([0,1])
    P = n*prod((y-j)**2 for j in range(m))
    scales = []
    for i in range(m):
        angle = 2*A(1 << (1 << i)).atan()
        d = 1+(n*angle).cos()
        scale = A(1)/(n*prod((i-j)**2 for j in range(m) if j!=i))
        L = prod((y-j)*(A(1)/(i-j)) for j in range(m) if j!=i)
        P += (i-d*scale)*(1-2*L.derivative()(i)*(y-i))*(L**2)
        scales.append(scale)
    require(len(P)==2*m+1, n)
    result = []
    for i,(k,num) in enumerate(targets):
        scale = scales[i]
        p = (P(i+scale*y)-i)*(1/scale)
        width = A(num)/10**8
        a,b = width/30,width*7/10
        require(0<a and a<b and b<width and width<2 and 4*scale<A(1)/2,(i,'scale'))

        def advance(x,v):
            require(abs(v)<4 and abs(x)<=M,(i,'local coordinates'))
            c = A(0)
            for j in range(len(p)-1,1,-1):
                c = c*v+p[j]
            return i+scale*v,p[0]+p[1]*v+square(v)*c-x/(n**3*scale)

        # Use a slightly smaller closed transverse interval, with margin
        # for rounding the radii of the Arb balls.
        transverse = A(0,M-1)
        whole = A(0,width)
        x,v = transverse,whole
        for j in range(1,k+1):
            x,v = advance(x,v)
            if j<k:
                require(abs(v)>width,(i,'early return',j))
        require(abs(x)<M-1 and abs(v)<width,(i,'trapping'))

        def endpoint(v):
            x = transverse
            for _ in range(2*k):
                x,v = advance(x,v)
            require(abs(x)<M-1,(i,'transverse'))
            return v

        for sign in (-1,1):
            u,v = endpoint(sign*a),endpoint(sign*b)
            require((u>b and v< -b) or (u< -b and v>b),(i,'crossing',sign))
        values = []
        for l in range(-64,65):
            x,v = A(i),width*l/64
            for _ in range(k):
                x,v = advance(x,v)
            q = round(float(v/width)*10**6)
            require(abs(v/width-A(q)/10**6)<A(1)/10**6,(i,'display'))
            values.append(q)
        result.append(dict(k=k,h=num,values=values))
    print(n,'certified', [row['k'] for row in result])
    return dict(id=n,returns=result)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    rows = [check(n,t) for n,t in INPUTS.items()]
    if parser.parse_args().write:
        DATA.write_text('['+',\n'.join(json.dumps(row,separators=(',',':')) for row in rows)+']'+'\n')
    else:
        require(json.loads(DATA.read_text())==rows,'integer return data')
