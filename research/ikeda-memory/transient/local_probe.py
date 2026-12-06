"""One-direction probes around the continued six-cycle; not basin enclosures."""
import contextlib
import csv
import math
import sys
import mpmath as m
with contextlib.redirect_stdout(sys.stderr):
    from normal import branch

def measure(r_text,dx,n=100_000):
    r=float(r_text); p=tuple(map(float,branch(m.mpf(r_text))))
    x,y,u=p[0]+dx,p[1],p[2]
    out=[]
    for i in range(1,n+1):
        for j in range(6):
            u=r*u+(1-r)*(x*x+y*y)
            s=2.7-27/(1+u)
            co,si=math.cos(s),math.sin(s)
            x,y=1+.96*(x*co-y*si),.96*(x*si+y*co)
        dist=math.sqrt((x-p[0])**2+(y-p[1])**2+(u-p[2])**2)
        if i==1 or i%16==0 or dist>0.5 or dist<1e-8:
            out.append((r,dx,i,dist))
        if dist>0.5 or dist<1e-8: break
    return out

if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['r','x_offset','return_number','distance'])
    for s,dx in [('.11740',.032148),('.11740',.039292),('.11772',.0045279),('.11772',.0055341),('.11774',.001)]:
        out=measure(s,dx,400_000)
        w.writerows(out)
        print(out[-1],file=sys.stderr)
