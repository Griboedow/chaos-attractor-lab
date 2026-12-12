"""Recompute smooth knot, link, attraction and entropy certificates.

Run with Python 3 and GNU C++20 on x86-64. The binary64 coefficients and starts
are read from the original Case records. Only compact input records are needed.
"""
from fractions import Fraction as Q
from math import cos, sin
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flow_eight import ROOT, contained, intervals, read, require, verify_constants


CASES = (28756,180844,200949,26471)
CURVES = {
    180844: (.9006,.9303897,-.40141,3.84257,-54.1941,855.894),
    200949: (-.209,.9416707,.05574,.2709,.5045,1.052),
}
PERIODS = {
    28756: ("26.57967","26.57969"),
    180844: ("26.65374","26.65376"),
    200949: ("15.52864","15.52866"),
    26471: ("5.82839","5.82840"),
}


def records():
    doc = read(ROOT/"results/shape_search_20261121/flows/manifest.json")
    return {entry["case"]:entry for key in ("cases","stable_cycles")
            for entry in doc[key] if entry["case"] in CASES}


def curve(case):
    return CURVES.get(case, (0.,)*6)


def make_input(case, record):
    par = record["parameters"]
    # Candidate brackets. Independent rational Taylor checks are required below.
    trig = [f(par[-1])+delta for f in (cos,sin) for delta in (-1e-15,1e-15)]
    values = [*par,*trig,*curve(case),*record["initial"]]
    return " ".join([str(case),*(float(v).hex() for v in values)])


def run(data):
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"flow_bands"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(["g++","-std=gnu++20","-O3","-frounding-math","-ffp-contract=off",
                        "-fno-fast-math",str(src),"-o",str(binary)],check=True)
        result = subprocess.run([str(binary)],text=True,input=data,
                                stdout=subprocess.PIPE,check=True)
    lines = result.stdout.splitlines()
    require(lines.pop()=="complete","driver completion")
    rows = {case:{} for case in CASES}
    for line in lines:
        kind,number,*words = line.split()
        rows[int(number)].setdefault(kind,[]).append(words)
    return rows


def verify(case, record, rows):
    data, = rows["inputs"]
    verify_constants({"params":[data[:22]], "trig":[data[22:30]]},
                     record["parameters"],None)
    require(intervals(data[30:]) == [(Q(x),Q(x)) for x in curve(case)],"section")
    require(intervals(rows["xyz"][0]) == [(Q(x),Q(x)) for x in record["initial"]],"seed")
    require(Q(.1)**35/35 < Q(1e-30),"arctangent remainder")
    time, = intervals(rows["seed"][0])
    require(contained(time,0,4),"entry")
    if case==26471:
        period, = intervals(rows["four"][0])
        outcome = "four attracting trefoils, all six absolute pairwise links equal 6"
    else:
        winding,*bounds = rows["core"][0]
        require(abs(int(winding))==1,"two-strand degree")
        period, = intervals(bounds)
        outcome = "attracting T(2,7)" if case==28756 else "saddle T(2,7) inside attracting band"
    require(contained(period,*PERIODS[case]),"period")
    print("Case",case,outcome,"with period between",*PERIODS[case])
    if case in CURVES:
        count,*bounds = rows["band"][0]
        duration,height,offset = intervals(bounds)
        require(len(rows["face"])==4,"faces")
        if case==180844:
            require(contained(duration,"3.7","3.9") and contained(height,".8755",".9249")
                    and contained(offset,"-.000045",".000045"),"first band")
            iterate,roof,threshold = 4,Q("3.9"),Q(".044")
        else:
            require(contained(duration,"2","2.5") and contained(height,"-.283","-.134")
                    and contained(offset,"-.000010",".000010"),"second band")
            iterate,roof,threshold = 2,Q("2.5"),Q(".138")
        # For x=1/3, log(2)=2 atanh(x) has a series with positive terms.
        log_lower = 2*sum(Q(1,3)**k/k for k in (1,3,5))
        require(log_lower>threshold*iterate*roof,"entropy")
        print(count,"whole cells, time-one topological entropy >",float(threshold))


def main():
    source = records()
    data = "\n".join(make_input(case,source[case]) for case in CASES)+"\n"
    print("Validating smooth braids, section maps and complete attracting bands.",flush=True)
    rows = run(data)
    for case in CASES:
        verify(case,source[case],rows[case])


if __name__ == "__main__":
    main()
