"""Verify attracting sets for two archived ring-torus maps, Cases 301027 and 370279."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from projection_return import (
    ROOT,
    A,
    E,
    Model,
    bits,
    certify,
    ctx,
    exact,
    inlet,
    norm,
    point,
    require,
)

# Period, steps to the trap, Newton seed, three disjoint multiplier brackets.
CYCLES = {
    301027: [
        (
            10,
            0,
            [-1.2588046514706368, -0.16464759330957263, -0.11123785218670976],
            (-22, -21, "-.001", ".001", ".04", ".06"),
        ),
        (
            13,
            0,
            [-1.254807716622296, -0.0762137451969472, -0.1102318101942708],
            ("-.001", ".001", ".03", ".04", 164, 165),
        ),
        (
            17,
            0,
            [-1.1784531228532433, 0.31602838415906015, -0.1244131127459543],
            (-18, -17, "-.02", "-.01", "-.001", ".001"),
        ),
        (
            20,
            0,
            [-1.1933446543161748, -0.34400641209035526, -0.10368942609241781],
            ("-.001", ".001", ".13", ".14", 7, 8),
        ),
    ],
    370279: [
        (
            8,
            1,
            [0.8500931800150919, 0.785101886688102, 0.37398995508959243],
            (-5, -4, "-.01", 0, ".01", ".03"),
        ),
        (
            10,
            1,
            [0.7981782920484556, 0.7442822963037425, 0.30980275336590984],
            (-8, -7, "-.001", ".001", ".02", ".04"),
        ),
        (
            12,
            1,
            [0.7530991137660581, 0.7158960303508105, 0.2542804736476609],
            (-13, -12, "-.001", ".001", ".03", ".04"),
        ),
        (
            14,
            1,
            [0.7140832446660266, 0.6962661605035813, 0.21279524503732636],
            (-20, -19, "-.001", ".001", ".03", ".04"),
        ),
        (
            16,
            1,
            [0.6762033079711833, 0.676135251982877, 0.17985261227680388],
            (-20, -19, "-.001", ".001", ".02", ".03"),
        ),
        (
            18,
            1,
            [0.6284504707703225, 0.6421049752948729, 0.1483445984989489],
            (-9, -8, "-.001", ".001", ".03", ".04"),
        ),
        (
            20,
            1,
            [0.7972850152865487, 0.71621965820669, 0.2874741393531343],
            ("-.0001", ".0001", ".001", ".002", 64, 65),
        ),
    ],
}
# One additional index-one saddle at each even period from 22 through 80.
FAN_SEEDS = [
    [1.377569197665291, 0.3140458088928566, 0.2218611415332618],
    [1.2397713191584647, 0.8350467947468567, 0.1909741427113384],
    [1.3802120462132108, 0.3625381519343134, 0.21377944792893394],
    [1.3881928656442013, 0.37094894950879886, 0.22474580386669912],
    [1.3745405519661649, 0.3053251036355502, 0.22016942477545642],
    [1.3901760061185038, 0.4585291367392824, 0.21938728243633937],
    [1.3863941528661252, 0.5306478831882924, 0.22073327462756537],
    [0.9958520143782683, 0.8586626033731981, 0.2210975532637764],
    [0.9579467152842706, 0.8421484736474412, 0.2191457838573816],
    [1.0752584475396967, 0.8953638792653186, 0.26827958078391356],
    [1.3599739508256263, 0.6332781034915517, 0.21241672169837567],
    [1.3759450318397246, 0.5964733035546856, 0.2212428356556307],
    [1.3734415162499243, 0.3306166378394454, 0.21181140276003263],
    [1.0416051475868122, 0.8804729933536721, 0.273533064033972],
    [1.3902827677158398, 0.45653849708304184, 0.2195260952554296],
    [1.3749100571518131, 0.6016993784658937, 0.22144003275425272],
    [1.391811273921342, 0.5097232281618499, 0.22855516700839035],
    [1.360780151318391, 0.6553887328685024, 0.22165977125419917],
    [1.3884170641780842, 0.4182192093360871, 0.21792635391251214],
    [1.1415481523913389, 0.9219061901776954, 0.3039426863560419],
    [0.9493122696712386, 0.8420783523959395, 0.1630317699039095],
    [0.9994592422284483, 0.8596462679893462, 0.24897931864735243],
    [1.041787730090727, 0.8805784488930372, 0.2744109103165565],
    [1.133422263640857, 0.8943659912594735, 0.19740751168246418],
    [1.0891965895801468, 0.9036867290102394, 0.2959234822742607],
    [1.393810848692048, 0.45807745964391183, 0.22749642693840377],
    [0.9295937981669419, 0.8320371775156478, 0.20766042079207628],
    [0.9927936587226356, 0.8562377090258999, 0.2497527387579301],
    [1.0872178493416362, 0.90292699460375, 0.2967744197037395],
    [1.2135476075471432, 0.918008254488859, 0.3046237235607679],
]
CYCLES[370279].extend((n, 0, p, None) for n, p in zip(range(22, 82, 2), FAN_SEEDS, strict=True))
FAN_BASES = [
    (1, [0.8476447487170332, 0.7496691437653211, 0.3442003231571107]),
    (0, [1.0586085003094248, 0.8792931036339315, 0.16356477430375735]),
    (1, [0.957045227470828, 0.8026913179387022, 0.40670234200388544]),
]


def orientations(model, domain, checks):
    for k, sign in checks:
        y = domain if k == 0 else model.evaluate(domain, k)[0]
        require(sign * model.evaluate(y, 1)[1].det() > 0, "Orientation")


def inputs(case):
    model = Model(case)
    path = ROOT / f"results/shape_search_20261121/projection/case-{case}.json"
    row = json.loads(path.read_text())
    d = row["parameters"]
    sites = d["sites"]
    require(len(sites) == (4 if case == 370279 else 8), "Site count")
    require(
        d["major_radius"] == 1 and not model.linked and model.warp == 0 and model.S == E,
        "Plain torus",
    )
    q = row["initial"]
    require(q == [0.31700000166893005, -0.210999995470047, 0.4189999997615814], "Archived start")
    steps = 20 if case == 301027 else 32
    y = model.evaluate(point(q), steps)[0]
    start = [float(v.mid()) for v in y.entries()]
    require(norm(y - point(start)) < A(2) ** -40, "Initial admission")
    domains = {item[0]: certify(model, *item) for item in CYCLES[case]}
    bases = [(lag, p) for _, lag, p, _ in CYCLES[case]]
    if case == 301027:
        orientations(model, domains[20], [(0, 1), (17, -1)])
        graph = json.loads((ROOT / "records/product-branches.json").read_text())["301027"]
        require(graph["points"][0] == bases[0][1], "Scroll base")
        require(
            max(sum(abs(exact(v)) for v in row) for row in graph["frames"][0]) < A(2) ** -16,
            "Scroll base box",
        )
    else:
        orientations(model, domains[12], [(0, -1), (1, -1), (4, 1), (5, 1)])
        bases.extend(FAN_BASES)
    tests = [(lag, [*p, 2**-16]) for lag, p in bases]
    tests.append((0, [*inlet(model, q, steps), 2**-17]))
    arr = [d["beta"], d["inv_tau"], d["tube_radius"], *sum(sites, []), *start]
    payload = " ".join(map(bits, arr)) + "\n" + str(len(tests)) + "\n"
    for delay, test in tests:
        payload += str(delay) + " " + " ".join(map(bits, test)) + "\n"
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=list(CYCLES))
    args = parser.parse_args()
    ctx.prec = 1200
    for case in ([args.case] if args.case else CYCLES):
        print("Case", case, flush=True)
        payload = inputs(case)
        with tempfile.TemporaryDirectory() as folder:
            binary = Path(folder) / "verify"
            flags = ["-DRIBBED_FANS"] if case == 370279 else []
            subprocess.run(
                [
                    "g++",
                    "-std=c++20",
                    "-O3",
                    "-ffp-contract=off",
                    "-fno-fast-math",
                    *flags,
                    str(Path(__file__).with_suffix(".cpp")),
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run([binary], input=payload, text=True, check=True)
            print("Verified", case, flush=True)


if __name__ == "__main__":
    main()
