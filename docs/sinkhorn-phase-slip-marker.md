# A short-return marker for phase slips in overrelaxed Sinkhorn scaling

In the [four-to-two band example](sinkhorn-band-merging.md), the intermediate row relaxation 2.0195 gives occasional paired changes of phase. A simple test in the three-dimensional log-ratio coordinates often flags those changes before they occur. This is a finite-run numerical result, not a proof of a periodic orbit or a band-merging crisis.

## What was measured

With the column relaxation fixed at 1.90, flag an iterate if it is in the box below and its Euclidean distance to its fourth iterate is at most 0.0452. The bounds are inclusive, and coordinates are ordered as in the paired program, `(x,z,y)`.

```text
x:  [ 0.308,  0.327]
z:  [ 0.400,  0.444]
y:  [-0.030, -0.021]
```

The box and cutoff were selected in exploratory runs and fixed before these six runs. Groups combine flags separated by at most 36 steps. A paired phase change requires confident reversals on both time parities within eight steps. The fixed linear classifier, alignment vote, and treatment of ambiguous and edge samples are in the [runner](../research/sinkhorn-phase-slip-marker/marker.cpp). A group matches if one of its flags falls 8 to 40 steps before the designated parity’s reversal. The lead figures below subtract four steps, since the flag cannot be evaluated until the fourth iterate is available.

| Row relaxation | Arithmetic | Matched changes / paired changes | Matched groups / flag groups | Observed lead |
| --- | --- | ---: | ---: | ---: |
| 2.0195 | 53 significant bits (binary64) | 43 / 45 | 43 / 49 | 14–30 steps |
| 2.0195 | 64 significant bits (extended) | 59 / 61 | 59 / 61 | 14–22 steps |
| 2.0194 | Binary64 | 200 / 253 | 200 / 209 | 10–30 steps |
| 2.0194 | Extended | 218 / 278 | 218 / 224 | 10–34 steps |

At 2.0195, each of six starts was measured for 1.5 million steps after 20,000 warm-up steps. At each comparison rate, the first three starts were measured for 600,000 steps each after the same warm-up. Neither arithmetic found a paired change or a flag in those windows at 2.01955 or 2.020. At 2.01945, binary64 found 12 paired changes and extended precision found none. Different arithmetic produces different trajectories; these finite samples cannot establish a threshold or say that reversals never happen at the other rates.

At 2.0194 the marker misses noticeably more changes. The counts are descriptive, not independent samples or formal confidence intervals. The lag-four distance is not zero, and this calculation does not identify a mediating orbit.

## Reproduce

From the repository root:

```sh
cd research/sinkhorn-phase-slip-marker
g++ -std=c++17 -O3 -ffp-contract=off -DBINARY64 marker.cpp -o marker && ./marker
g++ -std=c++17 -O3 -ffp-contract=off marker.cpp -o marker && ./marker
```

[Binary64 counts](../research/sinkhorn-phase-slip-marker/binary64.csv) · [Extended-precision counts](../research/sinkhorn-phase-slip-marker/extended.csv). The runner reports the mantissa width; `long double` varies by platform. Matching aggregate behavior need not imply matching individual events.
