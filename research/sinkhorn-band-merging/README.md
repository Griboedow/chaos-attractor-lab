# Sinkhorn Case 987: numerical follow-up

Source map and Case 987: https://github.com/Griboedow/chaos-attractor-lab/blob/main/docs/sinkhorn-unequal-rates.md

Use three anchored log coordinates (x1, x2, y1); set omitted x0=y0=0. Targets a,b are the row and column sums of K. Both update steps use the published Case 987 formulas, including the newly updated x in the column update. For zero entries the code sets the corresponding exponential weight to zero; row and column denominators are still positive. Floating-point runs are stopped if the largest absolute coordinate exceeds 300 or becomes nonfinite; this is a numerical cutoff, not a proof of escape.

Run from this directory (Linux, Python 3, NumPy, Matplotlib, SciPy, g++):

    g++ -O3 -shared -fPIC kernel.cpp -o kernel.so
    OPENBLAS_NUM_THREADS=1 python experiment.py
    OPENBLAS_NUM_THREADS=1 python phase_compare.py
    OPENBLAS_NUM_THREADS=1 python integers.py
    OPENBLAS_NUM_THREADS=1 python sparse_rates.py
    OPENBLAS_NUM_THREADS=1 python sparse_pair.py

* experiment.py: original and rounded matrices, the analytic tangent QR spectrum, a relaxation-rate grid for the one-decimal log kernel, and common PCA views. Supplementary histogram overlaps depend on bin size; the phase comparisons are more informative.
* phase_compare.py: same PCA coordinates for the original, one-decimal log kernel and the sparse integer matrix, with 240,000 consecutive plotted states per case. Long runs: four starts, one million steps after a 20,000-step warm-up, in double and extended precision on the test machine. For the linear interpolation of log K, two starts per parameter, 240,000 post-warm-up steps. In the CSV, the lag-2 statistic is the average Euclidean distance between four phase centroids two residues apart, not a topological invariant.
* integers.py: positive nonzero integers 1..6 on the support [a,b;c,0;0,d], excluding nonprimitive common multiples. Fixed relaxation rates (2.02, 1.90). The small-integer screen is not a minimality proof.
* sparse_rates.py and sparse_pair.py: at fixed sparse K = [[2,4],[3,0],[0,3]], scan the row rate near 2.02 with column rate fixed at 1.9; compare the two chosen values in common PCA, and log the finite-time exponents and phase centroid gaps.
* The tangent QR implementation checks every finite spectrum against the exact log-volume change log(abs((1-wx)^2 (1-wy))). The two numerical precisions are not independent algorithms. Extended precision depends on the platform.

Do not infer a periodic orbit from the colors: they describe the regions visited at different residues of the iteration counter, not a repetition of the states. Positive finite-time exponents, phase separation and absence of escape during the runs are numerical evidence only. They do not prove a trapping region, asymptotic hyperchaos, a crisis, or novelty. Ordinary Sinkhorn is not the algorithm used in this experiment.

## Main observation

For the single sparse integer K above, the row rate 2.020 gives four separated sampled phase clouds with representative finite-time exponents (+0.0126, +0.0066, -0.0849). At 2.019 the four residues mix in pairs, giving two alternating clouds, with representative exponents (+0.0235, +0.0099, -0.1011). The column rate is 1.90 in both runs. The transition near 2.0195 shows finite-window and starting-state sensitivity; the endpoints repeat across starts, arithmetic precision and both halves of a million-step run. No critical value or bifurcation mechanism is established.
