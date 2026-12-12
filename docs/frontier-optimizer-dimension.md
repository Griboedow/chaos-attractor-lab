# A dimension bound for the Adamax crown

The proper connected attractor $`K`$ in [Case 847](frontier-optimizer-crown.md)
satisfies

```math
1.0407<\dim_{\mathrm H}K\le2.
```

This holds throughout the same coefficient box. The upper bound follows
from the [finite sheets](adamax-structure.md#every-autonomous-limit-set-lies-on-finitely-many-sheets).
The lower bound uses two distinct ranges of the transverse coordinate
after a return. It concerns $`K`$ as a whole. A particular trajectory
may have a smaller accumulation set.

[Portraits](../README.md) · [Crown proof](frontier-optimizer-crown.md) · [Reset inverses](frontier-optimizer-sheets.md#coordinates-at-a-reset) · [Checker](../research/frontier/optimizer_dimension.py)

## Two return bands

Use the [reset chart](optimizer-closures.md#entropy-on-the-reset-sheets)
with $`|t|\le0.092`$ and $`|y|\le0.0092`$. Select two of its
twelve strips. Normalize the output by reflection when the orientation
is negative.

| Updates | Input strip in $`t`$ | Orientation | Output $`y'-0.57(t')^2`$ |
| ---: | --- | ---: | ---: |
| 3 | $`[-0.033396,0.030176]`$ | 1 | $`>-0.002`$ |
| 9 | $`[0.056764,0.061732]`$ | −1 | $`<-0.0025`$ |

The output inequalities hold whenever $`|t'|\le0.092`$. Thus the
two normalized output bands have a positive distance $`\eta`$ in
the physical $`(x,m)`$ maximum norm. Indeed their closures are
disjoint compact sets. The itinerary of reset signs, with 0 for
a memory step, is $`(+,-,0)`$ and $`(+,-,0,+,-,0,-,+,0)`$
respectively.

Each finite word and **each prescribed final horizontal coordinate**
in the chart occur in $`K`$. Use the [entry from the fixed point](frontier-optimizer-crown.md#entry-from-the-fixed-point)
and the crossing argument. Retain the requested horizontal coordinate
after the last crossing by continuity, in place of the four-step exit
used for homoclinic excursions. Letting the preliminary time tend to
infinity gives a bounded prehistory converging backward to the fixed
point. This history avoids the two deleted disks by backward isolation,
so the endpoint lies in $`K`$. Reflection preserves $`K`$.

## Inverse separation

For the one-update and two-update pieces between resets, reflect
both inputs and outputs if needed so that the initial position is
positive. Let $`(X,M)`$ be the resulting output and $`U`$ its
denominator. Write $`a=1-b`$. In either piece $`U`$ is a root of
a [polynomial](frontier-optimizer-sheets.md#coordinates-at-a-reset)
depending affinely on the output. Compare any two outputs at the same
piece of the same return. Denote their maximum distance by $`r`$.
If both roots have slope at least $`d_0>0`$ and the polynomials
are convex to the right of their respective roots, evaluate both
polynomials at the larger root. The difference there is at least
$`d_0|\Delta U|`$ by convexity for the smaller root.

For one update, $`P(U)=U^2-(e+X)U-M`$. The checker proves
$`U<0.55`$ and $`P'(U)>0.5`$. Hence
$`|\Delta U|\le3.1r`$. The older position is $`x=U-e`$ and
momentum $`m=(M-ax)/b`$, giving inverse Lipschitz constant 9.

For two updates the polynomial is

```math
P(U)=U^3/c-(e+X)U^2-
\left(M+\frac{c(M-aX)}{b}\right)U+\frac{acM}{b}.
```

The verifier bounds $`0.075<U<0.23`$, $`|M|<0.075`$,
$`P'(U)>0.04`$ and $`3U/c-X-e>0`$. This last inequality
ensures convexity to the right. With $`d=ac/b`$ the sum of the
absolute coefficients of $`X,M`$ at the larger root is
$`d-(1+c)U-U^2`$, below $`17\cdot0.04`$. Therefore
$`|\Delta U|\le17r`$ and $`|\Delta x|\le40r`$ for
$`x=U/c-e`$. The intermediate position $`z=X+M/U`$ has
difference bounded by $`(1+18/0.075)r`$. Substitution into
$`m=((M-az)/b-ax)/b`$ gives inverse Lipschitz constant 1,300.

Every three consecutive updates within the indicated triples consist of
one piece of each type. Thus the two full returns have inverse
Lipschitz constants at most $`L_3=11700`$ and $`L_9=11700^3`$.
The comparisons work directly between realized points even when the
image band is curved.

## Covering argument

Take $`s>0.0407`$ solving $`L_3^{-s}+L_9^{-s}=1`$. The strict
lower bound follows by interval evaluation at 0.0407. Use the two
summands as letter probabilities. Consider a finite open ball cover
of the projected part of $`K`$ in the chart, measured in the physical
maximum norm. Choose a common word length $`n`$ with
$`L_3^n\ge\eta/(2r)`$ for every radius $`r`$ in the cover.

For a fixed ball consider the words of length $`n`$ admitting an
endpoint there. Write $`L`$ for the product of constants along their
longest common suffix. If the suffix has length below $`n`$, two
words differ immediately before it. At that stage their normalized
positions are at least $`\eta`$ apart in the projected reset plane.
The common suffix gives $`2rL\ge\eta`$ by inverse separation.
For a single word the same inequality holds by choice of $`n`$.
Thus the combined probability of words represented in the ball is at
most $`L^{-s}\le(2r/\eta)^s`$.

The ball also confines final $`t`$ to an interval of length at most
$`C r`$ for a fixed chart constant. All word and horizontal-coordinate
pairs must be covered. Under the product of word probabilities with
uniform horizontal measure, the resulting rectangles have total mass at
least one. Hence $`\sum r^{1+s}`$ is bounded below independently
of the cover. Compactness reduces countable open covers to finite ones.
This proves dimension at least $`1+s`$ on the projection and therefore
on $`K`$.

Run `python research/frontier/optimizer_dimension.py` after the
[crown verification](frontier-optimizer-crown.md#verification).
The checker repeats the two crossing tests and encloses the intermediate
states and output bands with the same centered derivative estimates.
It uses 521 and 3,845 boxes respectively, including subdivisions.
