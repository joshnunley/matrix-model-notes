# Evaluating the protected tree count as a tensor product

[Comparison proof](README.md) · [Exact algorithms and tests](../checks/gravity.py)

## 1. What is imported and what is adapted

The ordered product below needs noncommuting slots, variable positive integer weights and a representation of the area bracket. For charges in all directions there is a second algorithm using circularly ordered factors. Treat these as algorithms for the **same** tropical scattering problem. The broader connection of scattering diagrams to tropical vertices and refined counts is established mathematics. See [Gross–Pandharipande–Siebert](https://arxiv.org/abs/0902.0779) and [Mandel](https://arxiv.org/abs/1503.06183). The flow test for a fixed Cayley vertex in (4) of the comparison has a related earlier formulation as root-cone membership in [Kehoe's working paper and code](https://github.com/jimpeebles/graviton-root-cones). The cut jump of the *subtracted* recursion is important here.

Take $`r=n-1`$ input labels and omit one output. Work over the commutative slot ring $`\mathbb Z[\lambda_i]/(\lambda_i^2)`$ and put $`\lambda_A=\prod_{i\in A}\lambda_i`$. Let

```math
[e_v,e_w]=[v,w] e_{v+w},\qquad M_v e_p=[v,p]e_{p+v}.
```

The determinant satisfies Jacobi in this formula by bilinearity and antisymmetry. Thus $`[M_v,M_w]=[v,w]M_{v+w}`$. For one computation only the cells $`p+q_S`$ and their slot labels are needed. Distinct labels must be kept even if some lattice weights agree. Formally one can work in the full lattice representation and restrict to the finitely many reachable cells. This uses an alternating integral tensor of rank two and composable shifts. There is no matrix eigenvalue fit.

### Scattering of labelled lines

Start with each full line $`[q_i,x]=m_i`$, carrying $`\lambda_i M_{q_i}`$ from its positive end in direction $`-q_i`$. A ray continues past a crossing. In addition, when lines or rays with disjoint label sets $`A,B`$ meet in their domains, start a ray with direction $`-q_{A\cup B}`$ from the meeting. Its weight is $`|[A,B]|`$ times the two weights and its slots are their union. Parallel lines with overlapping slots have zero product and need no processing. Produce rays by increasing support size. For generic moments every merger records a trivalent tree with all required positive lengths. Conversely reading from the terminal merger recovers its two inputs. Thus the sum of the outgoing weights on support $`S`$ is precisely $`D((q_i)_{i\in S},-q_S)`$, abbreviated $`D_S`$, with $`D_{\{i\}}=1`$. We count abstract trees, so other intersections impose no condition.

There is a group identity at a crossing. With $`a,b`$ the slot-weighted matrices and $`[q_A,q_B]>0`$,

```math
(1+a)(1+b)=(1+b)(1+[a,b])(1+a).
\tag{1}
```

All products repeating a slot vanish. Interchange the two lines for the opposite sign. At infinity, count a positive end as $`1+a`$ and a generated outgoing end as $`1-a`$ in counterclockwise product order. The small circuit around each merger is exactly (1), including the outgoing end between the two continuing lines. Explicitly the cyclic list for two incoming directions with positive bracket is $`+a,+b,-a,-[a,b],-b`$, with each sign denoting the part added to the identity. On a reversed path use the inverse. At a generic crossing multiple copies of the same support add, and other coincident lines with overlapping labels commute. Three disjoint input lines cannot meet generically since their three moment sums vary independently. The local identity therefore extends by adding contributions, since any nonzero higher interaction there would need three disjoint inputs. Cutting a disk into small cells and cancelling the inverse path across each common side (or contracting a based loop) gives identity around the outer circle. This argument does not commute the ordered factors globally.

## 2. A half-plane and signed paths

Assume after an orientation-preserving linear change that all inputs $`q_i=(d_i,h_i)`$ have $`d_i>0`$. Order slots by **decreasing** $`h_i/d_i`$, with slot one applied first. The right boundary at large positive horizontal coordinate reads the original lines from low to high as the product

```math
E=(1+\lambda_r M_{q_r})\cdots(1+\lambda_1 M_{q_1}).
```

At large negative horizontal coordinate the low-to-high product has the highest slopes on the left. By (1) this is the descending slope factorization of $`E`$. The factor on the slope of $`q_S`$ contains $`+\lambda_S D_S M_{q_S}`$. Equal slopes on overlapping supports are harmless. Disjoint supports of equal slope are excluded by the genericity test. In particular the full-support coefficient of the inverse factor is $`-D_{[r]}M_{q_{[r]}}`$.

To extract the inverse coefficient, let $`s`$ be the slope of $`Q=q_{[r]}`$. Write the descending product as $`E=E_{>s}E_{=s}E_{ \lt s}`$ and put $`F=E_{ \lt s}^{-1}E_{=s}^{-1}`$. A product of positive-degree terms has slope equal to a weighted average of their slopes. Thus the terms of $`F`$ have slope at most $`s`$ apart from the identity, and its slope-$`s`$ part comes entirely from $`E_{=s}^{-1}`$. Since $`EF=E_{>s}`$, projection $`\Pi`$ onto nonconstant terms of slope at most $`s`$ gives the finite recurrence

```math
F=1-\Pi\big((E-1)F\big).
```

Read the factors in application order, starting on the right. Each iteration appends a nonempty run of strictly increasing slot numbers and contributes a minus sign. At each run end the used prefix must have slope at most $`s`$. Genericity excludes equality for a nonempty proper prefix because its complement would then be parallel. Consequently a descent forces a break at a prefix of lower slope. At an ascent following such a prefix the break is optional, and the two choices cancel. Only words with exactly the forced breaks survive.

Let $`U`$ be the already used prefix, $`Q=q_{[r]}`$, and $`i`$ the most recent slot. The next slot $`j`$ is allowed exactly when

```math
i>j\quad\Longleftrightarrow\quad [q_U,Q]>0.
\tag{2}
```

Thus the recurrence demands a descent exactly when the prefix slope is below the total, equivalently the suffix slope is above the total. Start at $`-1`$, multiply by $`[q_j,p+q_U]`$ at each transition and negate at descents. Sum at the end and divide by $`-[Q,p]`$ for any auxiliary lattice point $`p`$ with nonzero denominator. This gives $`D_{[r]}`$. In particular projection onto the coefficient requires only one input and output cell pair.

The implementation merges paths with the same used subset and last slot. This gives $`O(r2^r)`$ storage and $`O(r^2 2^r)`$ integer operations by summing over previous slots for each new slot, or $`O(r2^r)`$ with prefix sums of the previous-slot weights. These counts ignore bit lengths. The signs come from the ordered expansion *before* any determinant multiplications. The computation works even though the matrices do not commute.

## 3. All directions by a circular product

Read the circle starting at any fixed cut, ordering by increasing angle. At angle $`\arg q_i`$ insert $`1+\lambda_i M_{q_i}`$. At angle $`\arg(-q_A)`$ insert $`1-D_A\lambda_A M_{q_A}`$ for every nonempty support. This list includes the singletons' far ends. Its product is the identity by §1. Angles of coincident disjoint factors are excluded by (1) of the comparison proof, and overlapping factors commute. The coefficients can be recovered from this identity without constructing any rays in real space.

For a left-to-right scan, use the right adjoint action $`e_p M_v=[p,v]e_{p+v}`$, also a representation in product order. Record $`P_S(t)`$, the coefficient after factors of angle strictly less than $`t`$, suppressing its fixed output cell $`p+q_S`$. $`P_\varnothing=1`$. Each possible last event $`A\subseteq S`$ of angle $`\theta`$ and scalar weight $`a`$ adds

```math
a\,[p+q_{S\setminus A},q_A]\,P_{S\setminus A}(\theta)
```

to the running total. There is one unknown last event of full support contributing $`-D_S[p,q_S]`$. Since the completed total is zero for nonempty $`S`$, one division gives $`D_S`$ before storing the prefix table for $`S`$. Choose $`p`$ avoiding all proper and full input sum directions. This is an exact calculation. Event tables have $`O(3^r+r2^r)`$ entries in all, with $`O(r3^r)`$ arithmetic and comparisons sufficient including sorting and prefix queries. This algorithm extends the ordered product approach. It does not apply the positive-degree lemma across a sign change.

## 4. Concrete checks

With the fifth leg as output, take

```math
(-3,-2),\quad(-1,0),\quad(1,-2),\quad(1,1),\quad(2,3).
```

Two longitudinal charges have one sign and three the other. Every external leg is primitive. The subset of the first two has charge $`(-4,-2)`$, a multiple. For moments $`(1,2,4,8,-15)`$ the trivalent count grouped by position of the root vertex is $`32+21+15=68`$. In the gravity computation the top Cayley sum gives $`96-9`$. The only surviving proper subtractions come from triples $`134`$ and $`234`$, with retarded vertices $`3,2`$ and outer brackets of magnitudes $`3,5`$. Thus $`96-9-9-10=68`$. All 120 permutations give this value.

The direct brane transport program starts at collinear positions chosen separately for each smaller target. It follows signed crossings on a straight path in the real calibrated hyperplane and discards opposite rays. It does not construct a tree. It implements the **derived leading jump**, so its agreement checks the two recursions and signs, not the premise of KS transport itself. For the radial tests, endpoints are perturbed by small rational offsets after scaling, with actual equality to the unbounded count checked each time.

The mixed seven-leg case in [the test file](../checks/gravity.py) gives $`4\,905\,287\,266`$ four ways. For half-plane data $`(1,0),(1,2),(1,7),(1,10)`$ and their balancing fifth leg, the generic answer is $`1605`$ while blindly continuing the special product from the decay region gives $`741`$. In the genuine decay chamber the ordered paths and circle product pass the product check through thirteen legs. The script reports sample counts separately for the slower comparisons. These are CPU checks of integer and rational identities. They cannot verify the limiting physical ansatz.

[Back to the collection](../README.md)
