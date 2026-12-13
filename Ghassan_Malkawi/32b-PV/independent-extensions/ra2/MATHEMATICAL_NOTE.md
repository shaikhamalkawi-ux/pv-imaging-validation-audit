# RA-2 — Loss-aware perfect-readout acquisition certificates

Research gate extension of RA-1; 8 December 2026. R244-P1 and R255 unchanged. R256 independent evidence remains HOLD. These results distinguish an exact scalar reveal from optical imaging, which does not in general reveal the true power. Neither measurement uncertainty nor cost is inferred here.

## 1. Exact two-observation minimax query envelope with reassignment
Let fixed forecast endpoints a <= b be assigned bijectively to two observations whose unknown scalar electrical responses y_i lie in independent coordinate intervals [L_i,U_i]. The product is a stipulated feasible set, not statistical independence. Regret is **mean loss minus the minimum mean loss among both permutations of these same forecasts**, not prediction magnitude error. For MAE define f(t)=clip(t,a,b); for MSE define f(t)=(b-a)t. For either loss the regret of assigning a to observation 1 and b to observation 2 is

    R_forward(y) = [f(y_1)-f(y_2)]_+,
    R_reverse(y) = [f(y_2)-f(y_1)]_+.

For MAE, use |t-a|-|t-b|=2 clip(t,a,b)-a-b. For MSE, use (t-a)^2-(t-b)^2=2(b-a)t+a^2-b^2. Subtract the two summed losses, divide by two, and take the positive part against the better of the two assignments. Thus the decision depends on a monotone transformed scalar; the transformation has the respective units of mean absolute or mean squared loss. If a=b both regrets vanish, even for uncertain physical order.

Write A_i=f(L_i), B_i=f(U_i). The transformed feasible set is exactly [A_1,B_1] x [A_2,B_2], because f is continuous nondecreasing and the original set is Cartesian. For a deterministic policy with zero queries, its optimal worst-case regret is

    V_0 = min([B_1-A_2]_+, [B_2-A_1]_+).

Choose the orientation attaining this minimum (ties arbitrary). If a perfect query reveals y_i, then t=f(y_i) is known and the other coordinate j remains uncertain. Reassign after the reveal by selecting the orientation with the lower of the two conditional worst regrets

    g_i(t) = min([t-A_j]_+, [B_j-t]_+).

Here the first term corresponds to assigning the lower forecast to queried observation i, the second to assigning it to j. The worst outcome for this optimal recourse rule is attained at

    t_i^* = clamp((A_j+B_j)/2, A_i, B_i),
    V_i = g_i(t_i^*).

Proof: g_i is zero outside the open interval (A_j,B_j), rises linearly up to the midpoint, then decreases linearly. Projection of the midpoint onto the closed queried-coordinate range maximizes g_i. Continuity gives a physical query outcome attaining t_i^*. Any deterministic postquery policy must incur at least g_i(t) in some remaining feasible truth; the rule above attains it. Thus V_i is sharp for the fixed query identity, not a bound from sampled scenarios. The optimum worst regret for at most one query is V_1=min(V_0,V_i for i=1,2)=min(V_1st,V_2nd), since either query can be ignored. With both scalar values perfectly revealed the exact oracle assignment is available, giving V_2=0. Therefore the minimum worst-case number of perfect queries to guarantee a **declared** mean regret tolerance tau>=0 is 0 if V_0<=tau; otherwise 1 if min_i V_i<=tau; otherwise 2. These are worst-case budgets, not expected costs. A policy can still terminate earlier on an informative realized outcome.

Zero-regret special case: if V_0>0 and both transformed intervals have positive width, they overlap in a positive-length open interval, so each queried coordinate can take a value strictly inside the other's transformed interval. Both V_i are strictly positive. Hence two reveals are necessary for a uniform zero guarantee. If exactly one transformed interval is a singleton and V_0>0, revealing the nonconstant transformed coordinate is sufficient. This proves that, for the common-positive-radius historical pairs, whenever the transformed intervals are both nonconstant and the no-query zero guarantee fails, a single reveal does not guarantee zero uniformly. A perfect-readout query need not be physically possible without a full I-V measurement. One could substitute any independently certified restriction of the feasible set, but the exact formulas then require the stated reveal model.

Illustration (mathematical, not field): both intervals [90,91], forecasts (90,91). MAE V_0=1 pp, min_i V_i=0.5 pp, V_2=0. A tolerance 0.5 pp needs one perfect reveal in the worst case, whereas zero needs two. In a different example forecasts (95,96), intervals [90,91] and [90.5,91.5], both transformed intervals are {95}; zero MAE regret requires no query even though physical order can reverse. MSE does not have this clipping property.

## 2. Fixed-incumbent offline minimum-cost zero-regret certification, arbitrary n
This is a different problem from Section 1: the assigned forecasts z_i remain fixed, even after queries. The realized truth y is hidden to the policy, and known only to the offline benchmark. The box after revealing Q has coordinates [y_i,y_i] for i in Q and the original intervals otherwise. By the RA-1 zero-regret theorem, for every z_i<z_j a conflict is present iff

    MAE: min(U_i,z_j) > max(L_j,z_i),
    MSE: U_i > L_j.

Equal forecasts impose no constraint. If the incumbent has positive realized regret, no subset can certify zero because the actual truth belongs to every residual box; mark infeasible, not a query failure or a guarantee of correctness. Otherwise define a graph of original conflicting unordered pairs (ordering inside each test follows z). Removing uncertainty cannot create a new conflict. Every original edge must have at least one endpoint queried. If revealing only i leaves the edge conflicting, then j is forced in every zero-certificate set, irrespective of queries elsewhere; similarly for j. Both reveals always resolve that edge because the realized incumbent is optimal. Let F be the union of all such forced vertices and E' the original edges with neither endpoint in F. For nonnegative query costs c_i, the exact minimum certificate cost is

    sum_{i in F} c_i + minimum weighted vertex-cover cost of (V\F,E').

Proof: necessity follows from the preceding local tests, and any certificate includes F and covers E'. Conversely, for a chosen forced vertex incident to an edge, either revealing that vertex suffices, or the other vertex is itself forced by the single-reveal test. Any residual edge is covered; both singleton choices suffice there by definition of F. With both endpoints revealed an edge is resolved by realized optimality. Nonedges cannot become conflicts. RA-1 pairwise characterization then proves global zero regret. This is an exact graph reduction, not a proof of a polynomial algorithm for the general weighted cover on these loss-specific graphs. Already-singleton intervals cost no reveal; with positive costs they need never be selected. The offline optimum is a hindsight lower bound, not an implementable plan that knows the hidden y.

## 3. Online unit-cost witness policy for the fixed incumbent
While the residual conflict graph is nonempty, take its lexicographically first edge. If both endpoints have non-singleton intervals, query both; if only one remains non-singleton, query that one. If both endpoints are already known and remain conflicting, the incumbent cannot be certified at this realized truth. Otherwise stop when the graph is empty and issue the zero-regret certificate. At most n nontrivial reveals occur. If the incumbent is realized optimal, the algorithm ends with a valid certificate and uses at most twice the minimum offline number of queries for that same incumbent and realization. Proof: each iteration's set of newly queried vertices is a witness set intersecting any offline feasible Q. Omitting both unknown endpoints preserves an original conflict; omitting the single unknown endpoint preserves the conflict even if the other endpoint were revealed, because any less informative box still contains the conflicting residual projection. The witness sets are disjoint between iterations since no vertex is queried twice. Their cardinality is <=2, so summing yields the factor two. This is the standard witness-set proof pattern in explorable uncertainty, applied here to RA-1's loss-specific conflict criterion rather than a claim of a new competitive-analysis primitive. It does not apply to a changing incumbent, arbitrary costs, noisy reveals, or positive tolerance for general n. For the feasible realized incumbent test only, the reported synthetic ratio two is attained by the example in the result ledger. Do not generalize this to an optimal competitive lower bound for all policies.

## 4. Limits and interpretation
The two sections answer different questions. A fixed assignment with positive initial worst regret cannot uniformly reduce its worst regret over *all* outcomes merely by perfect queries without allowing reassignment or rejecting the assignment; the query certifies a realized subset, not a uniform improvement of the unchanged decision. Section 1 allows deterministic recourse and is prospective **conditional on a valid supplied box**. Section 2–3 check whether an unchanged assignment is certifiable and may reject. Do not conflate the hindsight benchmark with a prospective guarantee, or treat a two-query rule as an EL acquisition rule. Correlated errors, nonlinear information, imperfect queries, uncertain forecasts, changes to predicted endpoint multiset, and realistic costs require separate models. No independence, calibration, field saving, or physical fault mechanism inferred from synthetic tests or retrospective historical pairs.
