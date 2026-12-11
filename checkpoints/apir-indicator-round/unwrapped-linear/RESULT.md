# Eight-address obstruction with raw integer offsets

Let i=(a,b,c) range over the 8 Boolean triples, v_i=(1,a,b,c) and P_i(q)=v_i·A(q) for a completely arbitrary four-vector of functions A. For each i use two actual equations P_i(q+v_i)−P_i(q)=[i=000]. Multiply each by (−1)^{a+b+c}.

| Start q | End q+v_i |
|---|---|
| (0,1−a,0,0) | (1,1,b,c) |
| (1,1,1−b,1−c) | (2,1+a,1,1) |

Only eight distinct addresses occur. At time zero, fix a. Summing (−1)^{b+c}(1,a,b,c) over b,c gives zero, canceling all coefficients there. The same computation cancels the time-two coefficients. At a middle address (1,1,b,c), incoming rows have selector (1,a,b,c), outgoing rows have selector (1,a,1−b,1−c). Replacing both b and c by their complements preserves (−1)^{a+b+c}. Thus the net selector is (0,0,2b−1,2c−1), independent of a, and its signed sum over a vanishes. The total left side is zero. Only i=000 contributes on the right side, twice with weight +1. Hence the equations are inconsistent over the integers, the rationals and every odd characteristic. In characteristic two this certificate has zero right side.

The integer box containing the points is [0,2]×[0,2]×[0,1]². The proof uses a common A(q) at endpoints; it also works when first and second stages use distinct banks only if the stated common potential is otherwise recovered. It does not exclude a different query graph, a different selector space, or arbitrary joint PIR decoding.

Replay: python3 -B check.py. certificate.json lists all actual row indices, points and integer dual weights. check.log contains the exact cancellation and mod-three residue.
