# Five probes · an alternative certificate

**Andrei Toma and Antonio Clim**

This calculation accompanies Online Resource 1, Sections F4 and S3. Use the definitions, ordering and direct system of S3.1–S3.2 and the rational multiplier test of S3.4 there. The two headings below preserve the original numbering of this separate calculation. Only the direct system is needed in the article. Its equality analysis uses the strict coefficient in (F13).

### S3.4. A second proof using both short weights

Keep (F8), (F10) and (F11), with $\kappa=5/2$. Allow $q(N)\le7/10$ and put $p_*=(1-4u/5)/6$. For $x>d$ the scaled expected loss is at most $1+7J_0/10-\sum_i q_i F_i$. Subtracting $5/(12x')$ from its constant term gives the required credit. Using $J_0\le u+ub/2$ gives

$$
\frac16+\frac{17J_0}{60}-\frac5{12}(u+b)
\le p_*-\left(\frac5{12}-\frac{17u}{120}\right)b
\le p_*(1-\kappa b).
$$

The last inequality has slack $23ub/120$. As before, only $b<2/5$ needs attention and $x=d$ is covered directly. It therefore suffices to prove

$$
\sum_l r_l\le6+\frac{24}5u,\qquad
\sum_{l\in N}r_l\le\frac{21}5+\frac{84}{25}u .
$$

Multiplication by $p_*$ bounds the two masses by $1-16u^2/25$ and $7(1-16u^2/25)/10$ respectively. Assign $p_*r_i$ to each edge and place the remainder on the star. This covers every active row by (F11).

To prove the budgets, work in a row attaining a positive residual on $l$. In a retained triangle write $m=r_i\le M=r_j$ and set $U_s=U+2(1-s)/5$. Since $b_i\le2(1-m)/5$ and $b_j\le2(1-M)/5$, (F10) with $\lambda=\lambda_i$ gives

$$
S_t\ge m[1-AU_M(1-\lambda)]_++M[1-AU_m\lambda]_+ .
$$

Up to $\lambda=1/(AU_m)$ the slope is at most $A(mU_M-MU_m)\le0$. Thereafter the first term is non-decreasing and the second vanishes. Evaluating at the breakpoint and dropping the positive part yields

$$
S_t\ge m(1-AU_M+U_M/U_m)\ge H(m,M,u)-Ub,
$$

$$
H(m,M,u)=m[1-U_M(U-1/U_m)] .
$$

Here $A=U+b$ and $mU_M\le mU_m\le U$, since $U-mU_m=(1-m)(U-2m/5)$. At $u=0$ replacing $U_M$ by $U_m$ gives $H\ge h(m)$. We also have

$$
H(m,M,0)\ge\frac7{10}m-\frac3{100}(1-M).
$$

For $m\ge1/4$ this follows from $h(m)\ge7m/10$. For $m<1/4$ use $1-1/U_m\le2/7$ to bound $H$ below by $5m/7-(4m/35)(1-M)$, where $4m/35<3/100$.

For fixed weights differentiation gives

$$
-\partial_u H=m[U-1/U_m+U_M(1+1/U_m^2)]\le m(U+U_m).
$$

The right side is at most both $2U$ and $m(12/5+2u)$. Integrating from zero to $u\le1/10$ gives

$$
H(m,M,u)\ge H(m,M,0)-\min\{21u/10,5um/2\}.
$$

Now set $z_t=\max(0,H(m,M,u))$. We have $z_t\le1$ and $S_t\ge z_t-Ub$ by non-negativity. For any weights $0\le\omega_t\le1$ on the triangles with long edge $l$ and $\sum_t\omega_t\le9/4$, (F11) gives

$$
r_l+\sum_t\omega_t z_t\le1-(\kappa-U\sum_t\omega_t)b\le1 ,
$$

since $9U/4\le99/40<5/2$. This eliminates the representative parameters from the linear systems.

### S3.5. Second system and subdivision

Fix a closed interval $[v,w]\subseteq[0,1/10]$ containing $u$. Use the unit cube in $u,r_l,z_t$. The checker multiplies each of the following interval, triangle and edge inequalities by 3,200. Begin with $u\le w$ and append $-u\le-v$ only if $v>0$. For each triangle append $m-M\le0$ and then

$$
(7/10-5w/2)m+3M/100-z_t\le3/100 .
$$

For each $j=2,3,4$ in turn append the two rows

$$
(3/5+j/5-5w/2)m-z_t\le j^2/40,
$$

$$
(3/5+j/5)m-21u/10-z_t\le j^2/40 .
$$

These follow from the tangents to $h$ at $j/4$ and the two integrated bounds. Finally, for each edge append $r_l+\sum_t\omega_t z_t\le1$ for every singleton and then every pair in the order of S3.2, giving each selected triangle weight one and all others zero. If three triangles have long edge $l$, append the three permutations of $(1,1,1/4)$, placing the quarter weight in increasing order of triangle index. There are at most three such triangles since each requires a distinct intermediate vertex.

With $B=19200$ for five vertices and $B=13440$ for four, the respective targets are

$$
3200\sum_l r_l-(4B/5)u\le B .
$$

Dividing by 3,200 yields precisely the budgets in S3.4. The stream `alternative.json` lists one tree per ordered case in S3.1, in preorder. Each root starts with $3200u\in[0,320]$. A `null` entry instructs the checker to verify both closed halves, left first. Any other entry must certify the entire current interval. After at most five bisections the endpoints remain even integers in scaled units, so the coefficients involving $5w/2$ become integers on scaling. Induction on the tree proves coverage of each root, including the endpoints of every split.

