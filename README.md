# Exact Threshold and Sub-Threshold Schedules for High-Multiplicity g-Golomb Rulers

Complete Resolution of Problem 4 of Gupta and O'Bryant ([arXiv:2605.14229](https://arxiv.org/abs/2605.14229)) and Conjecture 6 of Akwei ([OEIS A400044](https://oeis.org/A400044))

Author: **Changrui Yao (Y Jason)** (`y22t19053`) · December 11, 2026

## Main Theorems

For a finite set $R \subset \mathbb{Z}$ and integer $d \ge 1$, write $r_R(d) = \lvert\lbrace x \in R : x + d \in R \rbrace\rvert$. A set $R$ is a **$g$-Golomb ruler** if $r_R(d) \le g$ for all $d \ge 1$, and $G(g, N)$ denotes the minimum diameter $\max R - \min R$ of an $N$-mark $g$-Golomb ruler. Gupta and O'Bryant (`arXiv:2605.14229`, Problem 4) asked for the exact threshold $g_0(n) = \min\lbrace g \ge 1 : G(g, g + n) = g + 2n - 2 \rbrace$ ([OEIS A400044](https://oeis.org/A400044)) and whether $G(g_0(n) - 1, g_0(n) - 1 + n) = g_0(n) + 2n - 2$ holds for all $n \ge 3$. Akwei (`doi:10.5281/zenodo.24369830`) verified $g_0(n) = \text{A006463}(n)$ for $2 \le n \le 31$ and the sub-threshold equality for $3 \le n \le 12$. We prove both statements for all positive integers:

**Theorem 1 (Exact Threshold A400044).** *For every integer* $n \ge 2$,

$$
g_0(n) = \text{A006463}(n) = L(n + 1) - 2n,
$$

*where* $L(m) = \text{A392517}(m) = \frac{k^3 - k}{3} + (k + 1)\big(m - 1 - \frac{k(k - 1)}{2}\big)$ *with* $k = \lfloor (1 + \sqrt{8m - 7})/2 \rfloor$ *is the exact minimum diameter of an* $m$-*mark linear-multiplicity ruler* (Williams, `doi:10.5281/zenodo.24362078`).

**Theorem 2 (Exact Sub-Threshold Diameter).** *For every integer* $n \ge 3$,

$$
G\big(g_0(n) - 1, \thinspace g_0(n) - 1 + n\big) = g_0(n) + 2n - 2.
$$

## Complete Proof

By Akwei's Hole Criterion (`Theorem 1`), a $(g + n)$-mark $g$-Golomb ruler of diameter $M = g + 2n - 2 + \tau$ ($\tau \ge 0$) exists if and only if some hole subset $\mathcal{H} \subset [1, M - 1]$ of size $|\mathcal{H}| = n - 1 + \tau$ satisfies $r _ {\mathcal{H}}(d) + E _ {\mathcal{H}}(d) \le d - 1 + \tau$ for all $1 \le d \le M$, where $E _ {\mathcal{H}}(d) = \lvert\lbrace x \in \mathcal{H} : x < d \rbrace\rvert + \lvert\lbrace x \in \mathcal{H} : x > M - d \rbrace\rvert$.

### 1. Lower Bound via Multiset Inclusion (Lemma 1)

Let $\mathcal{M} _ 0$ be the full LM gap multiset ($d - 1$ copies of each $d \ge 2$). For any integers $1 \le e_0 \le e_1$ with $(e_0, e_1) \ne (1, 1)$ (so $e_1 \ge 2$), let $\mathcal{M}(e_0, e_1)$ have $c(d) = \max(0, d - 1 - [e_0 < d] - [e_1 < d])$ copies of each $d \ge 2$. Checking multiplicities across $2 \le d \le e_0$ ($d - 1$), $d = e_0 + 1 < e_1 + 1$ ($d - 2 + 1 = d - 1$), $d = e_0 + 1 = e_1 + 1 \ge 3$ ($d - 3 + 2 = d - 1$), $e_0 + 1 < d < e_1 + 1$ ($d - 2$), $d = e_1 + 1 > e_0 + 1$ ($d - 3 + 1 = d - 2$), and $d > e_1 + 1$ ($\max(0, d - 3)\relax$) shows

$$
\lbrace e_0 + 1, \thinspace e_1 + 1 \rbrace \uplus \mathcal{M}(e_0, e_1) \subseteq \mathcal{M} _ 0.
$$

In any $(n - 1)$-hole padded LM ruler ($\tau = 0$), $(e_0, e_1) \ne (1, 1)$ and the $n - 2$ interior gaps form a sub-multiset of $\mathcal{M}(e_0, e_1)$. Thus $(e_0 + 1) + (e_1 + 1)$ plus the $n - 2$ interior gaps form $n$ entries of $\mathcal{M} _ 0$, summing to at least $L(n + 1)$. Hence $M \ge L(n + 1) - 2$ and $g_0(n) \ge L(n + 1) - 2n = \text{A006463}(n)$.

### 2. Explicit Padded AW Schedule and Sub-Threshold Augmentation

For $n = 2$, $g_0(2) = 1$, $M = 3$, and $\mathcal{H} _ 2 = \lbrace 1 \rbrace$. For every $n \ge 3$, write $n = \binom{k}{2} + 2 + t$ uniquely with $k \ge 2$ and $0 \le t \le k - 1$. Let $W _ {k+1}$ be Williams's AW gap word at cutoff $k' = k + 1 = 2h + 1 + \eta$ ($H = h + 1$), whose core prefix $C _ {k+1}$ of length $\binom{k}{2}$ contains $s - 1$ copies of each $2 \le s \le k$ (with first and last gaps $\ge H$), followed by $k$ terminal copies of $k + 1$.

- **Threshold Hole Set $\mathcal{H} _ n$ ($|\mathcal{H} _ n| = m = n - 1$, $\tau = 0$):** Set $e_0 = k$, $e_1 = k + [t = k - 1]$, and take the $m - 1 = \binom{k}{2} + t$ interior gaps to be the prefix $W _ {k+1}^{(m-1)}$ ($C _ {k+1}$ followed by $t$ copies of $k + 1$). Then $\mathcal{H} _ n = k + A _ {k+1}^{(m)} \subset [1, M - 1]$ with $M = L(n + 1) - 2 = \text{A006463}(n) + 2n - 2$.
- **Sub-Threshold Hole Set $\mathcal{H}' _ n$ ($|\mathcal{H}' _ n| = n$, $\tau = 1$, for $n \ge 12$, $k \ge 5$):** Set $\mathcal{H}' _ n = \mathcal{H} _ n \cup \lbrace x^{\ast} \rbrace$ inside the same $[1, M - 1]$, where $x^{\ast} = k - 1$ (if $k$ is even or $t = 0$), $x^{\ast} = M - (k - 2)$ (if $k$ is odd and $1 \le t \le k - 2$), and $x^{\ast} = M - (k - 1)$ (if $k$ is odd and $t = k - 1$); small cases $3 \le n \le 11$ are realized by `[1,3,4]`, `[1,2,5,7]`, `[1,2,6,8,11]`, `[1,3,6,7,11,14]`, `[1,3,6,7,12,15,19]`, `[1,3,6,9,13,14,19,23]`, `[1,3,6,9,13,17,22,23,28]`, `[1,3,7,10,13,17,22,27,32,33]`, `[1,3,7,10,13,17,22,27,32,38,39]`.

### 3. Boundary Caps, Rational Band Certificate ($h \ge 151$), and Finite Exhaustion ($1 \le h \le 150$)

1. **Boundary & Total Caps (Lemma 2):** (i) $E _ {\mathcal{H} _ n}(d) = 0$ for $1 \le d \le k$; (ii) at $d = k + 1$, adjacent interior gaps sum to $\ge k + 2$, so $r _ {\mathcal{H} _ n}(k + 1) = t$ and $r + E = t + (2 - [t = k - 1]) \le k$; (iii) because both endpoint interior gaps of $W _ {k+1}^{(m-1)}$ are $\ge H$, $E _ {\mathcal{H} _ n}(d) = 2$ throughout $k + 2 \le d \le 3h$; (iv) because every pair of adjacent interior gaps sums to $\ge k + 2 \ge 2H > 2h$, $E _ {\mathcal{H} _ n}(d) \le 2\lfloor 2(d - 1)/(k + 2)\rfloor < 2d/H < 2d/h$ for all $d \ge 1$; (v) for any $\mathcal{S} \subset [1, M - 1]$, $\mathbb{I}[x > M - d] + \mathbb{I}[x + d \in \mathcal{S}] \le 1$ implies $r _ {\mathcal{S}}(d) + E _ {\mathcal{S}}(d) \le 2|\mathcal{S}|$ for all $d \ge 1$.
2. **Infinite Tail ($h \ge 151$):** Since $\mathcal{H} _ n$ is a translated prefix of $A _ {k+1}$, $r _ {\mathcal{H} _ n}(d) \le r _ {A _ {k+1}}(d)$. On $k + 2 \le d \le 3h$, adding $E = 2$ to Williams's Lemma 3 counts ($2h - 2$, $2h - 1 - w$, or $\le 2h$) gives $\le d - 1$. On $3h < d < 200h$ ($u = d/h$, $p = 1/h \le P = 1/151$), adding $E(d)/h < 2up \le \frac{j + 1}{4} P$ to all 1,576 bands $D_j = [j/8, (j+1)/8] \times [0, P]$ and $2(s + \max(0, cP))P$ to all 6 exceptional lines leaves exact rational margin $\ge \frac{22}{453}$ for Theorem 1 (attained at band $j = 48$: $\frac{235}{1812} - \frac{49}{604} = \frac{22}{453} > 0$) and $\ge \frac{19}{453} > 0$ for Theorem 2. On $200h \le d < n _ {k+1}$, Lemma 4 ($r \le \frac{2d}{3} + \frac{182H}{3}$) plus $2d/H$ leaves slack $\ge +444.33$; on $n _ {k+1} \le d \le 2m < 4H^2$ ($d > 302h$), $\frac{3b}{4H} + \frac{d}{8H^2} < \frac{5}{4} < 2$ bounds distinct-row matches by $2$ per phase pair ($r \le \frac{2d}{3} + \frac{278H}{3}$), leaving slack $\ge +551.33$; and $d \ge 2m + 1$ (resp. $d \ge 2n + 1$) follows from Lemma 2(v).
3. **Finite Heights ($1 \le h \le 150$, all $45,753$ integers $2 \le n \le 45,754$):** Exhaustively certified with `0` failures (`certify_finite_all.cpp`, `verify_all.py`).
