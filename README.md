# Exact Threshold and Sub-Threshold Schedules for High-Multiplicity g-Golomb Rulers

Complete Resolution of Problem 4 of Gupta and O'Bryant ([arXiv:2605.14229](https://arxiv.org/abs/2605.14229)) and Conjecture 6 of Akwei ([OEIS A400044](https://oeis.org/A400044))

Author: **Changrui Yao (Y Jason)** (`y22t19053`) · December 11, 2026

## Main Theorems

For a finite set $R \subset \mathbb{Z}$ and integer $d \ge 1$, write $r_R(d) = \lvert\lbrace x \in R : x + d \in R \rbrace\rvert$. A set $R$ is a **$g$-Golomb ruler** if $r_R(d) \le g$ for all $d \ge 1$, and $G(g, N)$ denotes the minimum diameter $\max R - \min R$ of an $N$-mark $g$-Golomb ruler. Gupta and O'Bryant (`arXiv:2605.14229`, Problem 4) asked for the exact threshold $g_0(n) = \min\lbrace g \ge 1 : G(g, g + n) = g + 2n - 2 \rbrace$ ([OEIS A400044](https://oeis.org/A400044)) and whether $G(g_0(n) - 1, g_0(n) - 1 + n) = g_0(n) + 2n - 2$ holds for all $n \ge 3$.

Using a hole-complement reformulation ("padded linear-multiplicity rulers"), Akwei (`doi:10.5281/zenodo.24369830`) established the padded greedy lower bound (Theorem 5), verified $g_0(n) = \text{A006463}(n)$ for $2 \le n \le 31$ and the sub-threshold equality for $3 \le n \le 12$, and conjectured equality for all $n$ (Conjecture 6). We prove both statements for all positive integers:

**Theorem 1 (Exact Threshold A400044).** *For every integer* $n \ge 2$,

$$
g_0(n) = \text{A006463}(n) = L(n + 1) - 2n,
$$

*where* $L(m) = \text{A392517}(m) = \frac{k^3 - k}{3} + (k + 1)\big(m - 1 - \frac{k(k - 1)}{2}\big)$ *with* $k = \lfloor (1 + \sqrt{8m - 7})/2 \rfloor$ *is the exact minimum diameter of an* $m$-*mark linear-multiplicity ruler* (Williams, `doi:10.5281/zenodo.24362078`).

**Theorem 2 (Exact Sub-Threshold Diameter).** *For every integer* $n \ge 3$,

$$
G\big(g_0(n) - 1, \thinspace g_0(n) - 1 + n\big) = g_0(n) + 2n - 2.
$$

## Verification Suite

All scripts have zero third-party dependencies:

```bash
# 1. Direct g-Golomb ruler verification for n = 2..100
python3 verify_all.py

# 2. Exact rational band & exceptional-line margins (h >= 151, 3h < d < 200h)
#    + Theorem 2 short-distance counts (1 <= d <= 3h).
#    Runs standalone from scratch, or optionally cross-checks Williams's MIDDLE_CERTIFICATE.json:
python3 verify_band_margins.py
python3 verify_band_margins.py --certificate path/to/MIDDLE_CERTIFICATE.json

# 3. Exhaustive C++17 finite-range verifier across all 45,753 integers 2 <= n <= 45,754 (1 <= h <= 150)
g++ -O3 -std=c++17 -fopenmp certify_finite_all.cpp -o certify_finite_all
./certify_finite_all
```

## Complete Proof

By Akwei's Hole Criterion (`doi:10.5281/zenodo.24369830`, Theorem 1), a $(g + n)$-mark $g$-Golomb ruler of diameter $M = g + 2n - 2 + \tau$ ($\tau \ge 0$) exists if and only if some hole subset $\mathcal{H} \subset [1, M - 1]$ of size $|\mathcal{H}| = n - 1 + \tau$ satisfies $r _ {\mathcal{H}}(d) + E _ {\mathcal{H}}(d) \le d - 1 + \tau$ for all $1 \le d \le M$, where $E _ {\mathcal{H}}(d) = \lvert\lbrace x \in \mathcal{H} : x < d \rbrace\rvert + \lvert\lbrace x \in \mathcal{H} : x > M - d \rbrace\rvert$.

### 1. Lower Bound: Evaluating Akwei's Padded Greedy Bound (Lemma 1)

In `doi:10.5281/zenodo.24369830` (Section 4, Theorem 5), Akwei proved the **padded greedy lower bound** $P(m) \ge \mathrm{PG}(m)$ for the minimum diameter $P(m)$ of an $m$-hole padded LM ruler ($\tau = 0$), yielding $g_0(n) \ge \mathrm{PG}(n - 1) - 2n + 2$ for all $n \ge 2$, where for $(e_0, e_1) \ne (1, 1)$ each interior gap $d \ge 2$ has capacity $c(d) = \max(0, d - 1 - [e_0 < d] - [e_1 < d])$ in $\mathcal{M}(e_0, e_1)$, $S(m; e_0, e_1)$ is the sum of the $m - 1$ smallest entries of $\mathcal{M}(e_0, e_1)$, and $\mathrm{PG}(m) = \min _ {(e_0, e_1) \ne (1, 1)} (e_0 + e_1 + S(m; e_0, e_1))$.

To evaluate $\mathrm{PG}(n - 1)$ in closed form, let $\mathcal{M} _ 0$ be the full LM gap multiset ($d - 1$ copies of each $d \ge 2$). For any integers $1 \le e_0 \le e_1$ with $(e_0, e_1) \ne (1, 1)$ (so $e_1 \ge 2$), checking multiplicities across $2 \le d \le e_0$ ($d - 1$), $d = e_0 + 1 < e_1 + 1$ ($d - 2 + 1 = d - 1$), $d = e_0 + 1 = e_1 + 1 \ge 3$ ($d - 3 + 2 = d - 1$), $e_0 + 1 < d < e_1 + 1$ ($d - 2$), $d = e_1 + 1 > e_0 + 1$ ($d - 3 + 1 = d - 2$), and $d > e_1 + 1$ ($\max(0, d - 3)\thinspace$) shows

$$
\lbrace e_0 + 1, \thinspace e_1 + 1 \rbrace \uplus \mathcal{M}(e_0, e_1) \subseteq \mathcal{M} _ 0.
$$

Thus $(e_0 + 1) + (e_1 + 1)$ together with any $n - 2$ elements of $\mathcal{M}(e_0, e_1)$ form $n$ elements of $\mathcal{M} _ 0$, summing to at least $L(n + 1)$. Consequently $\mathrm{PG}(n - 1) \ge L(n + 1) - 2$ (with equality at $e_0 = k$, $e_1 = k + [t = k - 1]$), so Akwei's Theorem 5 gives $M \ge \mathrm{PG}(n - 1) = L(n + 1) - 2$ and $g_0(n) \ge L(n + 1) - 2n = \text{A006463}(n)$.

### 2. Explicit Padded AW Schedule and Sub-Threshold Augmentation

For $n = 2$, $g_0(2) = 1$, $M = 3$, and $\mathcal{H} _ 2 = \lbrace 1 \rbrace$. For every $n \ge 3$, write $n = \binom{k}{2} + 2 + t$ uniquely with $k \ge 2$ and $0 \le t \le k - 1$. Let $W _ {K}$ be Williams's AW gap word at cutoff $K = k + 1 = 2h + 1 + \eta$ ($\eta \in \lbrace 0, 1 \rbrace$, $H = h + 1$), whose core prefix $C _ {K}$ of length $\binom{k}{2}$ contains $s - 1$ copies of each $2 \le s \le k$ (with first gap $g_1 \ge H$ and last gap $\ge H$), followed by $k$ terminal copies of $K$.

- **Threshold Hole Set $\mathcal{H} _ n = \lbrace h_1 < \dots < h_m \rbrace$ ($m = n - 1$, $\tau = 0$):** Set $e_0 = k = K - 1$, $e_1 = k + [t = k - 1]$, and take the $m - 1 = \binom{k}{2} + t$ interior gaps to be the prefix $W _ {K}^{(m-1)}$ ($C _ {K}$ followed by $t$ copies of $K$). Then $\mathcal{H} _ n = k + A _ {K}^{(m)} \subset [1, M - 1]$ with $M = L(n + 1) - 2 = \text{A006463}(n) + 2n - 2$.
- **Sub-Threshold Hole Set $\mathcal{H}' _ n$ ($|\mathcal{H}' _ n| = n$, $\tau = 1$, for $n \ge 12$, $k \ge 5$):** Set $\mathcal{H}' _ n = \mathcal{H} _ n \cup \lbrace x^{\ast} \rbrace$ inside the same $[1, M - 1]$ using:
  - **Placement (L):** $x^{\ast} = K - 2 = k - 1$, when $K$ is odd ($k$ even) or $t = 0$;
  - **Placement (R):** $x^{\ast} = h_m + 2$ (equivalently $M - (k - 2)$ for $1 \le t \le k - 2$ and $M - (k - 1)$ for $t = k - 1$), when $K$ is even ($k$ odd) and $t \ge 1$.
  Small cases $3 \le n \le 11$ are realized by `[1,3,4]`, `[1,2,5,7]`, `[1,2,6,8,11]`, `[1,3,6,7,11,14]`, `[1,3,6,7,12,15,19]`, `[1,3,6,9,13,14,19,23]`, `[1,3,6,9,13,17,22,23,28]`, `[1,3,7,10,13,17,22,27,32,33]`, `[1,3,7,10,13,17,22,27,32,38,39]`.

### 3. Boundary Caps, Rational Band Certificate ($h \ge 151$), and Theorem 1 Tail

1. **Boundary & Total Caps (Lemma 2):** (i) $E _ {\mathcal{H} _ n}(d) = 0$ for $1 \le d \le K - 1$; (ii) at $d = K$, adjacent interior gaps sum to $\ge K + 1 = k + 2$, so $r _ {\mathcal{H} _ n}(K) = t$ and $r _ {\mathcal{H} _ n}(K) + E _ {\mathcal{H} _ n}(K) = t + 2 - [t = K - 2] \le K - 1$; (iii) because both endpoint interior gaps of $W _ {K}^{(m-1)}$ are $\ge H$, $E _ {\mathcal{H} _ n}(d) = 2$ throughout $K + 1 \le d \le 3h$; (iv) because every pair of adjacent interior gaps sums to $\ge k + 2 \ge 2H > 2h$, $E _ {\mathcal{H} _ n}(d) \le 2\lfloor 2(d - 1)/(k + 2)\rfloor < 2d/H < 2d/h$ for all $d \ge 1$; (v) for any $\mathcal{S} \subset [1, M - 1]$, $[x > M - d] + [x + d \in \mathcal{S}] \le 1$ implies $r _ {\mathcal{S}}(d) + E _ {\mathcal{S}}(d) \le 2|\mathcal{S}|$ for all $d \ge 1$.
2. **Theorem 1 Tail ($h \ge 151$):** Since $\mathcal{H} _ n$ is a translated prefix of $A _ {K}$, $r _ {\mathcal{H} _ n}(d) \le r _ {A _ {K}}(d)$. Short distances $1 \le d \le K$ follow from Lemma 2(i)–(ii), and on $K + 1 \le d \le 3h$ adding $E _ {\mathcal{H} _ n}(d) = 2$ to Williams's Lemma 3 counts ($2h - 2$, $2h - 1 - s$, or $\le 2h$) gives $\le d - 1$. On $3h < d < 200h$ ($u = d/h$, $p = 1/h \le P = 1/151$), subtracting $\frac{j + 1}{4} P$ from all 1,576 band margins in `MIDDLE_CERTIFICATE.json` (`verify_band_margins.py`) leaves exact rational margin $\ge \frac{22}{453}$ in both schedules (attained at band $j = 48$: $\frac{235}{1812} - \frac{49}{604} = \frac{22}{453} > 0$), and all 6 exceptional lines keep margin $\ge \frac{18259}{68403} > 0.266$ per unit $h$. On $200h \le d < n _ K$, Williams's Lemma 4 ($r \le \frac{2d}{3} + \frac{182H}{3}$) plus $E < \frac{2d}{H}$ leaves slack $\ge +444.33$; on $n _ K \le d \le 2m < 4H^2$ ($d > 302h$), $\frac{3b}{4H} + \frac{d}{8H^2} < \frac{5}{4} < 2$ bounds distinct-row matches by $2$ per phase pair ($r \le \frac{2d}{3} + \frac{278H}{3}$), leaving slack $\ge +551.33$; and $d \ge 2m + 1$ follows from Lemma 2(v).

### 4. Exact Short-Distance Count ($1 \le d \le 3h$) and Tail for Theorem 2

For $\mathcal{H}' _ n = \mathcal{H} _ n \cup \lbrace x^{\ast} \rbrace$ ($k \ge 5$), decompose $r _ {\mathcal{H}' _ n}(d) + E _ {\mathcal{H}' _ n}(d) = \big(r _ {\mathcal{H} _ n}(d) + E _ {\mathcal{H} _ n}(d)\big) + \Delta(d)$, where $\Delta(d) = \rho(d) + [x^{\ast} < d] + [x^{\ast} > M - d]$ and $\rho(d) = \lvert\lbrace x \in \mathcal{H} _ n : |x - x^{\ast}| = d \rbrace\rvert$. Because $x^{\ast}$ lies strictly outside $\mathcal{H} _ n$ ($x^{\ast} < h_1$ under (L), $x^{\ast} > h_m$ under (R)), $\rho(d) \le 1$ for every $d \ge 1$ and $\Delta(d) \le 3$ everywhere. Since $r _ {\mathcal{H} _ n}(d) + E _ {\mathcal{H} _ n}(d) = d - 1$ has zero slack at several short distances $d \le 3h$, we verify $r _ {\mathcal{H}' _ n}(d) + E _ {\mathcal{H}' _ n}(d) \le d$ on $1 \le d \le \max(K, 3h)$ in three exact ranges:

- **(a) $1 \le d \le K - 1$:** Here $E _ {\mathcal{H} _ n}(d) = 0$ and only single interior gaps can equal $d$, so $r _ {\mathcal{H} _ n}(d) = d - 1$ (and $0$ at $d = 1$). We verify $\Delta(d) \le 1$:
  - Under **(L)** ($x^{\ast} = K - 2$, $h_1 = K - 1$, $h_2 = K - 1 + g_1$): $[x^{\ast} > M - d] = 0$ and $[x^{\ast} < d] = 1$ only at $d = K - 1$. For odd $K = 2h + 1$, $g_1 = H = h + 1$, so $h_2 - x^{\ast} = h + 2 < K - 1$ and $h_3 - x^{\ast} \ge (h + 2) + 2h = 3h + 2 > K - 1$; for even $K = 2h + 2$ ($t = 0$), $g_1 = G_R = H + h = 2h + 1 = K - 1$, so $h_2 - x^{\ast} = K > K - 1$. In both parities $\rho(d) = 1$ on $d \le K - 1$ only at $d = 1$ (and $d = h + 2$ when $K$ is odd), never at $d = K - 1$, giving $\Delta(d) \le 1$.
  - Under **(R)** ($K$ even, $t \ge 1$, $x^{\ast} = h_m + 2$, last interior gap $= K$): $[x^{\ast} < d] = 0$, $\rho(d) = 1$ on $d \le K - 1$ only at $d = x^{\ast} - h_m = 2$ (since $x^{\ast} - h _ {m-1} = K + 2 > K - 1$), and $[x^{\ast} > M - d] = 1$ only for $d > M - x^{\ast} = e_1 - 2 \ge K - 3$ (i.e., $d \ge K - 2 > 2$ for $k \ge 5$). Hence $\rho(d)$ and $[x^{\ast} > M - d]$ never coincide on $1 \le d \le K - 1$, giving $\Delta(d) \le 1$.
- **(b) $d = K$:** By Lemma 2(ii), $r _ {\mathcal{H} _ n}(K) + E _ {\mathcal{H} _ n}(K) = t + 2 - [t = K - 2]$, leaving Theorem 2 slack $K - (r + E) \ge 1$ for all $t \ge 1$ (attained at $t \in \lbrace K - 3, K - 2 \rbrace$) and $K - 2 \ge 4$ at $t = 0$ ($k \ge 5$). Under (L), $[x^{\ast} < K] = 1$, $[x^{\ast} > M - K] = 0$, and $\rho(K) = [1 + g_1 = K]$, which is $0$ for odd $K$ and $1$ for even $K$ (where $t = 0$), so $\Delta(K) = 2$ only at $t = 0$ (giving $2 + 2 = 4 \le K$). Under (R) ($t \ge 1$), $[x^{\ast} > M - K] = 1$, $[x^{\ast} < K] = 0$, and $x^{\ast} - h_m = 2 < K < K + 2 = x^{\ast} - h _ {m-1}$ gives $\rho(K) = 0$, so $\Delta(K) = 1$ and $r _ {\mathcal{H}' _ n}(K) + E _ {\mathcal{H}' _ n}(K) \le K$.
- **(c) $K + 1 \le d \le 3h$:** Here $E _ {\mathcal{H} _ n}(d) = 2$, $r _ {\mathcal{H} _ n}(d) \le r _ {A _ K}(d)$, and exactly one boundary indicator of $x^{\ast}$ equals $1$, so $r _ {\mathcal{H}' _ n}(d) + E _ {\mathcal{H}' _ n}(d) \le r _ {A _ K}(d) + 3 + \rho(d)$. Writing $d = 2H + s$ ($s \ge \eta$), Williams's Lemma 3 gives $r _ {A _ K}(d) = 2h - 2$ ($s = 0, \eta = 0$), $2h - 1 - s$ ($s \ge 1, \eta = 0$), $2h$ ($s = 1, \eta = 1$), and $2h + 1 - s \le 2h - 1$ ($s \ge 2, \eta = 1$). Since $\rho(d) \le 1$, $r _ {A _ K}(d) + 3 + \rho(d) \le 2h + 2 + s = d$ holds in every case **except** even $K$ ($\eta = 1$) at $s = 1$ ($d = 2H + 1 = K + 1$), where $r _ {A _ K}(K + 1) = 2h = d - 3$ requires $\rho(K + 1) = 0$. That holds in both placements:
  - Under **(L)** ($K$ even, so $t = 0$): $x^{\ast} + (K + 1) = (K - 2) + (K + 1) = 2K - 1$, which lies strictly between $h_2 = (K - 1) + (K - 1) = 2K - 2$ and $h_3 = h_2 + H = 2K - 2 + H$ (since $H \ge 3$).
  - Under **(R)** ($K$ even, $t \ge 1$): $x^{\ast} - (K + 1) = (h_m + 2) - (K + 1) = h_m - (K - 1)$, which lies strictly between $h _ {m-1} = h_m - K$ and $h_m$.
  Hence $\rho(K + 1) = 0$ and $r _ {\mathcal{H}' _ n}(K + 1) + E _ {\mathcal{H}' _ n}(K + 1) \le 2h + 3 = K + 1 = d$.

- **Remaining Ranges for Theorem 2 ($h \ge 151$ and $1 \le h \le 150$):** On $3h < d < 200h < M/2$, $[x^{\ast} < d] + [x^{\ast} > M - d] \le 1$ gives $\Delta(d) \le 2$ (net $+1$ over the $+1$ budget, i.e., $+P = \frac{3}{453}$), leaving uniform band margin $\ge \frac{22}{453} - \frac{3}{453} = \frac{19}{453} > 0$ (and $\ge \frac{16}{453} > 0$ even under the coarse $\Delta \le 3$ bound) and exceptional-line margin $\ge \frac{17806}{68403} > 0.260$ (`verify_band_margins.py`). On $200h \le d \le 2n$, $\Delta(d) \le 3$ leaves slacks $> +442$ and $> +549$; for $d \ge 2n + 1$, Lemma 2(v) gives $r _ {\mathcal{H}' _ n}(d) + E _ {\mathcal{H}' _ n}(d) \le 2n < d$. All finite integers $3 \le n \le 45,754$ ($1 \le h \le 150$) are certified with `0` failures by `certify_finite_all.cpp`.

## Acknowledgments

We thank **John Akwei** for independently verifying the proof and finite certificates up to $k \le 1200$ ($n \le 719,601$), noting the direct connection of Lemma 1 to his padded greedy bound (`doi:10.5281/zenodo.24369830`, Theorem 5), and supplying the clean three-part short-distance count `(a)–(c)` on $1 \le d \le 3h$ for Theorem 2. We also thank **Aditya Gupta** and **Kevin O'Bryant** for posing Problem 4 in `arXiv:2605.14229` and **Ariel Williams** for the AW linear-multiplicity certificates (`doi:10.5281/zenodo.24362078`).
