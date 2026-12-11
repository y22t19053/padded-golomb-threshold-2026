import math

def A392517(m):
    if m <= 1:
        return 0
    k = (1 + math.isqrt(8 * m - 7)) // 2
    return (k**3 - k) // 3 + (k + 1) * (m - 1 - k * (k - 1) // 2)

def A006463(n):
    return 0 if n <= 1 else A392517(n + 1) - 2 * n

def aw_core(kp1):
    eta = 1 if (kp1 % 2 == 0) else 0
    h = (kp1 - 1) // 2 if (kp1 % 2 == 1) else (kp1 - 2) // 2
    H, R, w = h + 1, h - 1 + eta, []
    for a in range(R, 0, -1):
        Ga = H + a
        if eta == 0:
            w.append(H)
            for b in range(1, a + 1):
                w.extend([Ga, H + eta - b, Ga, H + b])
        else:
            for b in range(1, a):
                w.extend([Ga, H + eta - b, Ga, H + b])
            w.extend([Ga, H + eta - a, Ga])
    if eta == 0:
        w.append(H)
    return w

def build_threshold_holes(n):
    if n == 2:
        return 1, 3, [1]
    k = (1 + math.isqrt(8 * (n - 2) + 1)) // 2
    while k * (k - 1) // 2 + 2 + k <= n:
        k += 1
    while k * (k - 1) // 2 + 2 > n:
        k -= 1
    t = n - (k * (k - 1) // 2 + 2)
    H = [k]
    for g in aw_core(k + 1):
        H.append(H[-1] + g)
    for _ in range(t):
        H.append(H[-1] + (k + 1))
    M = H[-1] + (k if t <= k - 2 else k + 1)
    return A006463(n), M, H

SMALL_SUB = {
    3: [1, 3, 4], 4: [1, 2, 5, 7], 5: [1, 2, 6, 8, 11],
    6: [1, 3, 6, 7, 11, 14], 7: [1, 3, 6, 7, 12, 15, 19],
    8: [1, 3, 6, 9, 13, 14, 19, 23], 9: [1, 3, 6, 9, 13, 17, 22, 23, 28],
    10: [1, 3, 7, 10, 13, 17, 22, 27, 32, 33],
    11: [1, 3, 7, 10, 13, 17, 22, 27, 32, 38, 39],
}

def build_subthreshold_holes(n):
    g0, M, H = build_threshold_holes(n)
    if n in SMALL_SUB:
        return g0 - 1, M, SMALL_SUB[n]
    k = H[0]
    t = n - (k * (k - 1) // 2 + 2)
    x_star = (k - 1) if (k % 2 == 0 or t == 0) else (M - (k - 1) if t == k - 1 else M - (k - 2))
    return g0 - 1, M, sorted(H + [x_star])

def check_ruler(M, holes, g_cap, expected_marks):
    hs = set(holes)
    assert len(hs) == len(holes) and all(1 <= x < M for x in hs)
    R = [x for x in range(M + 1) if x not in hs]
    assert len(R) == expected_marks
    cnt = [0] * (M + 1)
    for i, ri in enumerate(R):
        for j in range(i + 1, len(R)):
            cnt[R[j] - ri] += 1
    assert max(cnt) <= g_cap

if __name__ == "__main__":
    for n in range(2, 101):
        g0, M, H = build_threshold_holes(n)
        check_ruler(M, H, g0, g0 + n)
        if n >= 3:
            g1, M1, H1 = build_subthreshold_holes(n)
            check_ruler(M1, H1, g1, g1 + n)
    print("PASS: All threshold (n=2..100) and sub-threshold (n=3..100) g-Golomb rulers verified 100%.")
