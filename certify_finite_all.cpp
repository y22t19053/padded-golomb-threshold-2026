// certify_finite_all.cpp
// Exhaustive C++17 finite-range verifier for:
//   - Theorem 1 (OEIS A400044 / Conjecture 6 & arXiv:2605.14229 Problem 4a):
//       g_0(n) = A006463(n) = L(n + 1) - 2n  for all 2 <= n <= 45,754 (1 <= h <= 150, k = 2..302)
//   - Theorem 2 (arXiv:2605.14229 Problem 4b):
//       G(g_0(n) - 1, g_0(n) - 1 + n) = g_0(n) + 2n - 2  for all 3 <= n <= 45,754
//
// Compile (with OpenMP):  g++ -O3 -std=c++17 -fopenmp certify_finite_all.cpp -o certify_finite_all
// Compile (single-core):  g++ -O3 -std=c++17 certify_finite_all.cpp -o certify_finite_all

#include <algorithm>
#include <atomic>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

static vector<int> aw_core(int kp1) {
    int eta = (kp1 % 2 == 0) ? 1 : 0;
    int h = (kp1 % 2 == 1) ? (kp1 - 1) / 2 : (kp1 - 2) / 2;
    int H = h + 1, R = h - 1 + eta;
    vector<int> w;
    w.reserve((kp1 - 1) * (kp1 - 2) / 2);
    for (int a = R; a >= 1; --a) {
        int Ga = H + a;
        if (eta == 0) {
            w.push_back(H);
            for (int b = 1; b <= a; ++b) {
                w.push_back(Ga);
                w.push_back(H + eta - b);
                w.push_back(Ga);
                w.push_back(H + b);
            }
        } else {
            for (int b = 1; b < a; ++b) {
                w.push_back(Ga);
                w.push_back(H + eta - b);
                w.push_back(Ga);
                w.push_back(H + b);
            }
            w.push_back(Ga);
            w.push_back(H + eta - a);
            w.push_back(Ga);
        }
    }
    if (eta == 0) w.push_back(H);
    return w;
}

static int exact_M(int n) {
    int m = n + 1;
    int k = 1;
    while ((k + 1) * k / 2 <= m - 1) ++k;
    long long L = 1LL * (k * k * k - k) / 3 + 1LL * (k + 1) * (m - 1 - k * (k - 1) / 2);
    return static_cast<int>(L - 2);
}

static bool verify_hole_set(const vector<int>& H, int M, int tau) {
    for (int i = 0; i < static_cast<int>(H.size()); ++i) {
        if (H[i] < 1 || H[i] > M - 1) return false;
        if (i > 0 && H[i] <= H[i - 1]) return false;
    }
    for (int d = 1; d <= M; ++d) {
        int r = 0, E = 0;
        for (int i = 0; i < static_cast<int>(H.size()); ++i) {
            if (H[i] < d) ++E;
            if (H[i] > M - d) ++E;
            if (binary_search(H.begin(), H.end(), H[i] + d)) ++r;
        }
        if (r + E > d - 1 + tau) return false;
    }
    return true;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    atomic<long long> thm1_ok{0};
    atomic<long long> thm2_ok{0};
    atomic<int> fails{0};

    if (verify_hole_set({1}, exact_M(2), 0)) thm1_ok++;
    else fails++;

    const vector<pair<int, vector<int>>> small_thm2 = {
        {3, {1, 3, 4}},
        {4, {1, 2, 5, 7}},
        {5, {1, 2, 6, 8, 11}},
        {6, {1, 3, 6, 7, 11, 14}},
        {7, {1, 3, 6, 7, 12, 15, 19}},
        {8, {1, 3, 6, 9, 13, 14, 19, 23}},
        {9, {1, 3, 6, 9, 13, 17, 22, 23, 28}},
        {10, {1, 3, 7, 10, 13, 17, 22, 27, 32, 33}},
        {11, {1, 3, 7, 10, 13, 17, 22, 27, 32, 38, 39}},
    };
    for (const auto& kv : small_thm2) {
        int n = kv.first;
        if (static_cast<int>(kv.second.size()) == n && verify_hole_set(kv.second, exact_M(n), 1)) thm2_ok++;
        else fails++;
    }

    #pragma omp parallel for schedule(dynamic, 1)
    for (int k = 2; k <= 302; ++k) {
        vector<int> core = aw_core(k + 1);
        int B = k * (k - 1) / 2;
        if (static_cast<int>(core.size()) != B) { fails++; continue; }

        int max_D = k * (k + 1) + 6;
        vector<int> cnt(max_D + 1, 0), left_b(max_D + 2, 0);

        vector<int> H;
        H.reserve(B + k + 1);
        H.push_back(k);
        for (int g : core) H.push_back(H.back() + g);
        for (int i = 0; i < static_cast<int>(H.size()); ++i) {
            int hi = H[i];
            if (hi + 1 <= max_D) left_b[hi + 1]++;
            for (int j = i + 1; j < static_cast<int>(H.size()); ++j) {
                int d = H[j] - hi;
                if (d > max_D) break;
                cnt[d]++;
            }
        }
        vector<int> left_pref(max_D + 1, 0);
        for (int d = 1; d <= max_D; ++d) left_pref[d] = left_pref[d - 1] + left_b[d];

        for (int t = 0; t < k; ++t) {
            if (t > 0) {
                int h_new = H.back() + (k + 1);
                for (int i = static_cast<int>(H.size()) - 1; i >= 0; --i) {
                    int d = h_new - H[i];
                    if (d > max_D) break;
                    cnt[d]++;
                }
                H.push_back(h_new);
                if (h_new + 1 <= max_D)
                    for (int d = h_new + 1; d <= max_D; ++d) left_pref[d]++;
            }
            int m = static_cast<int>(H.size());
            int n = m + 1;
            int e1 = (t <= k - 2) ? k : (k + 1);
            int M = H.back() + e1;
            if (M != exact_M(n)) { fails++; continue; }

            int D1 = min(M, 2 * m);
            int r_count = 0, ptr = m - 1;
            bool ok1 = true;
            for (int d = 1; d <= D1; ++d) {
                while (ptr >= 0 && M - H[ptr] < d) { r_count++; ptr--; }
                if (cnt[d] + left_pref[d] + r_count > d - 1) { ok1 = false; break; }
            }
            if (!ok1) fails++;
            else thm1_ok++;

            if (k >= 5) {
                int D2 = min(M, 2 * n);
                int x_star = (k % 2 == 0 || t == 0) ? (k - 1) : (t == k - 1 ? M - (k - 1) : M - (k - 2));
                vector<int> extra(D2 + 1, 0);
                if (x_star < H.front()) {
                    for (int i = 0; i < m; ++i) {
                        int d = H[i] - x_star;
                        if (d > D2) break;
                        extra[d]++;
                    }
                } else {
                    for (int i = m - 1; i >= 0; --i) {
                        int d = x_star - H[i];
                        if (d == 0) { ok1 = false; break; }
                        if (d > D2) break;
                        extra[d]++;
                    }
                }
                int rc2 = 0, p2 = m - 1;
                bool ok2 = ok1;
                for (int d = 1; d <= D2 && ok2; ++d) {
                    while (p2 >= 0 && M - H[p2] < d) { rc2++; p2--; }
                    int tot = cnt[d] + left_pref[d] + rc2 + extra[d] + (x_star < d ? 1 : 0) + (M - x_star < d ? 1 : 0);
                    if (tot > d) { ok2 = false; break; }
                }
                if (!ok2) fails++;
                else thm2_ok++;
            }
        }
    }

    double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "Theorem 1 finite integers certified (2 <= n <= 45,754): " << thm1_ok.load() << " / 45753" << endl;
    cout << "Theorem 2 finite integers certified (3 <= n <= 45,754): " << thm2_ok.load() << " / 45752" << endl;
    cout << "Failures: " << fails.load() << " (elapsed: " << fixed << setprecision(3) << sec << " s)" << endl;
    return (fails.load() == 0 && thm1_ok.load() == 45753 && thm2_ok.load() == 45752) ? 0 : 1;
}
