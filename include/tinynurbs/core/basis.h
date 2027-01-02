/**
 * Low-level functions for evaluating B-spline basis functions and their derivatives
 *
 * Use of this source code is governed by a BSD-style license that can be found in
 * the LICENSE file.
 */

#ifndef TINYNURBS_BASIS_H
#define TINYNURBS_BASIS_H

#include "../util/array2.h"
#include "../util/util.h"
#include <algorithm>
#include <vector>

namespace tinynurbs
{

/**
 * Find the span of the given parameter in the knot vector.
 * @param[in] degree Degree of the curve.
 * @param[in] knots Knot vector of the curve.
 * @param[in] u Parameter value.
 * @return Span index into the knot vector such that knots[span] <= u < knots[span + 1] in the
 * interior
 */
template <typename T> int findSpan(unsigned int degree, const std::vector<T> &knots, T u)
{
    // index of last control point
    int n = static_cast<int>(knots.size()) - degree - 2;
    assert(n >= 0);

    // For values of u that lies outside the domain
    if (!(u < knots[n + 1]))
    {
        return n;
    }
    if (u <= knots[degree])
    {
        return degree;
    }

    const auto next = std::upper_bound(knots.begin() + degree, knots.begin() + n + 1, u);
    return static_cast<int>(next - knots.begin()) - 1;
}

namespace internal
{

constexpr unsigned int kSmallDegree = 15;

template <typename T>
void bsplineBasisInto(unsigned int deg, int span, const std::vector<T> &knots, T u, T *N)
{
    const T *kptr = knots.data();
    N[0] = T(1.0);

    for (int j = 1; j <= static_cast<int>(deg); j++)
    {
        T saved = T(0.0);
        for (int r = 0; r < j; r++)
        {
            const T k_right = kptr[span + r + 1];
            const T k_left = kptr[span + r + 1 - j];
            const T width = k_right - k_left;
            const T basis = N[r];
            N[r] = saved + ((k_right - u) / width) * basis;
            saved = ((u - k_left) / width) * basis;
        }
        N[j] = saved;
    }
}

template <typename T>
void bsplineDerBasisInto(unsigned int deg, int span, const std::vector<T> &knots, T u, int num_ders,
                         T *ders)
{
    if (num_ders < 0)
    {
        return;
    }

    const size_t stride = static_cast<size_t>(deg) + 1;
    T ndu_stack[(kSmallDegree + 1) * (kSmallDegree + 1)];
    T a_stack[2 * (kSmallDegree + 1)];
    std::vector<T> ndu_heap;
    std::vector<T> a_heap;
    T *ndu = ndu_stack;
    T *a = a_stack;
    if (deg > kSmallDegree)
    {
        ndu_heap.resize(stride * stride);
        a_heap.resize(2 * stride);
        ndu = ndu_heap.data();
        a = a_heap.data();
    }

    const T *kptr = knots.data();
    ndu[0] = T(1.0);

    for (int j = 1; j <= static_cast<int>(deg); j++)
    {
        T saved = T(0.0);
        for (int r = 0; r < j; r++)
        {
            const T k_right = kptr[span + r + 1];
            const T k_left = kptr[span + r + 1 - j];
            // Lower triangle
            const T width = k_right - k_left;
            ndu[static_cast<size_t>(j) * stride + static_cast<size_t>(r)] = width;
            // Upper triangle
            const T basis = ndu[static_cast<size_t>(r) * stride + static_cast<size_t>(j - 1)];
            ndu[static_cast<size_t>(r) * stride + static_cast<size_t>(j)] =
                saved + ((k_right - u) / width) * basis;
            saved = ((u - k_left) / width) * basis;
        }
        ndu[static_cast<size_t>(j) * stride + static_cast<size_t>(j)] = saved;
    }

    for (int j = 0; j <= static_cast<int>(deg); j++)
    {
        ders[static_cast<size_t>(j)] =
            ndu[static_cast<size_t>(j) * stride + static_cast<size_t>(deg)];
    }

    for (int r = 0; r <= static_cast<int>(deg); r++)
    {
        int s1 = 0;
        int s2 = 1;
        a[0] = T(1.0);

        for (int k = 1; k <= num_ders; k++)
        {
            T d = T(0.0);
            int rk = r - k;
            int pk = static_cast<int>(deg) - k;
            int j1 = 0;
            int j2 = 0;
            const size_t s1_off = static_cast<size_t>(s1) * stride;
            const size_t s2_off = static_cast<size_t>(s2) * stride;

            if (r >= k)
            {
                const size_t pk1_row = static_cast<size_t>(pk + 1) * stride;
                a[s2_off] = a[s1_off] / ndu[pk1_row + static_cast<size_t>(rk)];
                d = a[s2_off] * ndu[static_cast<size_t>(rk) * stride + static_cast<size_t>(pk)];
            }

            if (rk >= -1)
            {
                j1 = 1;
            }
            else
            {
                j1 = -rk;
            }

            if (r - 1 <= pk)
            {
                j2 = k - 1;
            }
            else
            {
                j2 = static_cast<int>(deg) - r;
            }

            for (int j = j1; j <= j2; j++)
            {
                const size_t pk1_row = static_cast<size_t>(pk + 1) * stride;
                a[s2_off + static_cast<size_t>(j)] =
                    (a[s1_off + static_cast<size_t>(j)] - a[s1_off + static_cast<size_t>(j - 1)]) /
                    ndu[pk1_row + static_cast<size_t>(rk + j)];
                d += a[s2_off + static_cast<size_t>(j)] *
                     ndu[static_cast<size_t>(rk + j) * stride + static_cast<size_t>(pk)];
            }

            if (r <= pk)
            {
                const size_t pk1_row = static_cast<size_t>(pk + 1) * stride;
                a[s2_off + static_cast<size_t>(k)] =
                    -a[s1_off + static_cast<size_t>(k - 1)] / ndu[pk1_row + static_cast<size_t>(r)];
                d += a[s2_off + static_cast<size_t>(k)] *
                     ndu[static_cast<size_t>(r) * stride + static_cast<size_t>(pk)];
            }

            ders[static_cast<size_t>(k) * stride + static_cast<size_t>(r)] = d;

            int temp = s1;
            s1 = s2;
            s2 = temp;
        }
    }

    T fac = static_cast<T>(deg);
    const int max_scale_k = std::min(num_ders, static_cast<int>(deg));
    for (int k = 1; k <= max_scale_k; k++)
    {
        const size_t row_off = static_cast<size_t>(k) * stride;
        for (int j = 0; j <= static_cast<int>(deg); j++)
        {
            ders[row_off + static_cast<size_t>(j)] *= fac;
        }
        fac *= static_cast<T>(static_cast<int>(deg) - k);
    }
}

} // namespace internal

/**
 * Compute a single B-spline basis function
 * @param[in] i The ith basis function to compute.
 * @param[in] deg Degree of the basis function.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @return The value of the ith basis function at u.
 */
template <typename T> T bsplineOneBasis(int i, unsigned int deg, const std::vector<T> &U, T u)
{
    int m = static_cast<int>(U.size()) - 1;
    // Special case
    if ((i == 0 && u == U[0]) || (i == m - static_cast<int>(deg) - 1 && u == U[m]))
    {
        return 1.0;
    }
    // Local property ensures that basis function is zero outside span
    if (u < U[i] || u >= U[i + deg + 1])
    {
        return 0.0;
    }
    // Initialize zeroth-degree functions
    T N_stack[internal::kSmallDegree + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (deg > internal::kSmallDegree)
    {
        N_heap.resize(deg + 1);
        N = N_heap.data();
    }
    for (int j = 0; j <= static_cast<int>(deg); j++)
    {
        N[j] = (u >= U[i + j] && u < U[i + j + 1]) ? 1.0 : 0.0;
    }
    // Compute triangular table
    for (int k = 1; k <= static_cast<int>(deg); k++)
    {
        T saved = U[i + k] == U[i] ? T(0) : ((u - U[i]) / (U[i + k] - U[i])) * N[0];
        for (int j = 0; j < static_cast<int>(deg) - k + 1; j++)
        {
            T Uleft = U[i + j + 1];
            T Uright = U[i + j + k + 1];
            if (Uright == Uleft)
            {
                N[j] = saved;
                saved = 0.0;
            }
            else
            {
                const T width = Uright - Uleft;
                const T next = N[j + 1];
                N[j] = saved + ((Uright - u) / width) * next;
                saved = ((u - Uleft) / width) * next;
            }
        }
    }
    return N[0];
}

/**
 * Compute all non-zero B-spline basis functions
 * @param[in] deg Degree of the basis function.
 * @param[in] span Index obtained from findSpan() corresponding the u and knots.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @return N Values of (deg+1) non-zero basis functions.
 */
template <typename T>
std::vector<T> bsplineBasis(unsigned int deg, int span, const std::vector<T> &knots, T u)
{
    std::vector<T> N(deg + 1, T(0));
    internal::bsplineBasisInto(deg, span, knots, u, N.data());
    return N;
}

/**
 * Compute all non-zero derivatives of B-spline basis functions
 * @param[in] deg Degree of the basis function.
 * @param[in] span Index obtained from findSpan() corresponding the u and knots.
 * @param[in] knots Knot vector corresponding to the basis functions.
 * @param[in] u Parameter to evaluate the basis functions at.
 * @param[in] num_ders Number of derivatives to compute (num_ders <= deg)
 * @return ders Values of non-zero derivatives of basis functions.
 */
template <typename T>
array2<T> bsplineDerBasis(unsigned int deg, int span, const std::vector<T> &knots, T u,
                          int num_ders)
{
    array2<T> ders(num_ders + 1, deg + 1, T(0));
    internal::bsplineDerBasisInto(deg, span, knots, u, num_ders, &ders[0]);
    return ders;
}

} // namespace tinynurbs

#endif // TINYNURBS_BASIS_H
