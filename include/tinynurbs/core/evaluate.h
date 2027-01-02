/**
 * Core functionality for evaluating points, derivatives and related
 * quantities on NURBS curves and surfaces.
 *
 * Use of this source code is governed by a BSD-style license that can be found in
 * the LICENSE file.
 */

#ifndef TINYNURBS_EVALUATE_H
#define TINYNURBS_EVALUATE_H

#include "../util/util.h"
#include "basis.h"
#include "curve.h"
#include "glm/glm.hpp"
#include "surface.h"
#include "tinynurbs/util/array2.h"
#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>

namespace tinynurbs
{

/////////////////////////////////////////////////////////////////////

namespace internal
{

constexpr int kSmallNumDers = 3;

template <typename T> glm::vec<3, T> scaleDirection(glm::vec<3, T> vector)
{
    const T scale = std::max({std::abs(vector.x), std::abs(vector.y), std::abs(vector.z)});
    if (scale != T(0))
    {
        vector /= scale;
    }
    return vector;
}

template <typename T> glm::vec<3, T> normalFromTangents(glm::vec<3, T> du, glm::vec<3, T> dv)
{
    const auto scaled_dv = scaleDirection(dv);
    const auto scaled_du = scaleDirection(du);
    const auto normal = scaleDirection(glm::cross(scaled_dv, scaled_du));
    const T length = glm::length(normal);
    return length == T(0) ? normal : normal / length;
}

template <typename T>
glm::vec<3, T> normalFromDerivatives(const array2<glm::vec<3, T>> &derivatives)
{
    return normalFromTangents(derivatives(1, 0), derivatives(0, 1));
}

/**
 * Evaluate point on a nonrational NURBS curve
 * @param[in] degree Degree of the given curve.
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] u Parameter to evaluate the curve at.
 * @return point Resulting point on the curve at parameter u.
 */
template <int dim, typename T>
glm::vec<dim, T> curvePoint(unsigned int degree, const std::vector<T> &knots,
                            const std::vector<glm::vec<dim, T>> &control_points, T u)
{
    // Initialize result to 0s
    glm::vec<dim, T> point(T(0));

    // Find span and corresponding non-zero basis functions
    int span = findSpan(degree, knots, u);
    T N_stack[kSmallDegree + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (degree > kSmallDegree)
    {
        N_heap.resize(degree + 1);
        N = N_heap.data();
    }
    bsplineBasisInto(degree, span, knots, u, N);

    // Compute point
    const size_t base = static_cast<size_t>(span - static_cast<int>(degree));
    for (unsigned int j = 0; j <= degree; j++)
    {
        point += static_cast<T>(N[j]) * control_points[base + j];
    }
    return point;
}

template <int dim, typename T>
void curveDerivativesInto(unsigned int degree, const std::vector<T> &knots,
                          const std::vector<glm::vec<dim, T>> &control_points, int num_ders, T u,
                          glm::vec<dim, T> *curve_ders)
{
    typedef glm::vec<dim, T> tvecn;

    // Assign higher order derivatives to zero
    for (int k = static_cast<int>(degree) + 1; k <= num_ders; k++)
    {
        curve_ders[k] = tvecn(0.0);
    }

    // Find the span and corresponding non-zero basis functions & derivatives
    int span = findSpan(degree, knots, u);
    const size_t stride = static_cast<size_t>(degree) + 1;
    T ders_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    std::vector<T> ders_heap;
    T *ders = ders_stack;
    if (degree > kSmallDegree || num_ders > kSmallNumDers)
    {
        ders_heap.resize(static_cast<size_t>(num_ders + 1) * stride);
        ders = ders_heap.data();
    }
    bsplineDerBasisInto(degree, span, knots, u, num_ders, ders);

    // Compute first num_ders derivatives
    int du = num_ders < static_cast<int>(degree) ? num_ders : static_cast<int>(degree);
    const size_t base = static_cast<size_t>(span - static_cast<int>(degree));
    for (int k = 0; k <= du; k++)
    {
        tvecn acc(0.0);
        const T *ders_k = ders + static_cast<size_t>(k) * stride;
        for (unsigned int j = 0; j <= degree; j++)
        {
            acc += static_cast<T>(ders_k[j]) * control_points[base + j];
        }
        curve_ders[k] = acc;
    }
}

/**
 * Evaluate derivatives of a non-rational NURBS curve
 * @param[in] degree Degree of the curve
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] num_ders Number of times to derivate.
 * @param[in] u Parameter to evaluate the derivatives at.
 * @return curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where 0 <= n <= num_ders.
 */
template <int dim, typename T>
std::vector<glm::vec<dim, T>> curveDerivatives(unsigned int degree, const std::vector<T> &knots,
                                               const std::vector<glm::vec<dim, T>> &control_points,
                                               int num_ders, T u)
{
    std::vector<glm::vec<dim, T>> curve_ders(static_cast<size_t>(num_ders) + 1);
    curveDerivativesInto(degree, knots, control_points, num_ders, u, curve_ders.data());
    return curve_ders;
}

template <typename T>
void rationalCurveDerivativesInto(const RationalCurve<T> &crv, int num_ders, T u,
                                  glm::vec<3, T> *curve_ders)
{
    typedef glm::vec<3, T> tvecn;
    typedef glm::vec<4, T> tvecnp1;

    const unsigned int degree = crv.degree;
    const int span = findSpan(degree, crv.knots, u);
    const size_t stride = static_cast<size_t>(degree) + 1;

    T ders_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    std::vector<T> ders_heap;
    T *ders = ders_stack;
    if (degree > kSmallDegree || num_ders > kSmallNumDers)
    {
        ders_heap.resize(static_cast<size_t>(num_ders + 1) * stride);
        ders = ders_heap.data();
    }
    bsplineDerBasisInto(degree, span, crv.knots, u, num_ders, ders);

    tvecnp1 active_cw_stack[kSmallDegree + 1];
    std::vector<tvecnp1> active_cw_heap;
    tvecnp1 *active_cw = active_cw_stack;
    if (degree > kSmallDegree)
    {
        active_cw_heap.resize(stride);
        active_cw = active_cw_heap.data();
    }
    const size_t base = static_cast<size_t>(span - static_cast<int>(degree));
    for (unsigned int j = 0; j <= degree; j++)
    {
        active_cw[j] =
            util::cartesianToHomogenous(crv.control_points[base + j], crv.weights[base + j]);
    }

    tvecnp1 cwders_stack[kSmallNumDers + 1];
    std::vector<tvecnp1> cwders_heap;
    tvecnp1 *Cwders = cwders_stack;
    if (num_ders > kSmallNumDers)
    {
        cwders_heap.resize(static_cast<size_t>(num_ders) + 1);
        Cwders = cwders_heap.data();
    }

    for (int k = static_cast<int>(degree) + 1; k <= num_ders; k++)
    {
        Cwders[k] = tvecnp1(0.0);
    }

    const int du = num_ders < static_cast<int>(degree) ? num_ders : static_cast<int>(degree);
    for (int k = 0; k <= du; k++)
    {
        tvecnp1 acc(0.0);
        const T *ders_k = ders + static_cast<size_t>(k) * stride;
        for (unsigned int j = 0; j <= degree; j++)
        {
            acc += static_cast<T>(ders_k[j]) * active_cw[j];
        }
        Cwders[k] = acc;
    }

    for (int k = 0; k <= num_ders; k++)
    {
        tvecn v = util::truncateHomogenous(Cwders[k]);
        for (int i = 1; i <= k; i++)
        {
            v -= static_cast<T>(util::binomial(k, i)) * Cwders[i].w * curve_ders[k - i];
        }
        curve_ders[k] = v / Cwders[0].w;
    }
}

/**
 * Evaluate point on a nonrational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2d array.
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return point Resulting point on the surface at (u, v).
 */
template <int dim, typename T>
glm::vec<dim, T> surfacePoint(unsigned int degree_u, unsigned int degree_v,
                              const std::vector<T> &knots_u, const std::vector<T> &knots_v,
                              const array2<glm::vec<dim, T>> &control_points, T u, T v)
{
    // Initialize result to 0s
    glm::vec<dim, T> point(T(0.0));

    // Find span and non-zero basis functions
    int span_u = findSpan(degree_u, knots_u, u);
    int span_v = findSpan(degree_v, knots_v, v);
    T Nu_stack[kSmallDegree + 1];
    T Nv_stack[kSmallDegree + 1];
    std::vector<T> Nu_heap;
    std::vector<T> Nv_heap;
    T *Nu = Nu_stack;
    T *Nv = Nv_stack;
    if (degree_u > kSmallDegree)
    {
        Nu_heap.resize(degree_u + 1);
        Nu = Nu_heap.data();
    }
    if (degree_v > kSmallDegree)
    {
        Nv_heap.resize(degree_v + 1);
        Nv = Nv_heap.data();
    }
    bsplineBasisInto(degree_u, span_u, knots_u, u, Nu);
    bsplineBasisInto(degree_v, span_v, knots_v, v, Nv);

    const size_t u0 = static_cast<size_t>(span_u - static_cast<int>(degree_u));
    const size_t v0 = static_cast<size_t>(span_v - static_cast<int>(degree_v));
    for (unsigned int l = 0; l <= degree_v; l++)
    {
        glm::vec<dim, T> temp(0.0);
        const size_t col = v0 + l;
        for (unsigned int k = 0; k <= degree_u; k++)
        {
            temp += static_cast<T>(Nu[k]) * control_points(u0 + k, col);
        }

        point += static_cast<T>(Nv[l]) * temp;
    }
    return point;
}

template <int dim, typename T>
void surfaceDerivativesInto(unsigned int degree_u, unsigned int degree_v,
                            const std::vector<T> &knots_u, const std::vector<T> &knots_v,
                            const array2<glm::vec<dim, T>> &control_points, unsigned int num_ders,
                            T u, T v, glm::vec<dim, T> *surf_ders)
{
    const size_t out_stride = static_cast<size_t>(num_ders) + 1;
    for (size_t i = 0; i < out_stride * out_stride; ++i)
    {
        surf_ders[i] = glm::vec<dim, T>(0.0);
    }

    // Find span and basis function derivatives
    int span_u = findSpan(degree_u, knots_u, u);
    int span_v = findSpan(degree_v, knots_v, v);
    const size_t stride_u = static_cast<size_t>(degree_u) + 1;
    const size_t stride_v = static_cast<size_t>(degree_v) + 1;

    T ders_u_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    T ders_v_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    std::vector<T> ders_u_heap;
    std::vector<T> ders_v_heap;
    T *ders_u = ders_u_stack;
    T *ders_v = ders_v_stack;
    if (degree_u > kSmallDegree || static_cast<int>(num_ders) > kSmallNumDers)
    {
        ders_u_heap.resize(out_stride * stride_u);
        ders_u = ders_u_heap.data();
    }
    if (degree_v > kSmallDegree || static_cast<int>(num_ders) > kSmallNumDers)
    {
        ders_v_heap.resize(out_stride * stride_v);
        ders_v = ders_v_heap.data();
    }
    bsplineDerBasisInto(degree_u, span_u, knots_u, u, static_cast<int>(num_ders), ders_u);
    bsplineDerBasisInto(degree_v, span_v, knots_v, v, static_cast<int>(num_ders), ders_v);

    // Number of non-zero derivatives is <= degree
    const unsigned int du = std::min(num_ders, degree_u);
    const unsigned int dv = std::min(num_ders, degree_v);

    glm::vec<dim, T> temp_k_stack[kSmallNumDers + 1];
    std::vector<glm::vec<dim, T>> temp_k_heap;
    glm::vec<dim, T> *temp_k = temp_k_stack;
    if (static_cast<int>(du) > kSmallNumDers)
    {
        temp_k_heap.resize(static_cast<size_t>(du) + 1);
        temp_k = temp_k_heap.data();
    }

    const size_t u0 = static_cast<size_t>(span_u - static_cast<int>(degree_u));
    const size_t v0 = static_cast<size_t>(span_v - static_cast<int>(degree_v));

    // Single pass over the active (degree_u + 1) x (degree_v + 1) control points,
    // preserving exact r-inner and s-outer summation order for every (k, l).
    for (unsigned int s = 0; s <= degree_v; s++)
    {
        for (unsigned int k = 0; k <= du; k++)
        {
            temp_k[k] = glm::vec<dim, T>(0.0);
        }
        const size_t col = v0 + s;
        for (unsigned int r = 0; r <= degree_u; r++)
        {
            const glm::vec<dim, T> cp = control_points(u0 + r, col);
            for (unsigned int k = 0; k <= du; k++)
            {
                temp_k[k] += static_cast<T>(ders_u[static_cast<size_t>(k) * stride_u + r]) * cp;
            }
        }
        for (unsigned int k = 0; k <= du; k++)
        {
            const unsigned int dd = std::min(num_ders - k, dv);
            for (unsigned int l = 0; l <= dd; l++)
            {
                surf_ders[static_cast<size_t>(k) * out_stride + l] +=
                    ders_v[static_cast<size_t>(l) * stride_v + s] * temp_k[k];
            }
        }
    }
}

/**
 * Evaluate derivatives on a non-rational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2D array.
 * @param[in] num_ders Number of times to differentiate
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @param[out] surf_ders Derivatives of the surface at (u, v).
 */
template <int dim, typename T>
array2<glm::vec<dim, T>>
surfaceDerivatives(unsigned int degree_u, unsigned int degree_v, const std::vector<T> &knots_u,
                   const std::vector<T> &knots_v, const array2<glm::vec<dim, T>> &control_points,
                   unsigned int num_ders, T u, T v)
{
    array2<glm::vec<dim, T>> surf_ders(num_ders + 1, num_ders + 1, glm::vec<dim, T>(0.0));
    surfaceDerivativesInto(degree_u, degree_v, knots_u, knots_v, control_points, num_ders, u, v,
                           &surf_ders[0]);
    return surf_ders;
}

template <typename T>
void rationalSurfaceDerivativesInto(const RationalSurface<T> &srf, int num_ders, T u, T v,
                                    glm::vec<3, T> *surf_ders)
{
    typedef glm::vec<3, T> tvecn;
    typedef glm::vec<4, T> tvecnp1;

    const unsigned int degree_u = srf.degree_u;
    const unsigned int degree_v = srf.degree_v;
    const unsigned int u_num_ders = static_cast<unsigned int>(num_ders);
    const size_t out_stride = static_cast<size_t>(num_ders) + 1;
    const size_t stride_u = static_cast<size_t>(degree_u) + 1;
    const size_t stride_v = static_cast<size_t>(degree_v) + 1;

    const int span_u = findSpan(degree_u, srf.knots_u, u);
    const int span_v = findSpan(degree_v, srf.knots_v, v);

    T ders_u_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    T ders_v_stack[(kSmallNumDers + 1) * (kSmallDegree + 1)];
    std::vector<T> ders_u_heap;
    std::vector<T> ders_v_heap;
    T *ders_u = ders_u_stack;
    T *ders_v = ders_v_stack;
    if (degree_u > kSmallDegree || num_ders > kSmallNumDers)
    {
        ders_u_heap.resize(out_stride * stride_u);
        ders_u = ders_u_heap.data();
    }
    if (degree_v > kSmallDegree || num_ders > kSmallNumDers)
    {
        ders_v_heap.resize(out_stride * stride_v);
        ders_v = ders_v_heap.data();
    }
    bsplineDerBasisInto(degree_u, span_u, srf.knots_u, u, num_ders, ders_u);
    bsplineDerBasisInto(degree_v, span_v, srf.knots_v, v, num_ders, ders_v);

    tvecnp1 homo_ders_stack[(kSmallNumDers + 1) * (kSmallNumDers + 1)];
    std::vector<tvecnp1> homo_ders_heap;
    tvecnp1 *homo_ders = homo_ders_stack;
    if (num_ders > kSmallNumDers)
    {
        homo_ders_heap.resize(out_stride * out_stride);
        homo_ders = homo_ders_heap.data();
    }
    for (size_t i = 0; i < out_stride * out_stride; ++i)
    {
        homo_ders[i] = tvecnp1(0.0);
    }

    const unsigned int du = std::min(u_num_ders, degree_u);
    const unsigned int dv = std::min(u_num_ders, degree_v);

    tvecnp1 temp_k_stack[kSmallNumDers + 1];
    std::vector<tvecnp1> temp_k_heap;
    tvecnp1 *temp_k = temp_k_stack;
    if (static_cast<int>(du) > kSmallNumDers)
    {
        temp_k_heap.resize(static_cast<size_t>(du) + 1);
        temp_k = temp_k_heap.data();
    }

    const size_t u0 = static_cast<size_t>(span_u - static_cast<int>(degree_u));
    const size_t v0 = static_cast<size_t>(span_v - static_cast<int>(degree_v));

    for (unsigned int s = 0; s <= degree_v; s++)
    {
        for (unsigned int k = 0; k <= du; k++)
        {
            temp_k[k] = tvecnp1(0.0);
        }
        const size_t col = v0 + s;
        for (unsigned int r = 0; r <= degree_u; r++)
        {
            const size_t row = u0 + r;
            const tvecnp1 cw =
                util::cartesianToHomogenous(srf.control_points(row, col), srf.weights(row, col));
            for (unsigned int k = 0; k <= du; k++)
            {
                temp_k[k] += static_cast<T>(ders_u[static_cast<size_t>(k) * stride_u + r]) * cw;
            }
        }
        for (unsigned int k = 0; k <= du; k++)
        {
            const unsigned int dd = std::min(u_num_ders - k, dv);
            for (unsigned int l = 0; l <= dd; l++)
            {
                homo_ders[static_cast<size_t>(k) * out_stride + l] +=
                    ders_v[static_cast<size_t>(l) * stride_v + s] * temp_k[k];
            }
        }
    }

    const T inv_w0 = static_cast<T>(1) / homo_ders[0].w;
    for (int k = 0; k <= num_ders; ++k)
    {
        for (int l = 0; l <= num_ders - k; ++l)
        {
            tvecn der = util::truncateHomogenous(
                homo_ders[static_cast<size_t>(k) * out_stride + static_cast<size_t>(l)]);

            for (int j = 1; j <= l; ++j)
            {
                der -= static_cast<T>(util::binomial(l, j)) * homo_ders[static_cast<size_t>(j)].w *
                       surf_ders[static_cast<size_t>(k) * out_stride + static_cast<size_t>(l - j)];
            }

            for (int i = 1; i <= k; ++i)
            {
                der -= static_cast<T>(util::binomial(k, i)) *
                       homo_ders[static_cast<size_t>(i) * out_stride].w *
                       surf_ders[static_cast<size_t>(k - i) * out_stride + static_cast<size_t>(l)];

                tvecn tmp(static_cast<T>(0.0));
                for (int j = 1; j <= l; ++j)
                {
                    tmp -=
                        static_cast<T>(util::binomial(l, j)) *
                        homo_ders[static_cast<size_t>(i) * out_stride + static_cast<size_t>(j)].w *
                        surf_ders[static_cast<size_t>(k - 1) * out_stride +
                                  static_cast<size_t>(l - j)];
                }

                der -= static_cast<T>(util::binomial(k, i)) * tmp;
            }

            der *= inv_w0;
            surf_ders[static_cast<size_t>(k) * out_stride + static_cast<size_t>(l)] = der;
        }
    }
}

} // namespace internal

/////////////////////////////////////////////////////////////////////

/**
Evaluate point on a nonrational NURBS curve
@param[in] crv Curve object
@param[in] u Parameter to evaluate the curve at.
@return point Resulting point on the curve at parameter u.
*/
template <typename T> glm::vec<3, T> curvePoint(const Curve<T> &crv, T u)
{
    return internal::curvePoint(crv.degree, crv.knots, crv.control_points, u);
}

/**
 * Evaluate point on a rational NURBS curve
 * @param[in] crv RationalCurve object
 * @param[in] u Parameter to evaluate the curve at.
 * @return point Resulting point on the curve.
 */
template <typename T> glm::vec<3, T> curvePoint(const RationalCurve<T> &crv, T u)
{
    typedef glm::vec<4, T> tvecnp1;

    const int span = findSpan(crv.degree, crv.knots, u);
    T N_stack[internal::kSmallDegree + 1];
    std::vector<T> N_heap;
    T *N = N_stack;
    if (crv.degree > internal::kSmallDegree)
    {
        N_heap.resize(crv.degree + 1);
        N = N_heap.data();
    }
    internal::bsplineBasisInto(crv.degree, span, crv.knots, u, N);

    // Compute point using homogeneous coordinates of only the active control points
    tvecnp1 pointw(T(0));
    const size_t base = static_cast<size_t>(span - static_cast<int>(crv.degree));
    for (unsigned int j = 0; j <= crv.degree; j++)
    {
        const tvecnp1 cw =
            util::cartesianToHomogenous(crv.control_points[base + j], crv.weights[base + j]);
        pointw += static_cast<T>(N[j]) * cw;
    }

    // Convert back to cartesian coordinates
    return util::homogenousToCartesian(pointw);
}

/**
 * Evaluate derivatives of a non-rational NURBS curve
 * @param[in] crv Curve object
 * @param[in] num_ders Number of times to derivate.
 * @param[in] u Parameter to evaluate the derivatives at.
 * @return curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where 0 <= n <= num_ders.
 */
template <typename T>
std::vector<glm::vec<3, T>> curveDerivatives(const Curve<T> &crv, int num_ders, T u)
{
    return internal::curveDerivatives(crv.degree, crv.knots, crv.control_points, num_ders, u);
}

/**
 * Evaluate derivatives of a rational NURBS curve
 * @param[in] u Parameter to evaluate the derivatives at.
 * @param[in] knots Knot vector of the curve.
 * @param[in] control_points Control points of the curve.
 * @param[in] weights Weights corresponding to each control point.
 * @param[in] num_ders Number of times to differentiate.
 * @param[inout] curve_ders Derivatives of the curve at u.
 * E.g. curve_ders[n] is the nth derivative at u, where n is between 0 and
 * num_ders-1.
 */
template <typename T>
std::vector<glm::vec<3, T>> curveDerivatives(const RationalCurve<T> &crv, int num_ders, T u)
{
    std::vector<glm::vec<3, T>> curve_ders(static_cast<size_t>(num_ders) + 1);
    internal::rationalCurveDerivativesInto(crv, num_ders, u, curve_ders.data());
    return curve_ders;
}

/**
 * Evaluate the tangent of a B-spline curve
 * @param[in] crv Curve object
 * @return Unit tangent of the curve at u.
 */
template <typename T> glm::vec<3, T> curveTangent(const Curve<T> &crv, T u)
{
    glm::vec<3, T> ders[2];
    internal::curveDerivativesInto(crv.degree, crv.knots, crv.control_points, 1, u, ders);
    glm::vec<3, T> du = ders[1];
    T du_len = glm::length(du);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    return du;
}

/**
 * Evaluate the tangent of a rational B-spline curve
 * @param[in] crv RationalCurve object
 * @return Unit tangent of the curve at u.
 */
template <typename T> glm::vec<3, T> curveTangent(const RationalCurve<T> &crv, T u)
{
    glm::vec<3, T> ders[2];
    internal::rationalCurveDerivativesInto(crv, 1, u, ders);
    glm::vec<3, T> du = ders[1];
    T du_len = glm::length(du);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    return du;
}

/**
 * Evaluate point on a nonrational NURBS surface
 * @param[in] srf Surface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return Resulting point on the surface at (u, v).
 */
template <typename T> glm::vec<3, T> surfacePoint(const Surface<T> &srf, T u, T v)
{
    return internal::surfacePoint(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                  srf.control_points, u, v);
}

/**
 * Evaluate point on a non-rational NURBS surface
 * @param[in] srf RationalSurface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return Resulting point on the surface at (u, v).
 */
template <typename T> glm::vec<3, T> surfacePoint(const RationalSurface<T> &srf, T u, T v)
{
    typedef glm::vec<4, T> tvecnp1;

    const int span_u = findSpan(srf.degree_u, srf.knots_u, u);
    const int span_v = findSpan(srf.degree_v, srf.knots_v, v);
    T Nu_stack[internal::kSmallDegree + 1];
    T Nv_stack[internal::kSmallDegree + 1];
    std::vector<T> Nu_heap;
    std::vector<T> Nv_heap;
    T *Nu = Nu_stack;
    T *Nv = Nv_stack;
    if (srf.degree_u > internal::kSmallDegree)
    {
        Nu_heap.resize(srf.degree_u + 1);
        Nu = Nu_heap.data();
    }
    if (srf.degree_v > internal::kSmallDegree)
    {
        Nv_heap.resize(srf.degree_v + 1);
        Nv = Nv_heap.data();
    }
    internal::bsplineBasisInto(srf.degree_u, span_u, srf.knots_u, u, Nu);
    internal::bsplineBasisInto(srf.degree_v, span_v, srf.knots_v, v, Nv);

    // Compute point using homogeneous coordinates of only the active control points
    tvecnp1 pointw(T(0.0));
    const size_t u0 = static_cast<size_t>(span_u - static_cast<int>(srf.degree_u));
    const size_t v0 = static_cast<size_t>(span_v - static_cast<int>(srf.degree_v));
    for (unsigned int l = 0; l <= srf.degree_v; l++)
    {
        tvecnp1 temp(T(0.0));
        const size_t col = v0 + l;
        for (unsigned int k = 0; k <= srf.degree_u; k++)
        {
            const size_t row = u0 + k;
            const tvecnp1 cw =
                util::cartesianToHomogenous(srf.control_points(row, col), srf.weights(row, col));
            temp += static_cast<T>(Nu[k]) * cw;
        }
        pointw += static_cast<T>(Nv[l]) * temp;
    }

    // Convert back to cartesian coordinates
    return util::homogenousToCartesian(pointw);
}

/**
 * Evaluate derivatives on a non-rational NURBS surface
 * @param[in] degree_u Degree of the given surface in u-direction.
 * @param[in] degree_v Degree of the given surface in v-direction.
 * @param[in] knots_u Knot vector of the surface in u-direction.
 * @param[in] knots_v Knot vector of the surface in v-direction.
 * @param[in] control_points Control points of the surface in a 2D array.
 * @param[in] num_ders Number of times to differentiate
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @return surf_ders Derivatives of the surface at (u, v).
 */
template <typename T>
array2<glm::vec<3, T>> surfaceDerivatives(const Surface<T> &srf, int num_ders, T u, T v)
{
    return internal::surfaceDerivatives(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                        srf.control_points, num_ders, u, v);
}

/**
 * Evaluate derivatives on a rational NURBS surface
 * @param[in] srf RationalSurface object
 * @param[in] u Parameter to evaluate the surface at.
 * @param[in] v Parameter to evaluate the surface at.
 * @param[in] num_ders Number of times to differentiate
 * @return Derivatives on the surface at parameter (u, v).
 */
template <typename T>
array2<glm::vec<3, T>> surfaceDerivatives(const RationalSurface<T> &srf, int num_ders, T u, T v)
{
    array2<glm::vec<3, T>> surf_ders(num_ders + 1, num_ders + 1, glm::vec<3, T>(0.0));
    internal::rationalSurfaceDerivativesInto(srf, num_ders, u, v, &surf_ders[0]);
    return surf_ders;
}

/**
 * Evaluate the two orthogonal tangents of a non-rational surface at the given
 * parameters
 * @param[in] srf Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Tuple with unit tangents along u- and v-directions
 */
template <typename T>
std::tuple<glm::vec<3, T>, glm::vec<3, T>> surfaceTangent(const Surface<T> &srf, T u, T v)
{
    glm::vec<3, T> ptder[4];
    internal::surfaceDerivativesInto(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                     srf.control_points, 1, u, v, ptder);
    glm::vec<3, T> du = ptder[2];
    glm::vec<3, T> dv = ptder[1];
    T du_len = glm::length(du);
    T dv_len = glm::length(dv);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    if (!util::close(dv_len, T(0)))
    {
        dv /= dv_len;
    }
    return std::make_tuple(std::move(du), std::move(dv));
}

/**
 * Evaluate the two orthogonal tangents of a rational surface at the given
 * parameters
 * @param[in] srf Rational Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Tuple with unit tangents along u- and v-directions
 */
template <typename T>
std::tuple<glm::vec<3, T>, glm::vec<3, T>> surfaceTangent(const RationalSurface<T> &srf, T u, T v)
{
    glm::vec<3, T> ptder[4];
    internal::rationalSurfaceDerivativesInto(srf, 1, u, v, ptder);
    glm::vec<3, T> du = ptder[2];
    glm::vec<3, T> dv = ptder[1];
    T du_len = glm::length(du);
    T dv_len = glm::length(dv);
    if (!util::close(du_len, T(0)))
    {
        du /= du_len;
    }
    if (!util::close(dv_len, T(0)))
    {
        dv /= dv_len;
    }
    return std::make_tuple(std::move(du), std::move(dv));
}

/**
 * Evaluate the normal of a non-rational surface at the given parameters
 * @param[in] srf Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Unit normal, or the zero vector for a singular surface point.
 */
template <typename T> glm::vec<3, T> surfaceNormal(const Surface<T> &srf, T u, T v)
{
    glm::vec<3, T> ptder[4];
    internal::surfaceDerivativesInto(srf.degree_u, srf.degree_v, srf.knots_u, srf.knots_v,
                                     srf.control_points, 1, u, v, ptder);
    return internal::normalFromTangents(ptder[2], ptder[1]);
}

/**
 * Evaluate the normal of a rational surface at the given parameters
 * @param[in] srf Rational Surface object
 * @param u Parameter in the u-direction
 * @param v Parameter in the v-direction
 * @return Unit normal, or the zero vector for a singular surface point.
 */
template <typename T> glm::vec<3, T> surfaceNormal(const RationalSurface<T> &srf, T u, T v)
{
    glm::vec<3, T> ptder[4];
    internal::rationalSurfaceDerivativesInto(srf, 1, u, v, ptder);
    return internal::normalFromTangents(ptder[2], ptder[1]);
}

} // namespace tinynurbs

#endif // TINYNURBS_EVALUATE_H
