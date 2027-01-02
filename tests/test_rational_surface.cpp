#include <tinynurbs/tinynurbs.h>
#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <cmath>

#include "catch.hpp"

using namespace std;

tinynurbs::RationalSurface3f getHemisphere() {
    tinynurbs::RationalSurface3f srf;
    srf.degree_u = 3;
    srf.degree_v = 3;
    srf.knots_u = {0, 0, 0, 0, 1, 1, 1, 1};
    srf.knots_v = {0, 0, 0, 0, 1, 1, 1, 1};
    // 4x4 grid (tinynurbs::array2) of control points and weights
    // https://www.geometrictools.com/Documentation/NURBSCircleSphere.pdf
    srf.control_points = {4, 4, 
                          {glm::vec3(0, 0, 1), glm::vec3(0, 0, 1), glm::vec3(0, 0, 1), glm::vec3(0, 0, 1),
                           glm::vec3(2, 0, 1), glm::vec3(2, 4, 1),  glm::vec3(-2, 4, 1),  glm::vec3(-2, 0, 1),
                           glm::vec3(2, 0, -1), glm::vec3(2, 4, -1), glm::vec3(-2, 4, -1), glm::vec3(-2, 0, -1),
                           glm::vec3(0, 0, -1), glm::vec3(0, 0, -1), glm::vec3(0, 0, -1), glm::vec3(0, 0, -1)
                          }
                         };
    srf.weights = {4, 4,
                   {1,       1.f/3.f, 1.f/3.f, 1,
                    1.f/3.f, 1.f/9.f, 1.f/9.f, 1.f/3.f,
                    1.f/3.f, 1.f/9.f, 1.f/9.f, 1.f/3.f,
                    1,       1.f/3.f, 1.f/3.f, 1
                   }
                 };
    return srf;
}

TEST_CASE("surfacePoint (rational)", "[surface, rational, evaluate]")
{
    auto srf = getHemisphere();
    glm::vec3 pt1 = tinynurbs::surfacePoint(srf, 0.f, 0.f);
    glm::vec3 pt2 = tinynurbs::surfacePoint(srf, 1.f, 1.f);
    REQUIRE(pt1.x == Approx(0));
    REQUIRE(pt1.y == Approx(0));
    REQUIRE(pt1.z == Approx(1));
    REQUIRE(pt2.x == Approx(0));
    REQUIRE(pt2.y == Approx(0));
    REQUIRE(pt2.z == Approx(-1));
}

TEST_CASE("surfaceTangent (rational)", "[surface, rational, evaluate]")
{
    auto srf = getHemisphere();
    glm::vec3 tgt_u, tgt_v;
    std::tie(tgt_u, tgt_v) = tinynurbs::surfaceTangent(srf, 0.f, 0.f);
    REQUIRE(glm::length(tgt_u) == Approx(1));
    REQUIRE(tgt_u.x == Approx(1));
    REQUIRE(tgt_u.y == Approx(0));
    REQUIRE(tgt_u.z == Approx(0));
    // tgt_v should be a zero vector since the pole of the hemisphere is pinched
    REQUIRE(glm::length(tgt_v) == Approx(0));
    REQUIRE(tgt_v.x == Approx(0));
    REQUIRE(tgt_v.y == Approx(0));
    REQUIRE(tgt_v.z == Approx(0));
}


TEST_CASE("surfaceNormal (rational)", "[surface, rational, evaluate]")
{
    auto srf = getHemisphere();
    glm::vec3 n = tinynurbs::surfaceNormal(srf, 0.5f, 0.5f);
    REQUIRE(glm::length(n) == Approx(1));
    REQUIRE(n.x == Approx(0));
    REQUIRE(n.y == Approx(-1));
    REQUIRE(n.z == Approx(0));

    // Normal is zero vector since the pole is pinched
    n = tinynurbs::surfaceNormal(srf, 0.f, 0.f);
    REQUIRE(glm::length(n) == Approx(0));
    REQUIRE(n.x == Approx(0));
    REQUIRE(n.y == Approx(0));
    REQUIRE(n.z == Approx(0));
}

TEST_CASE("surfaceIsValid (rational)", "[surface, rational, check]")
{
    auto srf = getHemisphere();
    bool is_valid = tinynurbs::surfaceIsValid(srf);
    REQUIRE(is_valid == true);

    srf = getHemisphere();
    srf.degree_u = 5;
    is_valid = tinynurbs::surfaceIsValid(srf);
    REQUIRE(is_valid == false);

    srf = getHemisphere();
    srf.degree_v = 4;
    is_valid = tinynurbs::surfaceIsValid(srf);
    REQUIRE(is_valid == false);
}

TEST_CASE("surfaceInsertKnotU (rational)", "[surface, rational, modify]")
{
    auto srf = getHemisphere();
    unsigned int repeat = 2;

    glm::vec3 pt = tinynurbs::surfacePoint(srf, 0.25f, 0.5f);
    
    size_t n_knots_prev = srf.knots_u.size();
    size_t n_control_points_prev = srf.control_points.rows();

    auto new_srf = tinynurbs::surfaceKnotInsertU(srf, 0.25f, repeat);
    glm::vec3 new_pt = tinynurbs::surfacePoint(new_srf, 0.25f, 0.5f);

    size_t n_knots_curr = new_srf.knots_u.size();
    size_t n_control_points_curr = new_srf.control_points.rows();

    REQUIRE((n_knots_prev + repeat) == n_knots_curr);
    REQUIRE((n_control_points_prev + repeat) == n_control_points_curr);
    REQUIRE(pt.x == Approx(new_pt.x));
    REQUIRE(pt.y == Approx(new_pt.y));
    REQUIRE(pt.z == Approx(new_pt.z));
}

TEST_CASE("surfaceInsertKnotV (rational)", "[surface, rational, modify]")
{
    auto srf = getHemisphere();
    unsigned int repeat = 2;

    glm::vec3 pt = tinynurbs::surfacePoint(srf, 0.25f, 0.5f);
    
    size_t n_knots_prev = srf.knots_v.size();
    size_t n_control_points_prev = srf.control_points.cols();

    auto new_srf = tinynurbs::surfaceKnotInsertV(srf, 0.5f, repeat);
    glm::vec3 new_pt = tinynurbs::surfacePoint(new_srf, 0.25f, 0.5f);

    size_t n_knots_curr = new_srf.knots_v.size();
    size_t n_control_points_curr = new_srf.control_points.cols();

    REQUIRE((n_knots_prev + repeat) == n_knots_curr);
    REQUIRE((n_control_points_prev + repeat) == n_control_points_curr);
    REQUIRE(pt.x == Approx(new_pt.x));
    REQUIRE(pt.y == Approx(new_pt.y));
    REQUIRE(pt.z == Approx(new_pt.z));
}

TEST_CASE("surfaceSplitU (rational)", "[surface, rational, modify]")
{
    auto srf = getHemisphere();
    float u = 0.25f;
    tinynurbs::RationalSurface3f left, right;
    std::tie(left, right) = tinynurbs::surfaceSplitU(srf, u);

    bool is_valid_l = tinynurbs::surfaceIsValid(left);
    bool is_valid_r = tinynurbs::surfaceIsValid(right);

    REQUIRE(is_valid_l == true);
    REQUIRE(is_valid_r == true);

    REQUIRE(left.degree_u == srf.degree_u);
    REQUIRE(right.degree_u == srf.degree_u);
    REQUIRE(left.degree_v == srf.degree_v);
    REQUIRE(right.degree_v == srf.degree_v);

    for (int i = 0; i < left.degree_u + 1; ++i) {
        int d = left.knots_u.size() - (left.degree_u + 1);
        REQUIRE(left.knots_u[d+i] == Approx(u));
    }

    for (int i = 0; i < right.degree_u + 1; ++i) {
        REQUIRE(right.knots_u[i] == Approx(u));
    }

    tinynurbs::surfaceSaveOBJ("left_rational_u.obj", left);
    tinynurbs::surfaceSaveOBJ("right_rational_u.obj", right);

    glm::vec3 pt1 = tinynurbs::surfacePoint(srf, left.knots_u[left.knots_u.size() - 1], 0.f);
    glm::vec3 pt2 = tinynurbs::surfacePoint(srf, right.knots_u[0], 0.f);
    REQUIRE(pt1.x == Approx(pt2.x));
    REQUIRE(pt1.y == Approx(pt2.y));
    REQUIRE(pt1.z == Approx(pt2.z));
}

TEST_CASE("surfaceSplitV (rational)", "[surface, rational, modify]")
{
    auto srf = getHemisphere();
    float v = 0.25f;
    tinynurbs::RationalSurface3f left, right;
    std::tie(left, right) = tinynurbs::surfaceSplitV(srf, v);

    bool is_valid_l = tinynurbs::surfaceIsValid(left);
    bool is_valid_r = tinynurbs::surfaceIsValid(right);

    REQUIRE(is_valid_l == true);
    REQUIRE(is_valid_r == true);

    REQUIRE(left.degree_u == srf.degree_u);
    REQUIRE(right.degree_u == srf.degree_u);
    REQUIRE(left.degree_v == srf.degree_v);
    REQUIRE(right.degree_v == srf.degree_v);

    for (int i = 0; i < left.degree_v + 1; ++i) {
        int d = left.knots_v.size() - (left.degree_v + 1);
        REQUIRE(left.knots_v[d+i] == Approx(v));
    }

    for (int i = 0; i < right.degree_v + 1; ++i) {
        REQUIRE(right.knots_v[i] == Approx(v));
    }

    tinynurbs::surfaceSaveOBJ("left_rational_v.obj", left);
    tinynurbs::surfaceSaveOBJ("right_rational_v.obj", right);

    glm::vec3 pt1 = tinynurbs::surfacePoint(srf, left.knots_v[left.knots_v.size() - 1], 0.f);
    glm::vec3 pt2 = tinynurbs::surfacePoint(srf, right.knots_v[0], 0.f);
    REQUIRE(pt1.x == Approx(pt2.x));
    REQUIRE(pt1.y == Approx(pt2.y));
    REQUIRE(pt1.z == Approx(pt2.z));
}

TEST_CASE("surfaceReadOBJ and surfaceSaveOBJ (rational)", "[surface, obj]")
{
    auto srf = getHemisphere();
    
    tinynurbs::surfaceSaveOBJ("surface_rational.obj", srf);
    auto read_srf = tinynurbs::surfaceReadOBJ<float>("surface_rational.obj");
    
    REQUIRE(srf.degree_u == read_srf.degree_u);
    REQUIRE(srf.degree_v == read_srf.degree_v);
    REQUIRE(srf.knots_u.size() == read_srf.knots_u.size());
    for (int i = 0; i < srf.knots_u.size(); ++i) {
        REQUIRE(srf.knots_u[i] == Approx(read_srf.knots_u[i]));
    }
    REQUIRE(srf.knots_v.size() == read_srf.knots_v.size());
    for (int i = 0; i < srf.knots_v.size(); ++i) {
        REQUIRE(srf.knots_v[i] == Approx(read_srf.knots_v[i]));
    }
    REQUIRE(srf.control_points.rows() == read_srf.control_points.rows());
    REQUIRE(srf.control_points.cols() == read_srf.control_points.cols());
    for (int i = 0; i < srf.control_points.rows(); ++i) {
        for (int j = 0; j < srf.control_points.cols(); ++j) {
            REQUIRE(srf.control_points(i, j).x == Approx(read_srf.control_points(i, j).x));
            REQUIRE(srf.control_points(i, j).y == Approx(read_srf.control_points(i, j).y));
            REQUIRE(srf.control_points(i, j).z == Approx(read_srf.control_points(i, j).z));
        }
    }
    REQUIRE(srf.weights.rows() == read_srf.weights.rows());
    REQUIRE(srf.weights.cols() == read_srf.weights.cols());
    for (int i = 0; i < srf.weights.rows(); ++i) {
        for (int j = 0; j < srf.weights.cols(); ++j) {
            REQUIRE(srf.weights(i, j) == Approx(read_srf.weights(i, j)));
        }
    }
}

TEST_CASE("Multi-span and high-degree rational surface evaluation", "[surface, rational, evaluate]")
{
    for (unsigned int deg : {2u, 3u, 15u, 16u})
    {
        const size_t n = deg + 3;
        tinynurbs::RationalSurface3d srf;
        srf.degree_u = deg;
        srf.degree_v = deg;
        srf.knots_u.resize(n + deg + 1, 0.0);
        const size_t n_internal = n - deg - 1;
        for (size_t i = 0; i < n_internal; ++i)
        {
            srf.knots_u[deg + 1 + i] =
                static_cast<double>(i + 1) / static_cast<double>(n_internal + 1);
        }
        for (size_t i = n; i < srf.knots_u.size(); ++i)
        {
            srf.knots_u[i] = 1.0;
        }
        srf.knots_v = srf.knots_u;
        srf.control_points.resize(n, n);
        srf.weights.resize(n, n);
        for (size_t i = 0; i < n; ++i)
        {
            for (size_t j = 0; j < n; ++j)
            {
                const double fi = static_cast<double>(i) / static_cast<double>(n - 1);
                const double fj = static_cast<double>(j) / static_cast<double>(n - 1);
                srf.control_points(i, j) =
                    glm::dvec3(fi * 3.0, fj * 3.0, 0.4 * std::sin(2.5 * fi + fj));
                srf.weights(i, j) = 0.6 + 0.2 * static_cast<double>((i + 2 * j) % 4);
            }
        }

        const tinynurbs::Surface3d nsrf(srf);
        for (double u : {0.0, 0.31, 0.82, 1.0})
        {
            for (double v : {0.0, 0.27, 0.73, 1.0})
            {
                const int su = tinynurbs::findSpan(deg, srf.knots_u, u);
                const int sv = tinynurbs::findSpan(deg, srf.knots_v, v);
                const auto Nu = tinynurbs::bsplineBasis(deg, su, srf.knots_u, u);
                const auto Nv = tinynurbs::bsplineBasis(deg, sv, srf.knots_v, v);

                glm::dvec4 expected_hw(0.0);
                glm::dvec3 expected_nonrat(0.0);
                for (unsigned int l = 0; l <= deg; ++l)
                {
                    glm::dvec4 tmp_hw(0.0);
                    glm::dvec3 tmp_nr(0.0);
                    const size_t col = static_cast<size_t>(sv - static_cast<int>(deg)) + l;
                    for (unsigned int k = 0; k <= deg; ++k)
                    {
                        const size_t row = static_cast<size_t>(su - static_cast<int>(deg)) + k;
                        tmp_nr += Nu[k] * nsrf.control_points(row, col);
                        tmp_hw += Nu[k] * glm::dvec4(srf.control_points(row, col) *
                                                         srf.weights(row, col),
                                                     srf.weights(row, col));
                    }
                    expected_nonrat += Nv[l] * tmp_nr;
                    expected_hw += Nv[l] * tmp_hw;
                }
                const glm::dvec3 expected_rat(expected_hw / expected_hw.w);

                const glm::dvec3 p_nr = tinynurbs::surfacePoint(nsrf, u, v);
                const glm::dvec3 p_r = tinynurbs::surfacePoint(srf, u, v);
                REQUIRE(glm::length(p_nr - expected_nonrat) < 1e-12);
                REQUIRE(glm::length(p_r - expected_rat) < 1e-12);

                const int nd = (deg <= 3) ? 4 : 2;
                const auto d_nr = tinynurbs::surfaceDerivatives(nsrf, nd, u, v);
                const auto d_r = tinynurbs::surfaceDerivatives(srf, nd, u, v);
                REQUIRE(glm::length(d_nr(0, 0) - p_nr) < 1e-12);
                REQUIRE(glm::length(d_r(0, 0) - p_r) < 1e-12);

                glm::dvec3 tu_nr, tv_nr, tu_r, tv_r;
                std::tie(tu_nr, tv_nr) = tinynurbs::surfaceTangent(nsrf, u, v);
                std::tie(tu_r, tv_r) = tinynurbs::surfaceTangent(srf, u, v);
                REQUIRE(glm::length(tu_nr - glm::normalize(d_nr(1, 0))) < 1e-12);
                REQUIRE(glm::length(tv_nr - glm::normalize(d_nr(0, 1))) < 1e-12);
                REQUIRE(glm::length(tu_r - glm::normalize(d_r(1, 0))) < 1e-12);
                REQUIRE(glm::length(tv_r - glm::normalize(d_r(0, 1))) < 1e-12);

                const glm::dvec3 n_nr = tinynurbs::surfaceNormal(nsrf, u, v);
                const glm::dvec3 n_r = tinynurbs::surfaceNormal(srf, u, v);
                REQUIRE(glm::length(n_nr - glm::normalize(glm::cross(d_nr(0, 1), d_nr(1, 0)))) <
                        1e-12);
                REQUIRE(glm::length(n_r - glm::normalize(glm::cross(d_r(0, 1), d_r(1, 0)))) <
                        1e-12);

                if (u == 0.31 && v == 0.27)
                {
                    const double h = 1e-7;
                    const glm::dvec3 fdu =
                        (tinynurbs::surfacePoint(srf, u + h, v) -
                         tinynurbs::surfacePoint(srf, u - h, v)) /
                        (2.0 * h);
                    const glm::dvec3 fdv =
                        (tinynurbs::surfacePoint(srf, u, v + h) -
                         tinynurbs::surfacePoint(srf, u, v - h)) /
                        (2.0 * h);
                    REQUIRE(glm::length(d_r(1, 0) - fdu) < 1e-5);
                    REQUIRE(glm::length(d_r(0, 1) - fdv) < 1e-5);
                }
            }
        }
    }
}
