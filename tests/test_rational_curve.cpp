#include <tinynurbs/tinynurbs.h>
#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <cmath>

#include "catch.hpp"

using namespace std;

// Unit circle
tinynurbs::RationalCurve3f getCircle() {
    tinynurbs::RationalCurve3f crv;
    crv.control_points = {glm::vec3(1, 0, 0),
                          glm::vec3(1, 1, 0),
                          glm::vec3(0, 1, 0),
                          glm::vec3(-1, 1, 0),
                          glm::vec3(-1, 0, 0),
                          glm::vec3(-1, -1, 0),
                          glm::vec3(0, -1, 0),
                          glm::vec3(1, -1, 0),
                          glm::vec3(1, 0, 0)
                         };
    const float sqrt2_over_2 = std::sqrt(2.f) / 2.f;
    crv.weights = {1, sqrt2_over_2, 1, sqrt2_over_2, 1,
                   sqrt2_over_2, 1, sqrt2_over_2, 1
                  };
    crv.knots = {0, 0, 0,
                 glm::half_pi<float>(), glm::half_pi<float>(),
                 glm::pi<float>(), glm::pi<float>(),
                 3 * glm::half_pi<float>(), 3 * glm::half_pi<float>(),
                 glm::two_pi<float>(), glm::two_pi<float>(), glm::two_pi<float>()
                };
    crv.degree = 2;
    return crv;
}

TEST_CASE("curvePoint (rational)", "[curve, rational, evaluate]")
{
    auto crv = getCircle();
    glm::vec3 pt1 = tinynurbs::curvePoint(crv, 0.f);
    REQUIRE(pt1.x == Approx(1));
    REQUIRE(pt1.y == Approx(0));
    REQUIRE(pt1.z == Approx(0));
    glm::vec3 pt2 = curvePoint(crv, glm::pi<float>());
    REQUIRE(pt2.x == Approx(-1));
    REQUIRE(pt2.y == Approx(0));
    REQUIRE(pt2.z == Approx(0));
}

TEST_CASE("curveTangent (rational)", "[curve, rational, evaluate]")
{
    auto crv = getCircle();
    glm::vec3 tgt1 = tinynurbs::curveTangent(crv, 0.f);
    REQUIRE(tgt1.x == Approx(0));
    REQUIRE(tgt1.y == Approx(1));
    REQUIRE(tgt1.z == Approx(0));
    glm::vec3 tgt2 = tinynurbs::curveTangent(crv, glm::pi<float>());
    REQUIRE(tgt2.x == Approx(0));
    REQUIRE(tgt2.y == Approx(-1));
    REQUIRE(tgt2.z == Approx(0));
}

TEST_CASE("curveIsValid (rational)", "[curve, rational, check]")
{
    auto crv = getCircle();
    bool is_valid = tinynurbs::curveIsValid(crv);
    REQUIRE(is_valid == true);

    crv = getCircle();
    crv.degree = 4;
    is_valid = tinynurbs::curveIsValid(crv);
    REQUIRE(is_valid == false);
}

TEST_CASE("curveInsertKnot (rational)", "[curve, rational, modify]")
{
    auto crv = getCircle();
    glm::vec3 pt = tinynurbs::curvePoint(crv, 0.25f);
    
    size_t n_knots_prev = crv.knots.size();
    size_t n_control_points_prev = crv.control_points.size();

    auto new_crv = tinynurbs::curveKnotInsert(crv, 0.25f, 1);
    glm::vec3 new_pt = tinynurbs::curvePoint(new_crv, 0.25f);
    size_t n_knots_curr = new_crv.knots.size();
    size_t n_control_points_curr = new_crv.control_points.size();

    REQUIRE((n_knots_prev + 1) == n_knots_curr);
    REQUIRE((n_control_points_prev + 1) == n_control_points_curr);
    REQUIRE(pt.x == Approx(new_pt.x));
    REQUIRE(pt.y == Approx(new_pt.y));
    REQUIRE(pt.z == Approx(new_pt.z));
}

TEST_CASE("curveSplit (rational)", "[curve, rational, modify]")
{
    auto crv = getCircle();
    float u = glm::pi<float>();
    tinynurbs::RationalCurve3f left, right;
    std::tie(left, right) = tinynurbs::curveSplit(crv, u);

    bool is_valid_l = tinynurbs::curveIsValid(left);
    bool is_valid_r = tinynurbs::curveIsValid(right);

    REQUIRE(is_valid_l == true);
    REQUIRE(is_valid_r == true);

    REQUIRE(left.degree == crv.degree);
    REQUIRE(right.degree == crv.degree);

    for (int i = 0; i < left.degree + 1; ++i) {
        int d = left.knots.size() - (left.degree + 1);
        REQUIRE(left.knots[d+i] == Approx(u));
    }

    for (int i = 0; i < right.degree + 1; ++i) {
        REQUIRE(right.knots[i] == Approx(u));
    }

    glm::vec3 pt1 = tinynurbs::curvePoint(crv, left.knots[left.knots.size() - 1]);
    glm::vec3 pt2 = tinynurbs::curvePoint(crv, right.knots[0]);
    REQUIRE(pt1.x == Approx(pt2.x));
    REQUIRE(pt1.y == Approx(pt2.y));
    REQUIRE(pt1.z == Approx(pt2.z));
}

TEST_CASE("curveReadOBJ and curveSaveOBJ (rational)", "[curve, rational, obj]")
{
    auto crv = getCircle();
    tinynurbs::curveSaveOBJ("curve.obj", crv);
    auto read_crv = tinynurbs::curveReadOBJ<float>("curve.obj");
    REQUIRE(crv.degree == read_crv.degree);
    REQUIRE(crv.knots.size() == read_crv.knots.size());
    for (int i = 0; i < crv.knots.size(); ++i) {
        REQUIRE(crv.knots[i] == Approx(read_crv.knots[i]));
    }
    REQUIRE(crv.control_points.size() == read_crv.control_points.size());
    for (int i = 0; i < crv.control_points.size(); ++i) {
        REQUIRE(crv.control_points[i].x == Approx(read_crv.control_points[i].x));
        REQUIRE(crv.control_points[i].y == Approx(read_crv.control_points[i].y));
        REQUIRE(crv.control_points[i].z == Approx(read_crv.control_points[i].z));
    }
    REQUIRE(crv.weights.size() == read_crv.weights.size());
    for (int i = 0; i < crv.weights.size(); ++i) {
        REQUIRE(crv.weights[i] == Approx(read_crv.weights[i]));
    }
}

TEST_CASE("Multi-span and high-degree rational curve evaluation", "[curve, rational, evaluate]")
{
    for (unsigned int deg : {2u, 3u, 15u, 16u})
    {
        const size_t n_cp = deg + 6;
        tinynurbs::RationalCurve3d crv;
        crv.degree = deg;
        crv.knots.resize(n_cp + deg + 1, 0.0);
        const size_t n_internal = n_cp - deg - 1;
        for (size_t i = 0; i < n_internal; ++i)
        {
            crv.knots[deg + 1 + i] = static_cast<double>(i + 1) / static_cast<double>(n_internal + 1);
        }
        for (size_t i = n_cp; i < crv.knots.size(); ++i)
        {
            crv.knots[i] = 1.0;
        }
        crv.control_points.resize(n_cp);
        crv.weights.resize(n_cp);
        for (size_t i = 0; i < n_cp; ++i)
        {
            const double t = static_cast<double>(i) / static_cast<double>(n_cp - 1);
            crv.control_points[i] = glm::dvec3(t * 4.0, std::sin(3.0 * t), std::cos(2.0 * t));
            crv.weights[i] = 0.5 + 0.25 * static_cast<double>(i % 4);
        }

        const tinynurbs::Curve3d ncrv(crv);
        for (double u : {0.0, 0.23, 0.5, 0.77, 1.0})
        {
            const int span = tinynurbs::findSpan(deg, crv.knots, u);
            const auto basis = tinynurbs::bsplineBasis(deg, span, crv.knots, u);
            double sum_n = 0.0;
            for (double v : basis)
            {
                sum_n += v;
            }
            REQUIRE(sum_n == Approx(1.0).margin(1e-12));
            REQUIRE(tinynurbs::bsplineOneBasis(span, deg, crv.knots, u) ==
                    Approx(basis[deg]).margin(1e-12));

            // Compare active-span evaluation against full homogeneous linear combination
            glm::dvec4 expected_hw(0.0);
            glm::dvec3 expected_nonrat(0.0);
            for (unsigned int j = 0; j <= deg; ++j)
            {
                const size_t idx = static_cast<size_t>(span - static_cast<int>(deg)) + j;
                expected_nonrat += basis[j] * ncrv.control_points[idx];
                expected_hw += basis[j] * glm::dvec4(crv.control_points[idx] * crv.weights[idx],
                                                     crv.weights[idx]);
            }
            const glm::dvec3 expected_rat(expected_hw / expected_hw.w);

            const glm::dvec3 pt_nonrat = tinynurbs::curvePoint(ncrv, u);
            const glm::dvec3 pt_rat = tinynurbs::curvePoint(crv, u);
            REQUIRE(glm::length(pt_nonrat - expected_nonrat) < 1e-12);
            REQUIRE(glm::length(pt_rat - expected_rat) < 1e-12);

            // Check num_ders > kSmallNumDers (4) and num_ders > deg (for deg = 2, 3)
            const int nd = 4;
            const auto nders = tinynurbs::curveDerivatives(ncrv, nd, u);
            const auto rders = tinynurbs::curveDerivatives(crv, nd, u);
            REQUIRE(nders.size() == static_cast<size_t>(nd + 1));
            REQUIRE(rders.size() == static_cast<size_t>(nd + 1));
            REQUIRE(glm::length(nders[0] - pt_nonrat) < 1e-12);
            REQUIRE(glm::length(rders[0] - pt_rat) < 1e-12);
            if (deg < static_cast<unsigned int>(nd))
            {
                REQUIRE(glm::length(nders[deg + 1]) == 0.0);
            }

            const glm::dvec3 ntgt = tinynurbs::curveTangent(ncrv, u);
            const glm::dvec3 rtgt = tinynurbs::curveTangent(crv, u);
            REQUIRE(glm::length(ntgt - glm::normalize(nders[1])) < 1e-12);
            REQUIRE(glm::length(rtgt - glm::normalize(rders[1])) < 1e-12);

            // Verify first derivative matches finite difference at interior parameter
            if (u == 0.23 || u == 0.77)
            {
                const double h = 1e-7;
                const glm::dvec3 fd =
                    (tinynurbs::curvePoint(crv, u + h) - tinynurbs::curvePoint(crv, u - h)) /
                    (2.0 * h);
                REQUIRE(glm::length(rders[1] - fd) < 1e-5);
            }
        }
    }

    // Check exact k == deg derivative scaling and k > deg zeroing on a quadratic Bezier
    const tinynurbs::Curve3d quad(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                                  {{0.0, 0.0, 0.0}, {1.0, 2.0, 0.0}, {2.0, 0.0, 0.0}});
    const auto qdb = tinynurbs::bsplineDerBasis(2, 2, quad.knots, 0.5, 3);
    REQUIRE(qdb(2, 0) == Approx(2.0));
    REQUIRE(qdb(2, 1) == Approx(-4.0));
    REQUIRE(qdb(2, 2) == Approx(2.0));
    for (size_t j = 0; j < 3; ++j)
    {
        REQUIRE(qdb(3, j) == 0.0);
        REQUIRE_FALSE(std::signbit(qdb(3, j)));
    }
    const auto qders = tinynurbs::curveDerivatives(quad, 3, 0.5);
    REQUIRE(qders[2].x == Approx(0.0).margin(1e-12));
    REQUIRE(qders[2].y == Approx(-8.0));
    REQUIRE(glm::length(qders[3]) == 0.0);
}
