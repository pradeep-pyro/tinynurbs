#include <tinynurbs/tinynurbs.h>
#include <glm/glm.hpp>
#include <glm/gtc/constants.hpp>
#include <cmath>

#include "catch.hpp"

using namespace std;

tinynurbs::Curve3f getNonrationalBezierCurve() {
    tinynurbs::Curve3f crv;
    crv.control_points = {glm::vec3(-1, 0, 0),
                          glm::vec3(0, 1, 0),
                          glm::vec3(1, 0, 0)
                         };
    crv.knots = {0, 0, 0, 1, 1, 1};
    crv.degree = 2;
    return crv;
}

TEST_CASE("curvePoint (non-rational)", "[curve, non-rational, evaluate]")
{
    auto crv = getNonrationalBezierCurve();
    glm::vec2 pt1 = tinynurbs::curvePoint(crv, 0.f);
    REQUIRE(pt1.x == Approx(-1));
    REQUIRE(pt1.y == Approx(0));
    glm::vec2 pt2 = tinynurbs::curvePoint(crv, 1.f);
    REQUIRE(pt2.x == Approx(1));
    REQUIRE(pt2.y == Approx(0));
}

TEST_CASE("curveTangent (glm::vec2)", "[curve, non-rational, evaluate]")
{
    auto crv = getNonrationalBezierCurve();
    glm::vec2 tgt1 = tinynurbs::curveTangent(crv, 0.5f);
    REQUIRE(tgt1.x == Approx(1));
    REQUIRE(tgt1.y == Approx(0));
}

TEST_CASE("curveIsValid (non-rational)", "[curve, non-rational, check]")
{
    auto crv = getNonrationalBezierCurve();
    bool is_valid = tinynurbs::curveIsValid(crv);
    REQUIRE(is_valid == true);

    crv = getNonrationalBezierCurve();
    crv.degree = 4;
    is_valid = tinynurbs::curveIsValid(crv);
    REQUIRE(is_valid == false);
}

TEST_CASE("curveKnotMultiplicity (non-rational)", "[knots, check]")
{
    {
        const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0};
        unsigned int knotMult0 = tinynurbs::knotMultiplicity(knots, 0.0);
        REQUIRE(knotMult0 == 3);
        unsigned int knotMult1 = tinynurbs::knotMultiplicity(knots, 1.0);
        REQUIRE(knotMult1 == 2);
    }
    {
        const std::vector<double> knots{0.0, 1.0};
        unsigned int knotMult0 = tinynurbs::knotMultiplicity(knots, 0.0);
        REQUIRE(knotMult0 == 1);
        unsigned int knotMult1 = tinynurbs::knotMultiplicity(knots, 1.0);
        REQUIRE(knotMult1 == 1);
    }
    {
        const std::vector<double> knots{0.0, 0.0001, 0.0002, 1.0, 1.0001};
        unsigned int knotMult0 = tinynurbs::knotMultiplicity(knots, 0.0);
        REQUIRE(knotMult0 == 1);
        unsigned int knotMult1 = tinynurbs::knotMultiplicity(knots, 1.0);
        REQUIRE(knotMult1 == 1);
    }
}

TEST_CASE("curveInsertKnot (non-rational)", "[curve, non-rational, modify]")
{
    auto crv = getNonrationalBezierCurve();
    glm::vec2 pt = tinynurbs::curvePoint(crv, 0.25f);
    
    size_t n_knots_prev = crv.knots.size();
    size_t n_control_points_prev = crv.control_points.size();

    auto new_crv = tinynurbs::curveKnotInsert(crv, 0.25f, 1);
    glm::vec2 new_pt = tinynurbs::curvePoint(new_crv, 0.25f);
    size_t n_knots_curr = new_crv.knots.size();
    size_t n_control_points_curr = new_crv.control_points.size();

    REQUIRE((n_knots_prev + 1) == n_knots_curr);
    REQUIRE((n_control_points_prev + 1) == n_control_points_curr);
    REQUIRE(pt.x == Approx(new_pt.x));
    REQUIRE(pt.y == Approx(new_pt.y));
}

TEST_CASE("curveSplit (non-rational)", "[curve, non-rational, modify]")
{
    auto crv = getNonrationalBezierCurve();
    float u = 0.5f;
    tinynurbs::Curve3f left, right;
    std::tie(left, right) = tinynurbs::curveSplit(crv, u);

    bool is_valid_l = tinynurbs::curveIsValid(left);
    bool is_valid_r = tinynurbs::curveIsValid(right);

    REQUIRE(is_valid_l == true);
    REQUIRE(is_valid_r == true);

    REQUIRE(left.degree == crv.degree);
    REQUIRE(right.degree == crv.degree);

    for (unsigned int i = 0; i < left.degree + 1; ++i) {
        int d = static_cast<int>(left.knots.size()) - (left.degree + 1);
        REQUIRE(left.knots[d+i] == Approx(u));
    }

    for (unsigned int i = 0; i < right.degree + 1; ++i) {
        REQUIRE(right.knots[i] == Approx(u));
    }

    glm::vec2 pt1 = tinynurbs::curvePoint(crv, left.knots[left.knots.size() - 1]);
    glm::vec2 pt2 = tinynurbs::curvePoint(crv, right.knots[0]);
    REQUIRE(pt1.x == Approx(pt2.x));
    REQUIRE(pt1.y == Approx(pt2.y));
}

TEST_CASE("curveReadOBJ and curveSaveOBJ (non-rational)", "[curve, non-rational, obj]")
{
    auto crv = getNonrationalBezierCurve();
    tinynurbs::curveSaveOBJ("curve.obj", crv);
    auto read_crv = tinynurbs::Curve3f(tinynurbs::curveReadOBJ<float>("curve.obj"));
    REQUIRE(crv.degree == read_crv.degree);
    REQUIRE(crv.knots.size() == read_crv.knots.size());
    for (int i = 0; i < crv.knots.size(); ++i) {
        REQUIRE(crv.knots[i] == Approx(read_crv.knots[i]));
    }
    REQUIRE(crv.control_points.size() == read_crv.control_points.size());
    for (int i = 0; i < crv.control_points.size(); ++i) {
        REQUIRE(crv.control_points[i].x == Approx(read_crv.control_points[i].x));
        REQUIRE(crv.control_points[i].y == Approx(read_crv.control_points[i].y));
    }
}
TEST_CASE("Modification distinguishes adjacent floating-point knots", "[curve, modify]")
{
    const tinynurbs::Curve3d curve(1, {0, 0, 0.25, 1, 1},
                                    {{0, 0, 0}, {1, 1, 0}, {2, 0, 0}});
    const double knot = std::nextafter(0.25, 1.0);
    REQUIRE(tinynurbs::knotMultiplicity(curve.knots, knot) == 1);
    const auto inserted = tinynurbs::curveKnotInsert(curve, knot);
    REQUIRE(inserted.knots.size() == curve.knots.size() + 1);
    REQUIRE(inserted.knots[2] == 0.25);
    REQUIRE(inserted.knots[3] == knot);

    const auto pieces = tinynurbs::curveSplit(curve, knot);
    const auto &left = std::get<0>(pieces);
    const auto &right = std::get<1>(pieces);
    REQUIRE(tinynurbs::curveIsValid(left));
    REQUIRE(tinynurbs::curveIsValid(right));
    for (double u : {0.0, 0.125, 0.25, knot, 0.75, 1.0})
    {
        const auto expected = tinynurbs::curvePoint(curve, u);
        REQUIRE(glm::length(tinynurbs::curvePoint(inserted, u) - expected) < 1e-14);
        REQUIRE(glm::length(tinynurbs::curvePoint(u <= knot ? left : right, u) - expected) < 1e-14);
    }
    REQUIRE(glm::length(tinynurbs::curvePoint(left, knot) -
                        tinynurbs::curvePoint(right, knot)) < 1e-14);

    REQUIRE_THROWS_AS(tinynurbs::curveKnotInsert(curve, 0.0), std::invalid_argument);
    REQUIRE_THROWS_AS(tinynurbs::curveSplit(curve, 1.0), std::invalid_argument);
    REQUIRE_THROWS_AS(tinynurbs::curveSplit(curve, -0.1), std::invalid_argument);
    REQUIRE_THROWS_AS(tinynurbs::curveKnotInsert(curve, std::numeric_limits<double>::quiet_NaN()),
                      std::invalid_argument);

    auto discontinuous = curve;
    discontinuous.knots.insert(discontinuous.knots.begin() + 2, 0.25);
    discontinuous.control_points.push_back(glm::dvec3(3, 0, 0));
    REQUIRE(tinynurbs::curveIsValid(discontinuous));
    REQUIRE_THROWS_AS(tinynurbs::curveSplit(discontinuous, 0.25), std::invalid_argument);
}

TEST_CASE("Curve validation rejects invalid knot domains", "[curve, check]")
{
    tinynurbs::RationalCurve3d curve(1, {0, 0, 0.25, 1, 1},
                                    {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, {1, 1, 1});
    REQUIRE(tinynurbs::curveIsValid(curve));
    curve.knots = {0, 0, 1, 0.25, 1};
    REQUIRE_FALSE(tinynurbs::curveIsValid(curve));
    curve.knots = {0, 0, 0, 1, 1};
    REQUIRE_FALSE(tinynurbs::curveIsValid(curve));
    curve.knots = {0, 0, 0.25, 1, std::numeric_limits<double>::infinity()};
    REQUIRE_FALSE(tinynurbs::curveIsValid(curve));
    curve.knots = {0, 0, std::numeric_limits<double>::quiet_NaN(), 1, 1};
    REQUIRE_FALSE(tinynurbs::curveIsValid(curve));
    REQUIRE_FALSE(tinynurbs::curveIsValid(
        tinynurbs::Curve3d(2, {0, 0, 1, 1}, {{0, 0, 0}})));
}

TEST_CASE("Curve OBJ preserves double precision and validates indices", "[curve, obj]")
{
    const double knot = std::nextafter(0.25, 1.0);
    const tinynurbs::RationalCurve3d curve(
        1, {0, 0, 0.25, knot, 1, 1},
        {{0, 0, 0}, {knot, 1, 0}, {2, knot, 0}, {3, 0, 0}}, {1, knot, 1, 1});
    std::stringstream stream;
    stream.precision(3);
    stream.setf(std::ios::fixed, std::ios::floatfield);
    tinynurbs::curveSaveOBJ(stream, curve);
    REQUIRE(stream.precision() == 3);
    REQUIRE((stream.flags() & std::ios::floatfield) == std::ios::fixed);
    const auto restored = tinynurbs::curveReadOBJ<double>(stream);
    REQUIRE(restored.knots == curve.knots);
    REQUIRE(restored.control_points == curve.control_points);
    REQUIRE(restored.weights == curve.weights);

    const std::string prefix = "v 0 0 0\nv 1 0 0\ncstype bspline\ndeg 1\ncurv 0 1 ";
    for (const char *indices : {"1", "1 3", "0 2", "1.5 2", "1 2 2", "-3 -1"})
    {
        std::istringstream invalid(prefix + indices + "\nparm u 0 0 1 1\nend\n");
        REQUIRE_THROWS_AS(tinynurbs::curveReadOBJ<double>(invalid), std::runtime_error);
    }

    std::istringstream relative(prefix + "-2 -1 # relative indices\nparm u 0 0 1 1\nend\n");
    const auto relative_curve = tinynurbs::curveReadOBJ<double>(relative);
    REQUIRE(relative_curve.control_points[1].x == 1.0);
    REQUIRE(relative_curve.weights == std::vector<double>{1, 1});
}

TEST_CASE("Basis evaluation remains finite on a subnormal knot span", "[curve, evaluate]")
{
    const double width = 1e-310;
    const double u = width / 2;
    const tinynurbs::Curve3d curve(1, {0, 0, width, width}, {{0, 0, 0}, {2, 0, 0}});
    REQUIRE(tinynurbs::curveIsValid(curve));
    REQUIRE(tinynurbs::bsplineOneBasis(1, 1, curve.knots, u) == Approx(0.5));
    REQUIRE(tinynurbs::curvePoint(curve, u).x == Approx(1.0));
    REQUIRE(tinynurbs::curveDerivatives(curve, 0, u)[0].x == Approx(1.0));
}

TEST_CASE("Span lookup selects the right-hand span at an interior knot", "[curve, evaluate]")
{
    const std::vector<double> knots{0, 0, 0.5, 0.5, 1, 1};
    REQUIRE(tinynurbs::findSpan(1, knots, std::nextafter(0.5, 0.0)) == 1);
    REQUIRE(tinynurbs::findSpan(1, knots, 0.5) == 3);
}
