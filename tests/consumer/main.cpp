#include <tinynurbs/tinynurbs.h>

int main()
{
    tinynurbs::Curve3d curve(1, {0, 0, 1, 1}, {{0, 0, 0}, {1, 0, 0}});
    return tinynurbs::curvePoint(curve, 0.5).x == 0.5 ? 0 : 1;
}
