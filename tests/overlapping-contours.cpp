#include <cmath>
#include <cstdio>
#include "msdfgen.h"
#include "core/ShapeDistanceFinder.h"

using namespace msdfgen;

static void rectangle(Shape &shape, double l, double b, double r, double t) {
    Contour &c = shape.addContour();
    c.addEdge(EdgeHolder(Point2(l, b), Point2(r, b)));
    c.addEdge(EdgeHolder(Point2(r, b), Point2(r, t)));
    c.addEdge(EdgeHolder(Point2(r, t), Point2(l, t)));
    c.addEdge(EdgeHolder(Point2(l, t), Point2(l, b)));
}

static bool check(const Shape &shape, Point2 p, double expected) {
    typedef ShapeDistanceFinder<OverlappingContourCombiner<MultiDistanceSelector> > Finder;
    Finder finder(shape);
    // Exercise both traversal directions and a change of scanline.
    finder.distance(Point2(p.x, p.y-2));
    finder.distance(Point2(p.x+4, p.y));
    MultiDistance msd = finder.distance(p);
    double actual = median(msd.r, msd.g, msd.b);
    double sdf = ShapeDistanceFinder<OverlappingContourCombiner<TrueDistanceSelector> >::oneShotDistance(shape, p);
    double psdf = ShapeDistanceFinder<OverlappingContourCombiner<PerpendicularDistanceSelector> >::oneShotDistance(shape, p);
    MultiAndTrueDistance mtsd = ShapeDistanceFinder<OverlappingContourCombiner<MultiAndTrueDistanceSelector> >::oneShotDistance(shape, p);
    double rgb = median(mtsd.r, mtsd.g, mtsd.b);
    if (fabs(actual-expected) < 1e-9 && fabs(sdf-expected) < 1e-9 && fabs(psdf-expected) < 1e-9 &&
        fabs(rgb-expected) < 1e-9 && fabs(mtsd.a-expected) < 1e-9)
        return true;
    fprintf(stderr, "At (%g, %g) expected %g, got MSDF %g, SDF %g, PSDF %g, MTSDF %g/%g\n",
        p.x, p.y, expected, actual, sdf, psdf, rgb, mtsd.a);
    return false;
}

static bool checkCurvedContours() {
    // Outside the control hull the endpoint also determines the alignment
    // used to break ties with its neighbor. Check both ends and the interior.
    CubicSegment curve(Point2(0, 0), Point2(2, 0), Point2(4, 2), Point2(4, 4));
    double param;
    SignedDistance a = curve.signedDistance(Point2(-3, 1), param);
    if (param != -1.5 || fabs(a.distance+sqrt(10.)) > 1e-12 || fabs(a.dot-3/sqrt(10.)) > 1e-12)
        return false;
    SignedDistance b = curve.signedDistance(Point2(3, 7), param);
    if (param != 2.5 || fabs(b.distance+sqrt(10.)) > 1e-12 || fabs(b.dot-3/sqrt(10.)) > 1e-12)
        return false;
    if (fabs(curve.signedDistance(curve.point(.5), param).distance) > 1e-12 || fabs(param-.5) > 1e-12)
        return false;

    Shape shape;
    Contour &c = shape.addContour();
    c.addEdge(EdgeHolder(curve.clone()));
    c.addEdge(EdgeHolder(Point2(4, 4), Point2(2, 5), Point2(0, 4)));
    c.addEdge(EdgeHolder(Point2(0, 4), Point2(0, 0)));
    rectangle(shape, 2, 2, 6, 3);
    edgeColoringSimple(shape, 3.);
    typedef ShapeDistanceFinder<OverlappingContourCombiner<MultiAndTrueDistanceSelector> > Finder;
    Finder finder(shape);
    // Compare every channel with independent queries as the cache moves
    // across corners, scanline endpoints and the overlap in both directions.
    for (int y = -2; y <= 12; ++y)
        for (int x = -2; x <= 14; ++x) {
            Point2 p(.5*(y%2 ? 12-x : x), .5*y);
            MultiAndTrueDistance actual = finder.distance(p);
            MultiAndTrueDistance expected = Finder::oneShotDistance(shape, p);
            if (actual.r != expected.r || actual.g != expected.g || actual.b != expected.b || actual.a != expected.a) {
                fprintf(stderr, "Cached distance mismatch at (%g, %g)\n", p.x, p.y);
                return false;
            }
        }
    return true;
}

static bool checkSignCorrection() {
    Shape shape;
    rectangle(shape, 0, 0, 3, 8);
    rectangle(shape, 1, 0, 4, 8);
    Bitmap<float, 3> field(4, 8, Y_DOWNWARD);
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 4; ++x) {
            float *pixel = field(x, y);
            pixel[0] = .125f;
            pixel[1] = .25f;
            pixel[2] = .875f;
        }
    // Only one row has an ambiguous sign. Its four neighbors must all be
    // classified before the second pass decides whether to invert it.
    field(2, 1)[1] = .5f;
    distanceSignCorrection(field, shape, Projection(), FILL_NONZERO);
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 4; ++x) {
            const float *pixel = field(x, y);
            if (pixel[0] != .875f || pixel[1] != (x == 2 && y == 1 ? .5f : .75f) || pixel[2] != .125f)
                return false;
        }
    return true;
}

int main() {
    // A small loop at the join reverses the local sign far above the join.
    // The separate stroke lies inside the first contour's bounding box.
    Shape shape;
    Contour &c = shape.addContour();
    const Point2 points[] = { Point2(0, 0), Point2(-4, -1), Point2(-6, 6),
        Point2(-8, -3), Point2(4, -6), Point2(-.125, .125) };
    for (int i = 0; i < 6; ++i)
        c.addEdge(EdgeHolder(points[i], points[(i+1)%6]));
    rectangle(shape, 0, 3, 4, 4.0625);
    shape.normalize();
    edgeColoringSimple(shape, 3.);
    bool passed = checkCurvedContours();
    if (!passed)
        fprintf(stderr, "Curved contour distance check failed\n");
    if (!checkSignCorrection()) {
        fprintf(stderr, "Sign correction failed\n");
        passed = false;
    }
    for (int winding = -1; winding <= 1; winding += 2) {
        passed &= check(shape, Point2(1.5, 4), winding*.0625);
        passed &= check(shape, Point2(1.5, 4.125), -winding*.0625);
        shape.contours[0].reverse();
        shape.contours[1].reverse();
    }

    // A genuine overlap must still hide its internal edges.
    Shape overlap;
    rectangle(overlap, 0, 0, 6, 6);
    rectangle(overlap, 4, 2, 8, 4);
    edgeColoringSimple(overlap, 3.);
    passed &= check(overlap, Point2(5.875, 3), -1);

    // The nearer boundary of an opposite-winding hole must remain visible.
    Shape hole;
    rectangle(hole, 0, 0, 8, 8);
    rectangle(hole, 2, 2, 6, 6);
    hole.contours[1].reverse();
    edgeColoringSimple(hole, 3.);
    passed &= check(hole, Point2(1.875, 4), -.125);
    passed &= check(hole, Point2(2.125, 4), .125);

    rectangle(hole, 3, 1, 5, 7);
    edgeColoringSimple(hole, 3.);
    for (int winding = -1; winding <= 1; winding += 2) {
        passed &= check(hole, Point2(3.5, 1.875), winding*.5);
        passed &= check(hole, Point2(3.5, 2), winding*.5);
        passed &= check(hole, Point2(3.5, 2.125), winding*.5);
        passed &= check(hole, Point2(2.875, 4), -winding*.125);
        passed &= check(hole, Point2(3, 4), 0);
        passed &= check(hole, Point2(3.125, 4), winding*.125);
        for (std::size_t index = 0; index < hole.contours.size(); ++index)
            hole.contours[index].reverse();
    }
    rectangle(hole, 3.25, 1, 4, 7);
    edgeColoringSimple(hole, 3.);
    passed &= check(hole, Point2(3.5, 1.875), -.5);
    passed &= check(hole, Point2(3.5, 2.125), -.5);
    return passed ? 0 : 1;
}
