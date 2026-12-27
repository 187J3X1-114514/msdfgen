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
    bool passed = true;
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
