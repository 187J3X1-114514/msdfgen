
#pragma once

#include <utility>
#include "Shape.h"
#include "edge-selectors.h"

namespace msdfgen {

/// Simply selects the nearest contour.
template <class EdgeSelector>
class SimpleContourCombiner {

public:
    typedef EdgeSelector EdgeSelectorType;
    typedef typename EdgeSelector::DistanceType DistanceType;

    explicit SimpleContourCombiner(const Shape &shape);
    void reset(const Point2 &p);
    EdgeSelector &edgeSelector(int i);
    DistanceType distance() const;

private:
    EdgeSelector shapeEdgeSelector;

};

/// Selects the nearest contour that actually forms a border between filled and unfilled area.
template <class EdgeSelector>
class OverlappingContourCombiner {

public:
    typedef EdgeSelector EdgeSelectorType;
    typedef typename EdgeSelector::DistanceType DistanceType;

    /// The source contours must outlive the combiner.
    explicit OverlappingContourCombiner(const Shape &shape);
    void reset(const Point2 &p);
    EdgeSelector &edgeSelector(int i);
    DistanceType distance() const;

private:
    struct ContourInfo {
        const Contour *contour;
        int winding;
        mutable DistanceType distance;
        mutable double scanlineY;
        mutable std::vector<Scanline::Intersection> intersections;

        bool contains(const Point2 &p) const;
        bool contributes(const Point2 &p, double distance) const;
    };

    Point2 p;
    std::vector<ContourInfo> contours;
    std::vector<EdgeSelector> edgeSelectors;
    mutable std::vector<std::pair<double, int> > crossingDistances;

    DistanceType distanceToZeroWinding(int winding) const;

};

}
