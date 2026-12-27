
#include "contour-combiners.h"

#include <algorithm>
#include <cfloat>
#include <cstdlib>
#include "arithmetics.hpp"

namespace msdfgen {

static void initDistance(double &distance) {
    distance = -DBL_MAX;
}

static void initDistance(MultiDistance &distance) {
    distance.r = -DBL_MAX;
    distance.g = -DBL_MAX;
    distance.b = -DBL_MAX;
}

static void initDistance(MultiAndTrueDistance &distance) {
    distance.r = -DBL_MAX;
    distance.g = -DBL_MAX;
    distance.b = -DBL_MAX;
    distance.a = -DBL_MAX;
}

static double resolveDistance(double distance) {
    return distance;
}

static double resolveDistance(const MultiDistance &distance) {
    return median(distance.r, distance.g, distance.b);
}

template <class EdgeSelector>
SimpleContourCombiner<EdgeSelector>::SimpleContourCombiner(const Shape &) { }

template <class EdgeSelector>
void SimpleContourCombiner<EdgeSelector>::reset(const Point2 &p) {
    shapeEdgeSelector.reset(p);
}

template <class EdgeSelector>
EdgeSelector &SimpleContourCombiner<EdgeSelector>::edgeSelector(int) {
    return shapeEdgeSelector;
}

template <class EdgeSelector>
typename SimpleContourCombiner<EdgeSelector>::DistanceType SimpleContourCombiner<EdgeSelector>::distance() const {
    return shapeEdgeSelector.distance();
}

template class SimpleContourCombiner<TrueDistanceSelector>;
template class SimpleContourCombiner<PerpendicularDistanceSelector>;
template class SimpleContourCombiner<MultiDistanceSelector>;
template class SimpleContourCombiner<MultiAndTrueDistanceSelector>;

template <class EdgeSelector>
bool OverlappingContourCombiner<EdgeSelector>::ContourInfo::contains(const Point2 &p) const {
    // A local edge normal can point the wrong way near a self-intersection.
    // Check actual containment before letting this contour hide a nearer edge.
    // Distance field generation visits a whole row at a time.
    if (scanlineY != p.y) {
        intersections.clear();
        contour->scanlineIntersections(intersections, p.y);
        scanlineY = p.y;
    }
    int sum = 0;
    for (std::vector<Scanline::Intersection>::const_iterator it = intersections.begin(); it != intersections.end(); ++it)
        if (it->x <= p.x)
            sum += it->direction;
    return sum != 0;
}

template <class EdgeSelector>
bool OverlappingContourCombiner<EdgeSelector>::ContourInfo::contributes(const Point2 &p, double distance) const {
    // A point exactly on an edge need not be inside its half-open scanline.
    return winding && (!distance || (winding*distance > 0 && contains(p)));
}

template <class EdgeSelector>
OverlappingContourCombiner<EdgeSelector>::OverlappingContourCombiner(const Shape &shape) {
    contours.resize(shape.contours.size());
    bool positive = false, negative = false;
    for (std::size_t i = 0; i < contours.size(); ++i) {
        contours[i].contour = &shape.contours[i];
        contours[i].winding = shape.contours[i].winding();
        contours[i].scanlineY = -DBL_MAX;
        positive |= contours[i].winding > 0;
        negative |= contours[i].winding < 0;
    }
    if (positive && negative)
        crossingDistances.resize(contours.size());
    edgeSelectors.resize(shape.contours.size());
}

template <class EdgeSelector>
void OverlappingContourCombiner<EdgeSelector>::reset(const Point2 &p) {
    this->p = p;
    for (typename std::vector<EdgeSelector>::iterator contourEdgeSelector = edgeSelectors.begin(); contourEdgeSelector != edgeSelectors.end(); ++contourEdgeSelector)
        contourEdgeSelector->reset(p);
}

template <class EdgeSelector>
EdgeSelector &OverlappingContourCombiner<EdgeSelector>::edgeSelector(int i) {
    return edgeSelectors[i];
}

template <class EdgeSelector>
typename OverlappingContourCombiner<EdgeSelector>::DistanceType OverlappingContourCombiner<EdgeSelector>::distanceToZeroWinding(int winding) const {
    const int direction = sign(winding);
    int count = 0;
    for (int index = 0; index < (int) contours.size(); ++index) {
        const ContourInfo &info = contours[index];
        double distance = resolveDistance(info.distance);
        bool leavingStroke = info.winding == direction && info.contributes(p, distance);
        bool enteringCounter = info.winding == -direction && direction*distance > 0 && !info.contains(p);
        if (leavingStroke || enteringCounter)
            crossingDistances[count++] = std::make_pair(fabs(distance), index);
    }
    const int rank = std::abs(winding)-1;
    std::nth_element(crossingDistances.begin(), crossingDistances.begin()+rank, crossingDistances.begin()+count);
    return contours[crossingDistances[rank].second].distance;
}

template <class EdgeSelector>
typename OverlappingContourCombiner<EdgeSelector>::DistanceType OverlappingContourCombiner<EdgeSelector>::distance() const {
    int contourCount = (int) edgeSelectors.size();
    if (contourCount == 1)
        return edgeSelectors[0].distance();
    EdgeSelector shapeEdgeSelector;
    EdgeSelector innerEdgeSelector;
    EdgeSelector outerEdgeSelector;
    shapeEdgeSelector.reset(p);
    innerEdgeSelector.reset(p);
    outerEdgeSelector.reset(p);
    int innerCount = 0, outerCount = 0;
    for (int i = 0; i < contourCount; ++i) {
        shapeEdgeSelector.merge(edgeSelectors[i]);
        const ContourInfo &info = contours[i];
        // The winding and boundary passes below query the same point. Resolve
        // each contour's nearest edges only once, including endpoint projections.
        info.distance = edgeSelectors[i].distance();
        if (!info.contributes(p, resolveDistance(info.distance)))
            continue;
        if (info.winding > 0) {
            innerEdgeSelector.merge(edgeSelectors[i]);
            ++innerCount;
        } else {
            outerEdgeSelector.merge(edgeSelectors[i]);
            ++outerCount;
        }
    }

    DistanceType shapeDistance = shapeEdgeSelector.distance();
    if (!innerCount && !outerCount)
        return shapeDistance;
    if (!crossingDistances.empty() && innerCount != outerCount && (innerCount > 1 || outerCount > 1)) {
        DistanceType boundary = distanceToZeroWinding(innerCount-outerCount);
        return resolveDistance(boundary) == resolveDistance(shapeDistance) ? shapeDistance : boundary;
    }
    DistanceType innerDistance = innerEdgeSelector.distance();
    DistanceType outerDistance = outerEdgeSelector.distance();
    double innerScalarDistance = resolveDistance(innerDistance);
    double outerScalarDistance = resolveDistance(outerDistance);
    DistanceType distance;
    initDistance(distance);

    int winding = 0;
    if (innerScalarDistance >= 0 && fabs(innerScalarDistance) <= fabs(outerScalarDistance)) {
        distance = innerDistance;
        winding = 1;
        for (int i = 0; i < contourCount; ++i)
            if (contours[i].winding > 0) {
                const DistanceType &contourDistance = contours[i].distance;
                double d = resolveDistance(contourDistance);
                if (fabs(d) < fabs(outerScalarDistance) && d > resolveDistance(distance) && contours[i].contains(p))
                    distance = contourDistance;
            }
    } else if (outerScalarDistance <= 0 && fabs(outerScalarDistance) < fabs(innerScalarDistance)) {
        distance = outerDistance;
        winding = -1;
        for (int i = 0; i < contourCount; ++i)
            if (contours[i].winding < 0) {
                const DistanceType &contourDistance = contours[i].distance;
                double d = resolveDistance(contourDistance);
                if (fabs(d) < fabs(innerScalarDistance) && d < resolveDistance(distance) && contours[i].contains(p))
                    distance = contourDistance;
            }
    } else
        return shapeDistance;

    for (int i = 0; i < contourCount; ++i)
        if (contours[i].winding != winding) {
            const DistanceType &contourDistance = contours[i].distance;
            if (resolveDistance(contourDistance)*resolveDistance(distance) >= 0 && fabs(resolveDistance(contourDistance)) < fabs(resolveDistance(distance)))
                distance = contourDistance;
        }
    if (resolveDistance(distance) == resolveDistance(shapeDistance))
        distance = shapeDistance;
    return distance;
}

template class OverlappingContourCombiner<TrueDistanceSelector>;
template class OverlappingContourCombiner<PerpendicularDistanceSelector>;
template class OverlappingContourCombiner<MultiDistanceSelector>;
template class OverlappingContourCombiner<MultiAndTrueDistanceSelector>;

}
