#ifndef MML_POLYGON_OPS_H
#define MML_POLYGON_OPS_H

/////////////////////////////////////////////////////////////////////////////////////////
///  @file      PolygonOps.h
///  @brief     Polygon Clipping and Boolean Operations
///  @details   Part of the MML Computational Geometry module
///  @warning   Boolean operations are APPROXIMATE for non-convex polygons!
/////////////////////////////////////////////////////////////////////////////////////////

#include <mml/MMLBase.h>
#include <mml/base/Geometry/Geometry2D.h>
#include <mml/algorithms/CompGeometry/CompGeometryBase.h>
#include <mml/algorithms/CompGeometry/ConvexHull.h>
#include <mml/algorithms/CompGeometry/Intersections.h>

#include <algorithm>
#include <vector>

namespace MML::CompGeometry {

//////////////////////////////////////////////////////////////////////////////////////////
/// @brief Polygon clipping and boolean operations
/// @details Provides Sutherland-Hodgman clipping (exact for convex clip regions)
///          and approximate boolean operations for general polygons.
/// @warning Boolean ops are APPROXIMATE for non-convex polygons! Use Clipper2/CGAL
///          for exact operations on arbitrary polygons.
//////////////////////////////////////////////////////////////////////////////////////////
class PolygonOps {
public:
	// ========================================================================
	// Sutherland-Hodgman Polygon Clipping
	// ========================================================================
	// Clips a subject polygon against a CONVEX clipping polygon.
	// Time complexity: O(n * m) where n = subject vertices, m = clip edges
	// ========================================================================

	/// @brief Clip a polygon against a convex clipping region
	/// @param subject The polygon to clip
	/// @param clipRegion The convex clipping polygon (must be convex!), in either orientation
	/// @return The clipped polygon, or empty polygon if no area is left
	/// @details A non-convex subject that falls apart into pieces is returned as one polygon
	///          with coinciding edges between the pieces; its area is still right.
	static Polygon2D ClipPolygon(const Polygon2D& subject, const Polygon2D& clipRegion) {
		if (subject.NumVertices() < 3 || clipRegion.NumVertices() < 3)
			return Polygon2D();

		const auto corners = CounterClockwise(clipRegion);
		std::vector<Point2Cartesian> output = subject.Vertices();
		for (std::size_t i = 0; i < corners.size() && !output.empty(); i++)
			output = ClipAgainstLine(output, corners[i], corners[(i + 1) % corners.size()], true);
		return HasArea(output) ? Polygon2D(output) : Polygon2D();
	}

	/// @brief Clip polygon to axis-aligned rectangle
	/// @param subject The polygon to clip
	/// @param minX Left boundary
	/// @param minY Bottom boundary
	/// @param maxX Right boundary
	/// @param maxY Top boundary
	/// @return The clipped polygon
	static Polygon2D ClipToRect(const Polygon2D& subject, Real minX, Real minY, Real maxX, Real maxY) {
		// CCW order: bottom-left -> bottom-right -> top-right -> top-left
		Polygon2D rect({
			Point2Cartesian(minX, minY), // bottom-left
			Point2Cartesian(maxX, minY), // bottom-right
			Point2Cartesian(maxX, maxY), // top-right
			Point2Cartesian(minX, maxY)	 // top-left
		});
		return ClipPolygon(subject, rect);
	}

	// ========================================================================
	// Boolean Polygon Operations - Exact for Convex, Otherwise Convex Hull Fallback
	// ========================================================================
	// @warning APPROXIMATE IMPLEMENTATIONS - READ CAREFULLY!
	//
	// These operations are EXACT (up to roundoff of new vertices) only for the
	// cases listed below. Otherwise they use CONVEX HULL APPROXIMATION which may:
	//   - Include regions that should be excluded (intersection)
	//   - Exclude regions that should be included (difference)
	//   - Produce incorrect topology (union)
	//
	// For robust exact boolean operations on general (non-convex) polygons,
	// use a dedicated computational geometry library such as:
	//   - CGAL (Computational Geometry Algorithms Library)
	//   - Clipper/Clipper2 (Angus Johnson's polygon clipping library)
	//   - boost::geometry
	//
	// Current implementation:
	//   - Intersection, one polygon convex: EXACT (Sutherland-Hodgman)
	//   - Union, both polygons convex: EXACT
	//   - Difference A - B, B convex: EXACT
	//   - Non-convex cases: APPROXIMATE (convex hull of relevant points)
	//
	// Time complexity: O((n + k) log n) where k = intersections
	// ========================================================================

	/// @brief Compute approximate intersection of two polygons (A ∩ B)
	/// @warning APPROXIMATE for non-convex polygons! Uses convex hull fallback.
	/// @details If at least one of the polygons is convex, this is EXACT using the
	///          Sutherland-Hodgman algorithm. For two non-convex polygons, returns the
	///          convex hull of intersection points as an APPROXIMATION.
	/// @param polyA First polygon (subject)
	/// @param polyB Second polygon (clip region)
	/// @return Vector of result polygons (usually 0 or 1 for approximate case)
	/// @note For exact boolean ops on non-convex polygons, use Clipper2 or CGAL.
	static std::vector<Polygon2D> PolygonIntersectionApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
		std::vector<Polygon2D> result;

		// Sutherland-Hodgman needs one convex polygon as the clip region; intersection is symmetric
		const bool isConvexB = polyB.IsConvex();
		if (isConvexB || polyA.IsConvex()) {
			Polygon2D clipped = isConvexB ? ClipPolygon(polyA, polyB) : ClipPolygon(polyB, polyA);
			if (clipped.NumVertices() >= 3)
				result.push_back(clipped);
			return result;
		}

		// For general non-convex case, use point-in-polygon tests
		// Build intersection by collecting vertices of A inside B and vice versa
		std::vector<Point2Cartesian> intersectionPts;

		// Add vertices of A that are inside B
		for (int i = 0; i < polyA.NumVertices(); i++) {
			if (polyB.Contains(polyA[i]))
				intersectionPts.push_back(polyA[i]);
		}

		// Add vertices of B that are inside A
		for (int i = 0; i < polyB.NumVertices(); i++) {
			if (polyA.Contains(polyB[i]))
				intersectionPts.push_back(polyB[i]);
		}

		// Add intersection points
		for (int i = 0; i < polyA.NumVertices(); i++) {
			for (int j = 0; j < polyB.NumVertices(); j++) {
				auto isect = Intersections::IntersectSegments(
					polyA[i], polyA[(i + 1) % polyA.NumVertices()], 
					polyB[j], polyB[(j + 1) % polyB.NumVertices()]);
				if (isect.IsPointIntersection())
					intersectionPts.push_back(isect.point);
			}
		}

		if (intersectionPts.size() >= 3) {
			// WARNING: APPROXIMATE - Form convex hull of intersection points
			// This is NOT the true intersection for non-convex polygons!
			Polygon2D hull = ConvexHull2D::Compute(intersectionPts);
			if (hull.NumVertices() >= 3)
				result.push_back(hull);
		}

		return result;
	}

	/// @brief Compute approximate union of two polygons (A ∪ B)
	/// @warning APPROXIMATE for non-convex polygons! Returns their common convex hull.
	/// @details For two convex polygons this is EXACT: one polygon if they overlap, and
	///          both polygons if they have no common area (they can still touch).
	///          For non-convex polygons, this returns the convex hull which
	///          INCLUDES regions that should be excluded (concavities).
	/// @param polyA First polygon
	/// @param polyB Second polygon
	/// @return Vector of result polygons with disjoint interiors
	/// @note For exact boolean ops on non-convex polygons, use Clipper2 or CGAL.
	static std::vector<Polygon2D> PolygonUnionApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
		if (polyA.IsConvex() && polyB.IsConvex())
			return ConvexUnion(polyA, polyB);

		// WARNING: APPROXIMATE - For non-convex case, return convex hull
		// This INCLUDES concave regions that should be excluded!
		// Full non-convex union requires complex boundary tracing (Weiler-Atherton)
		std::vector<Point2Cartesian> allPts = polyA.Vertices();
		allPts.insert(allPts.end(), polyB.Vertices().begin(), polyB.Vertices().end());
		std::vector<Polygon2D> result;
		Polygon2D hull = ConvexHull2D::Compute(allPts);
		if (hull.NumVertices() >= 3)
			result.push_back(hull);

		return result;
	}

	/// @brief Compute approximate difference of two polygons (A - B)
	/// @warning APPROXIMATE for non-convex B! Uses convex hull of exterior points.
	/// @details For a convex B this is EXACT: the result pieces have disjoint interiors
	///          and together cover A - B. A difference with a hole or a concave
	///          corner is therefore cut into several pieces.
	///          For a non-convex B, this finds points of A outside B and intersection
	///          points, then returns their convex hull, which is NOT the true difference.
	/// @param polyA Polygon to subtract from
	/// @param polyB Polygon to subtract
	/// @return Vector of result polygons (may be empty, or approximate)
	/// @note For exact boolean ops on non-convex polygons, use Clipper2 or CGAL.
	static std::vector<Polygon2D> PolygonDifferenceApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
		std::vector<Polygon2D> result;

		// Check if polygons don't overlap
		auto intersection = PolygonIntersectionApprox(polyA, polyB);
		if (intersection.empty()) {
			// No overlap - return A unchanged
			result.push_back(polyA);
			return result;
		}

		if (polyB.IsConvex()) {
			// Cut off what is outside each edge of B in turn; what remains at the end is inside B
			const auto corners = CounterClockwise(polyB);
			std::vector<Point2Cartesian> rest = polyA.Vertices();
			for (std::size_t i = 0; i < corners.size() && !rest.empty(); i++) {
				const auto& start = corners[i];
				const auto& end = corners[(i + 1) % corners.size()];
				if (start.X() == end.X() && start.Y() == end.Y()) continue;
				const auto outside = ClipAgainstLine(rest, start, end, false);
				if (HasArea(outside))
					result.push_back(Polygon2D(outside));
				rest = ClipAgainstLine(rest, start, end, true);
			}
			return result;
		}

		// Collect vertices of A that are outside B
		std::vector<Point2Cartesian> outsidePts;
		for (int i = 0; i < polyA.NumVertices(); i++) {
			if (!polyB.Contains(polyA[i]))
				outsidePts.push_back(polyA[i]);
		}

		// Add intersection points on boundary of A
		for (int i = 0; i < polyA.NumVertices(); i++) {
			for (int j = 0; j < polyB.NumVertices(); j++) {
				auto isect = Intersections::IntersectSegments(
					polyA[i], polyA[(i + 1) % polyA.NumVertices()], 
					polyB[j], polyB[(j + 1) % polyB.NumVertices()]);
				if (isect.IsPointIntersection())
					outsidePts.push_back(isect.point);
			}
		}

		if (outsidePts.size() >= 3) {
			// WARNING: APPROXIMATE - Form polygon from outside points using convex hull
			// Proper difference may result in multiple non-convex polygons!
			Polygon2D hull = ConvexHull2D::Compute(outsidePts);
			if (hull.NumVertices() >= 3)
				result.push_back(hull);
		}

		return result;
	}

private:
	// ========================================================================
	// Helper functions
	// ========================================================================

	using Binary = MML::detail::GeometryBinary;

	static int Orientation(const Point2Cartesian& a, const Point2Cartesian& b, const Point2Cartesian& c) {
		return MML::detail::GeometryOrientation2D::Sign(a, b, c);
	}

	static bool Same(const Point2Cartesian& a, const Point2Cartesian& b) {
		return a.X() == b.X() && a.Y() == b.Y();
	}

	static bool HasArea(const std::vector<Point2Cartesian>& points) {
		for (std::size_t i = 2; i < points.size(); i++)
			if (Orientation(points[0], points[i - 1], points[i]) != 0) return true;
		return false;
	}

	// Vertices in counter-clockwise order; the turn at an extreme vertex decides, exactly
	static std::vector<Point2Cartesian> CounterClockwise(const Polygon2D& polygon) {
		std::vector<Point2Cartesian> points = polygon.Vertices();
		const auto last = std::unique(points.begin(), points.end(), Same);
		points.erase(last, points.end());
		while (points.size() > 1 && Same(points.front(), points.back()))
			points.pop_back();
		const auto extreme = std::min_element(points.begin(), points.end(), [](const auto& a, const auto& b) {
			return a.X() < b.X() || (a.X() == b.X() && a.Y() < b.Y());
		});
		const std::size_t n = points.size(), i = static_cast<std::size_t>(extreme - points.begin());
		if (n >= 3 && Orientation(points[(i + n - 1) % n], points[i], points[(i + 1) % n]) < 0)
			std::reverse(points.begin(), points.end());
		return points;
	}

	// Point where the segment p1->p2 meets a line, from the determinants of its ends with the
	// line, which have opposite signs
	static Point2Cartesian CrossingPoint(const Point2Cartesian& p1, const Point2Cartesian& p2, Binary d1, Binary d2) {
		d1.fraction = std::abs(d1.fraction);
		d2.fraction = std::abs(d2.fraction);
		const Binary sum = Binary::Add(d1, d2);
		const auto interpolate = [&](Real a, Real b) {
			const Real value = Binary::Quotient(
				Binary::SumProducts<2>({Binary(a), Binary(b)}, {d2, d1}), sum).Value();
			return std::clamp(value, std::min(a, b), std::max(a, b));
		};
		return {interpolate(p1.X(), p2.X()), interpolate(p1.Y(), p2.Y())};
	}

	// Part of the polygon on the left (or right) of the infinite line, including the line itself
	static std::vector<Point2Cartesian> ClipAgainstLine(const std::vector<Point2Cartesian>& polygon,
														const Point2Cartesian& lineStart,
														const Point2Cartesian& lineEnd, bool keepLeft) {
		std::vector<Binary> side;
		side.reserve(polygon.size());
		for (const auto& point : polygon) {
			side.push_back(MML::detail::GeometryExact2D::Determinant(lineStart, lineEnd, point));
			if (!keepLeft) side.back().fraction = -side.back().fraction;
		}

		std::vector<Point2Cartesian> output;
		const auto append = [&](const Point2Cartesian& point) {
			if (output.empty() || !Same(output.back(), point)) output.push_back(point);
		};
		for (std::size_t i = 0; i < polygon.size(); i++) {
			const std::size_t next = (i + 1) % polygon.size();
			if (side[i].fraction >= 0)
				append(polygon[i]);
			if ((side[i].fraction < 0 && side[next].fraction > 0) || (side[i].fraction > 0 && side[next].fraction < 0))
				append(CrossingPoint(polygon[i], polygon[next], side[i], side[next]));
		}
		while (output.size() > 1 && Same(output.front(), output.back()))
			output.pop_back();
		return output;
	}

	static bool IsStrictlyInside(const Point2Cartesian& point, const std::vector<Point2Cartesian>& convex) {
		for (std::size_t i = 0; i < convex.size(); i++)
			if (Orientation(convex[i], convex[(i + 1) % convex.size()], point) <= 0) return false;
		return true;
	}

	// Seen from a common interior point, the boundary of the union has one point in every
	// direction. Its vertices are those of each polygon that are not inside the other one, and
	// the crossings of the edges.
	static std::vector<Polygon2D> ConvexUnion(const Polygon2D& polyA, const Polygon2D& polyB) {
		const auto a = CounterClockwise(polyA), b = CounterClockwise(polyB);
		const auto common = ClipPolygon(polyA, polyB).Vertices();
		Real x = 0, y = 0;
		for (const auto& point : common) {
			x += point.X() / static_cast<Real>(common.size());
			y += point.Y() / static_cast<Real>(common.size());
		}
		const Point2Cartesian center(x, y);
		// The common part can also be thinner than the spacing of floating-point numbers
		if (common.empty() || !IsStrictlyInside(center, a) || !IsStrictlyInside(center, b))
			return {polyA, polyB};

		std::vector<Point2Cartesian> points;
		for (const auto& point : a)
			if (!IsStrictlyInside(point, b)) points.push_back(point);
		for (const auto& point : b)
			if (!IsStrictlyInside(point, a)) points.push_back(point);
		for (std::size_t i = 0; i < a.size(); i++) {
			const auto& p1 = a[i];
			const auto& p2 = a[(i + 1) % a.size()];
			for (std::size_t j = 0; j < b.size(); j++) {
				const auto& q1 = b[j];
				const auto& q2 = b[(j + 1) % b.size()];
				if (Orientation(p1, p2, q1) * Orientation(p1, p2, q2) < 0
					&& Orientation(q1, q2, p1) * Orientation(q1, q2, p2) < 0)
					points.push_back(CrossingPoint(p1, p2,
						MML::detail::GeometryExact2D::Determinant(q1, q2, p1),
						MML::detail::GeometryExact2D::Determinant(q1, q2, p2)));
			}
		}

		const auto isUpper = [&](const Point2Cartesian& p) {
			return p.Y() > center.Y() || (p.Y() == center.Y() && p.X() > center.X());
		};
		std::sort(points.begin(), points.end(), [&](const auto& p, const auto& q) {
			const bool upperP = isUpper(p), upperQ = isUpper(q);
			return upperP != upperQ ? upperP : Orientation(center, p, q) > 0;
		});

		std::vector<Point2Cartesian> outline;
		for (std::size_t i = 0; i < points.size(); i++)
			if (outline.empty() || !Same(outline.back(), points[i])) outline.push_back(points[i]);
		while (outline.size() > 1 && Same(outline.front(), outline.back()))
			outline.pop_back();
		return {Polygon2D(outline)};
	}
};

} // namespace MML::CompGeometry

#endif // MML_POLYGON_OPS_H
