///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        comp_geometry/Circles.h                                             ///
///  Description: Circle-related algorithms                                           ///
///               Minimum Enclosing Circle (Welzl's Algorithm)                        ///
///               Closest Pair of Points (Divide and Conquer)                         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_COMP_GEOMETRY_CIRCLES_H
#define MML_COMP_GEOMETRY_CIRCLES_H

#include <mml/algorithms/CompGeometry/CompGeometryBase.h>
#include <mml/MMLBase.h>
#include <mml/base/Geometry/Geometry2D.h>

#include <algorithm>
#include <numeric>
#include <random>
#include <vector>

namespace MML {
namespace CompGeometry {

	/// @brief Circle-related computational geometry algorithms
	class Circles {
	private:
		// ========================================================================
		// Helper functions for Minimum Enclosing Circle
		// ========================================================================

		static void CircleFrom2Points(const Point2Cartesian& p1, const Point2Cartesian& p2, 
		                              Point2Cartesian& center, Real& radius) {
			center = Point2Cartesian(std::midpoint(p1.X(), p2.X()), std::midpoint(p1.Y(), p2.Y()));
			auto diameter = MML::detail::GeometryDistance2D(p1, p2);
			--diameter.exponent;
			radius = diameter.CheckedValue();
		}

		static bool CircleFrom3Points(const Point2Cartesian& p1, const Point2Cartesian& p2, 
		                              const Point2Cartesian& p3, Point2Cartesian& center, Real& radius) {
			if (!MML::detail::GeometryCircumcenter2D(p1, p2, p3, center))
				return false;
			radius = std::max({MML::detail::GeometryDistance2D(center, p1).CheckedValue(),
				MML::detail::GeometryDistance2D(center, p2).CheckedValue(),
				MML::detail::GeometryDistance2D(center, p3).CheckedValue()});
			return true;
		}

		static bool IsInsideCircle(const Point2Cartesian& p, const Point2Cartesian& center, Real radius) {
			const auto distance = MML::detail::GeometryDistance2D(p, center);
			if (radius == 0)
				return distance.fraction == 0;
			return MML::detail::GeometryBinary::Quotient(distance, MML::detail::GeometryBinary(radius)).Value() <=
				Real{1} + Precision::RoundoffZeroThreshold;
		}

		static void CircleThroughBoundary(const Point2Cartesian& p1, const Point2Cartesian& p2,
		                                  const Point2Cartesian& p3, Point2Cartesian& center, Real& radius) {
			if (CircleFrom3Points(p1, p2, p3, center, radius))
				return;
			const auto [first, last] = std::minmax({p1, p2, p3}, [](const auto& a, const auto& b) {
				return a.X() < b.X() || (a.X() == b.X() && a.Y() < b.Y());
			});
			CircleFrom2Points(first, last, center, radius);
		}

		/// Welzl's algorithm as three nested passes over shuffled points. The recursive form
		/// needs one stack frame per point.
		static void EncloseShuffled(const std::vector<Point2Cartesian>& points, Point2Cartesian& center, Real& radius) {
			center = points[0];
			radius = 0;
			for (std::size_t i = 1; i < points.size(); ++i) {
				if (IsInsideCircle(points[i], center, radius)) continue;
				// points[i] is on the boundary of the circle of the first i + 1 points
				center = points[i];
				radius = 0;
				for (std::size_t j = 0; j < i; ++j) {
					if (IsInsideCircle(points[j], center, radius)) continue;
					CircleFrom2Points(points[i], points[j], center, radius);
					for (std::size_t k = 0; k < j; ++k)
						if (!IsInsideCircle(points[k], center, radius))
							CircleThroughBoundary(points[i], points[j], points[k], center, radius);
				}
			}
		}

		// ========================================================================
		// Helper functions for Closest Pair
		// ========================================================================

		static ClosestPairResult ClosestPairBruteForce(const std::vector<Point2Cartesian>& points, 
		                                               int left, int right) {
			ClosestPairResult best;
			for (int i = left; i < right; i++) {
				for (int j = i + 1; j <= right; j++) {
					Real d = points[i].Dist(points[j]);
					if (d < best.distance)
						best = ClosestPairResult(points[i], points[j], d);
				}
			}
			return best;
		}

		static ClosestPairResult ClosestPairStrip(std::vector<Point2Cartesian>& strip, Real delta) {
			ClosestPairResult best;
			best.distance = delta;

			std::sort(strip.begin(), strip.end(), 
				[](const Point2Cartesian& a, const Point2Cartesian& b) { return a.Y() < b.Y(); });

			int n = static_cast<int>(strip.size());
			for (int i = 0; i < n; i++) {
				for (int j = i + 1; j < n && (strip[j].Y() - strip[i].Y()) < best.distance; j++) {
					Real d = strip[i].Dist(strip[j]);
					if (d < best.distance)
						best = ClosestPairResult(strip[i], strip[j], d);
				}
			}
			return best;
		}

		static ClosestPairResult ClosestPairHelper(std::vector<Point2Cartesian>& pointsX, int left, int right) {
			if (right - left <= 3)
				return ClosestPairBruteForce(pointsX, left, right);

			int mid = (left + right) / 2;
			Point2Cartesian midPoint = pointsX[mid];

			ClosestPairResult leftResult = ClosestPairHelper(pointsX, left, mid);
			ClosestPairResult rightResult = ClosestPairHelper(pointsX, mid + 1, right);

			ClosestPairResult best = (leftResult.distance < rightResult.distance) ? leftResult : rightResult;

			std::vector<Point2Cartesian> strip;
			for (int i = left; i <= right; i++) {
				if (std::abs(pointsX[i].X() - midPoint.X()) < best.distance)
					strip.push_back(pointsX[i]);
			}

			ClosestPairResult stripResult = ClosestPairStrip(strip, best.distance);
			if (stripResult.distance < best.distance)
				best = stripResult;

			return best;
		}

	public:
		// ========================================================================
		// Minimum Enclosing Circle (Welzl's Algorithm)
		// ========================================================================
		// Computes the smallest circle containing all given points.
		// Complexity: Expected O(n) time
		// ========================================================================

		static Circle2D MinimumEnclosingCircle(std::vector<Point2Cartesian> points) {
			if (points.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
				throw ArgumentError("MinimumEnclosingCircle - too many points for integer indices");
			for (const auto& point : points)
				MML::detail::ValidateGeometryCoordinates({point.X(), point.Y()}, "MinimumEnclosingCircle");
			int n = static_cast<int>(points.size());

			if (n == 0)
				return Circle2D(Point2Cartesian(0, 0), 0);
			if (n == 1)
				return Circle2D(points[0], 0);

			std::random_device rd;
			std::mt19937 rng(rd());
			std::shuffle(points.begin(), points.end(), rng);

			Point2Cartesian center;
			Real radius;
			EncloseShuffled(points, center, radius);

			// Enclose the represented points around the rounded center, including boundary roundoff.
			for (const auto& point : points)
				radius = std::max(radius, MML::detail::GeometryDistance2D(point, center).CheckedValue());
			return Circle2D(center, radius);
		}

		static Circle2D MinimumEnclosingCircle(const Polygon2D& polygon) { 
			return MinimumEnclosingCircle(polygon.Vertices()); 
		}

		// ========================================================================
		// Closest Pair of Points - Divide and Conquer
		// ========================================================================
		// Finds the two closest points in a set using divide-and-conquer.
		// Complexity: O(n log n)
		// ========================================================================

		static ClosestPairResult ClosestPair(std::vector<Point2Cartesian> points) {
			int n = static_cast<int>(points.size());
			if (n < 2)
				return ClosestPairResult();

			if (n == 2)
				return ClosestPairResult(points[0], points[1], points[0].Dist(points[1]));

			std::sort(points.begin(), points.end(), 
				[](const Point2Cartesian& a, const Point2Cartesian& b) { return a.X() < b.X(); });

			return ClosestPairHelper(points, 0, n - 1);
		}
	};

} // namespace CompGeometry
} // namespace MML

#endif // MML_COMP_GEOMETRY_CIRCLES_H
