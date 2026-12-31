///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry3DShapes.h                                                  ///
///  Description: Pure 3D geometric shapes - coordinate-free intrinsic geometry       ///
///               (Sphere, Cylinder, Cone, Frustum, Tetrahedron, Spheroid, Torus)     ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GEOMETRY_3D_SHAPES_H
#define MML_GEOMETRY_3D_SHAPES_H

#include <algorithm>
#include <array>
#include <cmath>

#include <mml/MMLBase.h>
#include <mml/MMLExceptions.h>
#include <mml/base/Geometry/GeometryBase/Geometry2DShapes.h>


namespace MML {

	//=============================================================================
	// 3D PURE GEOMETRIC SHAPES - Coordinate-free intrinsic geometry
	//=============================================================================

	/// @brief Sphere defined by radius (coordinate-free pure geometry)
	/// Note: Named SphereGeom to avoid conflict with Surfaces::Sphere parametric surface.

	class SphereGeom {
	private:
		Real _radius;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Diameter() const { return MML::Real(2.0) * _radius; }

		SphereGeom()
			: _radius(0.0) {}
		explicit SphereGeom(Real radius)
			: _radius(radius) {}

		bool IsValid() const { return _radius > 0; }

		Real Volume() const { return (MML::Real(4.0) / MML::Real(3.0)) * Constants::PI * _radius * _radius * _radius; }
		Real SurfaceArea() const { return MML::Real(4.0) * Constants::PI * _radius * _radius; }

		// Great circle (equator)
		Circle GreatCircle() const { return Circle(_radius); }

		// Spherical cap for given height h
		Real CapArea(Real h) const { return MML::Real(2.0) * Constants::PI * _radius * h; }
		Real CapVolume(Real h) const { return Constants::PI * h * h * (MML::Real(3.0) * _radius - h) / MML::Real(3.0); }

		// Spherical zone (between two parallel planes)
		Real ZoneArea(Real h) const { return MML::Real(2.0) * Constants::PI * _radius * h; }

		static SphereGeom FromVolume(Real vol) { return SphereGeom(cbrt(MML::Real(3.0) * vol / (MML::Real(4.0) * Constants::PI))); }
		static SphereGeom FromSurfaceArea(Real area) { return SphereGeom(sqrt(area / (MML::Real(4.0) * Constants::PI))); }
		static SphereGeom Circumscribed(const Rectangle& rect, Real depth) {
			Real d = sqrt(rect.Width() * rect.Width() + rect.Height() * rect.Height() + depth * depth);
			return SphereGeom(d / MML::Real(2.0));
		}
	};

	/// @brief CylinderSurface defined by radius and height (coordinate-free pure geometry)
	/// Note: Named CylinderGeom to avoid conflict with Surfaces::CylinderSurface parametric surface.

	class CylinderGeom {
	private:
		Real _radius;
		Real _height;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }
		Real Diameter() const { return MML::Real(2.0) * _radius; }

		CylinderGeom()
			: _radius(0.0)
			, _height(0.0) {}
		CylinderGeom(Real radius, Real height)
			: _radius(radius)
			, _height(height) {}

		bool IsValid() const { return _radius > 0 && _height > 0; }

		Real Volume() const { return Constants::PI * _radius * _radius * _height; }

		Real LateralArea() const { return MML::Real(2.0) * Constants::PI * _radius * _height; }
		Real BaseArea() const { return Constants::PI * _radius * _radius; }
		Real SurfaceArea() const { return LateralArea() + MML::Real(2.0) * BaseArea(); }

		Circle Base() const { return Circle(_radius); }

		static CylinderGeom FromVolume(Real volume, Real radius) {
			Real h = volume / (Constants::PI * radius * radius);
			return CylinderGeom(radius, h);
		}
	};

	/// @brief Cone defined by base radius and height (coordinate-free pure geometry)
	/// Note: Named ConeGeom to avoid conflict with Surfaces::Cone parametric surface.

	class ConeGeom {
	private:
		Real _radius;
		Real _height;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		ConeGeom()
			: _radius(0.0)
			, _height(0.0) {}
		ConeGeom(Real radius, Real height)
			: _radius(radius)
			, _height(height) {}

		bool IsValid() const { return _radius > 0 && _height > 0; }

		Real SlantHeight() const { return sqrt(_radius * _radius + _height * _height); }
		Real Volume() const { return Constants::PI * _radius * _radius * _height / MML::Real(3.0); }

		Real LateralArea() const { return Constants::PI * _radius * SlantHeight(); }
		Real BaseArea() const { return Constants::PI * _radius * _radius; }
		Real SurfaceArea() const { return LateralArea() + BaseArea(); }

		// Half-angle at apex
		Real ApexAngle() const { return atan(_radius / _height); }

		Circle Base() const { return Circle(_radius); }

		static ConeGeom FromSlantHeight(Real radius, Real slant) {
			Real h = sqrt(slant * slant - radius * radius);
			return ConeGeom(radius, h);
		}
	};

	/// @brief Frustum (truncated cone) defined by two radii and height

	class Frustum {
	private:
		Real _r1; // bottom radius
		Real _r2; // top radius
		Real _height;

	public:
		Real BottomRadius() const { return _r1; }
		Real& BottomRadius() { return _r1; }
		Real TopRadius() const { return _r2; }
		Real& TopRadius() { return _r2; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		Frustum()
			: _r1(0.0)
			, _r2(0.0)
			, _height(0.0) {}
		Frustum(Real r1, Real r2, Real height)
			: _r1(r1)
			, _r2(r2)
			, _height(height) {}

		bool IsValid() const { return _r1 > 0 && _r2 > 0 && _height > 0; }

		Real SlantHeight() const {
			Real dr = _r1 - _r2;
			return sqrt(dr * dr + _height * _height);
		}

		Real Volume() const { return Constants::PI * _height * (_r1 * _r1 + _r1 * _r2 + _r2 * _r2) / MML::Real(3.0); }

		Real LateralArea() const { return Constants::PI * (_r1 + _r2) * SlantHeight(); }

		Real SurfaceArea() const { return LateralArea() + Constants::PI * (_r1 * _r1 + _r2 * _r2); }

		Circle BottomBase() const { return Circle(_r1); }
		Circle TopBase() const { return Circle(_r2); }
	};

	/// @brief Tetrahedron defined by six edge lengths (coordinate-free)
	/// Vertices: A, B, C, D
	/// Edges: AB=a, AC=b, AD=c, BC=d, BD=e, CD=f

	class Tetrahedron {
	private:
		Real _ab, _ac, _ad; // edges from vertex A
		Real _bc, _bd, _cd; // edges opposite to edges from A

	public:
		Real AB() const { return _ab; }
		Real& AB() { return _ab; }
		Real AC() const { return _ac; }
		Real& AC() { return _ac; }
		Real AD() const { return _ad; }
		Real& AD() { return _ad; }
		Real BC() const { return _bc; }
		Real& BC() { return _bc; }
		Real BD() const { return _bd; }
		Real& BD() { return _bd; }
		Real CD() const { return _cd; }
		Real& CD() { return _cd; }

		Tetrahedron()
			: _ab(0)
			, _ac(0)
			, _ad(0)
			, _bc(0)
			, _bd(0)
			, _cd(0) {}
		Tetrahedron(Real ab, Real ac, Real ad, Real bc, Real bd, Real cd)
			: _ab(ab)
			, _ac(ac)
			, _ad(ad)
			, _bc(bc)
			, _bd(bd)
			, _cd(cd) {}

		// Regular tetrahedron (all edges equal)
		static Tetrahedron Regular(Real edge) { return Tetrahedron(edge, edge, edge, edge, edge, edge); }

		bool IsRegular(Real eps = Precision::ShapePropertyTolerance) const {
			return std::ranges::all_of(std::array{_ac, _ad, _bc, _bd, _cd}, [&](Real edge) {
				return detail::GeometryLengthsEqual(_ab, edge, _ab, eps);
			});
		}

		/// @brief Volume from the Gram determinant of AB, AC and AD (equivalent to Cayley-Menger).
		/// @throws GeometryError for nonfinite, negative or nonrealizable edges, or volume overflow.
		/// @note Realizable degenerate tetrahedra have zero volume; roundoff-sized negative determinants are clamped to zero.
		Real Volume() const {
			Real scale = 0;
			for (Real edge : {_ab, _ac, _ad, _bc, _bd, _cd}) {
				if (!std::isfinite(edge) || edge < 0)
					throw GeometryError("Tetrahedron::Volume - edges must be finite and nonnegative");
				scale = std::max(scale, edge);
			}
			if (scale == 0)
				return 0;

			const Real a = _ab / scale, b = _ac / scale, c = _ad / scale;
			const Real d = _bc / scale, e = _bd / scale, f = _cd / scale;
			const auto validFace = [](Real x, Real y, Real z) {
				return x + y >= z - Precision::RoundoffZeroThreshold &&
					   x + z >= y - Precision::RoundoffZeroThreshold &&
					   y + z >= x - Precision::RoundoffZeroThreshold;
			};
			if (!validFace(a, b, d) || !validFace(a, c, e) || !validFace(b, c, f) || !validFace(d, e, f))
				throw GeometryError("Tetrahedron::Volume - edges violate a face triangle inequality");

			const Real a2 = a * a, b2 = b * b, c2 = c * c;
			const Real g01 = (a2 + b2 - d * d) / 2;
			const Real g02 = (a2 + c2 - e * e) / 2;
			const Real g12 = (b2 + c2 - f * f) / 2;
			const Real determinant = a2 * (b2 * c2 - g12 * g12)
				- g01 * (g01 * c2 - g02 * g12) + g02 * (g01 * g12 - g02 * b2);
			if (determinant < -Precision::RoundoffZeroThreshold)
				throw GeometryError("Tetrahedron::Volume - edges do not define a realizable tetrahedron");

			Real volume = std::sqrt(std::max(Real(0), determinant)) / 6;
			volume *= scale;
			volume *= scale;
			volume *= scale;
			if (!std::isfinite(volume))
				throw GeometryError("Tetrahedron::Volume - volume is not representable");
			return volume;
		}

		// Surface area (sum of four triangular faces)
		Real SurfaceArea() const {
			Triangle abc(_ab, _ac, _bc); // face ABC
			Triangle abd(_ab, _ad, _bd); // face ABD
			Triangle acd(_ac, _ad, _cd); // face ACD
			Triangle bcd(_bc, _bd, _cd); // face BCD
			return abc.Area() + abd.Area() + acd.Area() + bcd.Area();
		}

		// The four faces as triangles
		Triangle FaceABC() const { return Triangle(_ab, _ac, _bc); }
		Triangle FaceABD() const { return Triangle(_ab, _ad, _bd); }
		Triangle FaceACD() const { return Triangle(_ac, _ad, _cd); }
		Triangle FaceBCD() const { return Triangle(_bc, _bd, _cd); }

		// Inscribed and circumscribed sphere
		Real Inradius() const { return MML::Real(3.0) * Volume() / SurfaceArea(); }

		Real Circumradius() const {
			// The products of opposite edges are the sides of a triangle with the area 6 V R
			const Real volume = Volume();
			if (volume == 0)
				throw GeometryError("Tetrahedron::Circumradius - the vertices are coplanar");
			const Real scale = std::max({_ab, _ac, _ad, _bc, _bd, _cd});
			const Real area = detail::GeometryTriangleArea((_ab / scale) * (_cd / scale), (_ac / scale) * (_bd / scale),
				(_ad / scale) * (_bc / scale));
			return scale * area / (6 * (volume / scale / scale / scale));
		}
	};

	/// @brief Spheroid (ellipsoid of revolution) - oblate or prolate

	class Spheroid {
	private:
		Real _equatorial; // equatorial radius (a)
		Real _polar;	  // polar radius (c)

	public:
		Real EquatorialRadius() const { return _equatorial; }
		Real& EquatorialRadius() { return _equatorial; }
		Real PolarRadius() const { return _polar; }
		Real& PolarRadius() { return _polar; }

		Spheroid()
			: _equatorial(0.0)
			, _polar(0.0) {}
		Spheroid(Real equatorial, Real polar)
			: _equatorial(equatorial)
			, _polar(polar) {}

		bool IsValid() const { return _equatorial > 0 && _polar > 0; }
		bool IsSphere(Real eps = Precision::ShapePropertyTolerance) const { return detail::GeometryLengthsEqual(_equatorial, _polar, std::max(_equatorial, _polar), eps); }
		bool IsOblate() const { return _equatorial > _polar; }	// flattened at poles (like Earth)
		bool IsProlate() const { return _polar > _equatorial; } // elongated at poles

		Real Volume() const { return (MML::Real(4.0) / MML::Real(3.0)) * Constants::PI * _equatorial * _equatorial * _polar; }

		// Flattening f = (a - c) / a
		Real Flattening() const { return (_equatorial - _polar) / _equatorial; }

		// Eccentricity
		Real Eccentricity() const {
			const Real longer = std::max(_equatorial, _polar), shorter = std::min(_equatorial, _polar);
			return longer == 0 ? Real(0) : std::sqrt((longer - shorter) / longer * (1 + shorter / longer));
		}

		// Surface area (exact formula involves elliptic integrals, using approximation)
		Real SurfaceArea() const {
			if (_equatorial == _polar)
				return MML::Real(4.0) * Constants::PI * _equatorial * _equatorial;

			Real a = _equatorial, c = _polar;
			if (IsOblate()) {
				Real e = Eccentricity();
				return MML::Real(2.0) * Constants::PI * a * a * (MML::Real(1.0) + (MML::Real(1.0) - e * e) / e * atanh(e));
			} else // Prolate
			{
				Real e = Eccentricity();
				return MML::Real(2.0) * Constants::PI * a * a * (MML::Real(1.0) + c / (a * e) * asin(e));
			}
		}

		static Spheroid Earth() {
			// WGS84 ellipsoid
			return Spheroid(MML::Real(6378137.0), MML::Real(6356752.3142));
		}
	};

	/// @brief Torus defined by major and minor radii (coordinate-free pure geometry)
	/// Note: Named TorusGeom to avoid conflict with Surfaces::Torus parametric surface.

	class TorusGeom {
	private:
		Real _majorRadius; // major radius (center of tube to center of torus)
		Real _minorRadius; // minor radius (radius of tube)

	public:
		Real MajorRadius() const { return _majorRadius; }
		Real& MajorRadius() { return _majorRadius; }
		Real MinorRadius() const { return _minorRadius; }
		Real& MinorRadius() { return _minorRadius; }

		TorusGeom()
			: _majorRadius(0.0)
			, _minorRadius(0.0) {}
		TorusGeom(Real major, Real minor)
			: _majorRadius(major)
			, _minorRadius(minor) {}

		bool IsValid() const { return _majorRadius > 0 && _minorRadius > 0; }
		bool IsRingTorus() const { return _majorRadius > _minorRadius; }	// donut shape, hole in middle
		bool IsHornTorus() const { return _majorRadius == _minorRadius; }	// tangent to axis
		bool IsSpindleTorus() const { return _majorRadius < _minorRadius; } // self-intersecting

		Real Volume() const { return MML::Real(2.0) * Constants::PI * Constants::PI * _majorRadius * _minorRadius * _minorRadius; }
		Real SurfaceArea() const { return MML::Real(4.0) * Constants::PI * Constants::PI * _majorRadius * _minorRadius; }

		// Inner and outer radii (for ring torus)
		Real InnerRadius() const { return _majorRadius - _minorRadius; }
		Real OuterRadius() const { return _majorRadius + _minorRadius; }

		// Cross-section
		Circle TubeCrossSection() const { return Circle(_minorRadius); }
	};

} // namespace MML
#endif
