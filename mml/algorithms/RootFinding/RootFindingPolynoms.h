///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        RootFindingPolynoms.h                                               ///
///  Description: Polynomial root finding (Laguerre, Durand-Kerner, companion matrix) ///
///               Real and complex roots for polynomials of any degree                ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_ROOTFINDING_POLYNOMS_H
#define MML_ROOTFINDING_POLYNOMS_H

#include <mml/MMLBase.h>
#include <mml/base/AlgorithmTypes.h>

#include <mml/interfaces/IFunction.h>

#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Polynom.h>

#include <mml/core/Derivation.h>

#include <mml/algorithms/EigenSystemSolvers.h>

#include <algorithm>
#include <array>
#include <initializer_list>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace MML {
  namespace PolynomialRootDetail {
    template<typename Coefficients>
    int NormalizeCoefficients(Coefficients& coefficients) {
      Real largest = 0;
      for (const auto& value : coefficients) {
        if (!std::isfinite(std::real(value)) || !std::isfinite(std::imag(value)))
          throw ArgumentError("Polynomial coefficients must be finite");
        largest = std::max({largest, std::abs(std::real(value)), std::abs(std::imag(value))});
      }
      if (largest == 0) return 0;
      int exponent;
      static_cast<void>(std::frexp(largest, &exponent));
      --exponent;
      const auto normalizeComponent = [exponent](Real value) {
        const Real scaled = std::scalbn(value, -exponent);
        if (!std::isfinite(scaled) || std::scalbn(scaled, exponent) != value)
          throw RootFindingError("Polynomial normalization loses a nonzero coefficient component");
        return scaled;
      };
      for (auto& value : coefficients) {
        using Scalar = typename Coefficients::value_type;
        if constexpr (is_std_complex<Scalar>::value)
          value = Scalar{normalizeComponent(value.real()), normalizeComponent(value.imag())};
        else
          value = normalizeComponent(value);
      }
      return exponent;
    }

    inline void ValidatePolynomial(const PolynomReal& polynomial) {
      if (polynomial.degree() < 0)
        throw ArgumentError("Polynomial must contain coefficients");
      for (int index = 0; index <= polynomial.degree(); ++index)
        if (!std::isfinite(polynomial[index]))
          throw ArgumentError("Polynomial coefficients must be finite");
      if (polynomial.degree() > 0 && polynomial[polynomial.degree()] == 0)
        throw ArgumentError("Polynomial leading coefficient is zero");
    }

    inline std::pair<PolynomReal, int> NormalizePolynomial(const PolynomReal& polynomial) {
      ValidatePolynomial(polynomial);
      std::vector<Real> coefficients(polynomial.degree() + 1);
      for (int index = 0; index <= polynomial.degree(); ++index)
        coefficients[index] = polynomial[index];
      const int exponent = NormalizeCoefficients(coefficients);
      return {PolynomReal(coefficients), exponent};
    }

    inline void RequireFiniteRoots(std::initializer_list<Complex> roots) {
      for (const auto& root : roots)
        if (!std::isfinite(std::abs(root)))
          throw RootFindingError("Polynomial root arithmetic is not representable");
    }

    /// Polynomial in y = x / 2^exponent, with the roots x = 0 taken out.
    /// The iterative finders work on this form, so that their tolerances and
    /// starting points do not depend on the unit of x.
    struct ScaledPolynomial {
      std::vector<Real> coefficients;  ///< ascending powers of y; first and last are nonzero
      int exponent = 0;                ///< the geometric mean of the roots in y is about 1
      int zeroRoots = 0;               ///< multiplicity of the root x = 0
    };

    inline ScaledPolynomial ScaleRoots(const PolynomReal& polynomial) {
      const auto normalized = NormalizePolynomial(polynomial).first;
      ScaledPolynomial result;
      int degree = normalized.degree();
      while (result.zeroRoots < degree && normalized[result.zeroRoots] == 0)
        ++result.zeroRoots;
      degree -= result.zeroRoots;
      result.coefficients.resize(degree + 1);
      for (int index = 0; index <= degree; ++index)
        result.coefficients[index] = normalized[index + result.zeroRoots];
      if (degree < 1) return result;

      result.exponent = static_cast<int>(std::lround(
        (std::log2(std::abs(result.coefficients[0])) - std::log2(std::abs(result.coefficients[degree]))) / degree));
      const auto shift = [&](int index) { return static_cast<long long>(result.exponent) * index; };
      long long largest = std::numeric_limits<long long>::min();
      for (int index = 0; index <= degree; ++index)
        if (result.coefficients[index] != 0)
          largest = std::max(largest, std::ilogb(result.coefficients[index]) + shift(index));
      for (int index = 0; index <= degree; ++index) {
        if (result.coefficients[index] == 0) continue;
        const long long power = shift(index) - largest;
        result.coefficients[index] = std::scalbln(result.coefficients[index], static_cast<long>(
          std::clamp<long long>(power, std::numeric_limits<int>::min(), std::numeric_limits<int>::max()))); // tol-ok: integer exponent range, not a tolerance
        if (result.coefficients[index] == 0 || !std::isfinite(result.coefficients[index]))
          throw RootFindingError("Polynomial scaling loses a nonzero coefficient");
      }
      return result;
    }

    /// Improve a root by Newton steps on the undeflated polynomial.
    /// A step is kept only if it makes the residual smaller.
    inline Complex RefineRoot(const std::vector<Real>& coefficients, Complex x) {
      const int degree = static_cast<int>(coefficients.size()) - 1;
      const auto evaluate = [&](Complex point, Complex& derivative) {
        Complex value = coefficients[degree];
        derivative = Complex(0);
        for (int index = degree - 1; index >= 0; --index) {
          derivative = derivative * point + value;
          value = value * point + coefficients[index];
        }
        return value;
      };
      Complex derivative;
      Complex value = evaluate(x, derivative);
      for (int step = 0; step < 3 && value != Complex(0) && derivative != Complex(0); ++step) {
        const Complex next = x - value / derivative;
        Complex nextDerivative;
        const Complex nextValue = evaluate(next, nextDerivative);
        if (!(std::abs(nextValue) < std::abs(value))) break;
        x = next;
        value = nextValue;
        derivative = nextDerivative;
      }
      return x;
    }

    /// Append the roots of the scaled polynomial, in the units of x, and the roots x = 0.
    inline void AppendRoots(const ScaledPolynomial& scaled, const std::vector<Complex>& scaledRoots,
                            Vector<Complex>& roots) {
      for (Complex root : scaledRoots) {
        root = RefineRoot(scaled.coefficients, root);
        if (std::abs(root.imag()) <= Precision::FewRoundingErrors * std::abs(root.real()))
          root = Complex(root.real(), 0);
        root = Complex(std::scalbn(root.real(), scaled.exponent), std::scalbn(root.imag(), scaled.exponent));
        RequireFiniteRoots({root});
        roots.push_back(root);
      }
      for (int index = 0; index < scaled.zeroRoots; ++index)
        roots.push_back(Complex(0));
    }

    /// Divide a*x^3 + b*x^2 + c*x + d by (x - root), root real and nonzero.
    /// The coefficients of the quotient come from the side of the largest term, which keeps the
    /// digits of the other two roots (Peters and Wilkinson, "Practical Problems Arising in the
    /// Solution of Polynomial Equations", 1971).
    inline std::array<Real, 3> DeflateCubic(Real a, Real b, Real c, Real d, Real root) {
      const Real terms[] = {std::abs(d), std::abs(c * root), std::abs(b * root * root),
                            std::abs(a * root * root * root)};
      const auto largest = std::max_element(std::begin(terms), std::end(terms)) - std::begin(terms);
      const Real middleForward = b + a * root;
      const Real lowBackward = -d / root;
      if (largest == 0) return {a, middleForward, c + middleForward * root};
      if (largest == 1) return {a, middleForward, lowBackward};
      return {a, (lowBackward - c) / root, lowBackward};
    }
  }
  /***************************************************************************************************
   * LOW-DEGREE POLYNOMIAL SOLVERS (Quadratic, Cubic, Quartic)
   * 
   * Closed-form solutions for polynomials of degree 2, 3, and 4.
   * These use the classical formulas: quadratic formula, Cardano's formula, and Ferrari's method.
   * Complexity: O(1) for all three — direct computation, no iteration.
   ***************************************************************************************************/

  /// Solve quadratic equation: a*x^2 + b*x + c = 0
  /// @return Number of real roots (0 or 2); complex roots returned via x1, x2
  inline int SolveQuadratic(Real a, Real b, Real c, Complex &x1, Complex &x2) {
    std::array<Real, 3> coefficients{a, b, c};
    PolynomialRootDetail::NormalizeCoefficients(coefficients);
    a = coefficients[0]; b = coefficients[1]; c = coefficients[2];
    // Degenerate: a=0 reduces to linear equation b*x + c = 0
    if (a == 0) {
      if (b == 0) {
        x1 = x2 = Complex(0);
        return 0;
      }
      x1 = Complex(-c / b);
      x2 = Complex(0);
      PolynomialRootDetail::RequireFiniteRoots({x1, x2});
      return 1;
    }

    Real D = b * b - 4 * a * c;
    if (D >= 0) {
      // Numerically stable formula: avoids catastrophic cancellation when |b| >> |sqrt(D)|
      // Reference: Numerical Recipes, Press et al., "Quadratic and Cubic Equations"
      Real sqrtD = std::sqrt(D);
      Real q = Real(-0.5) * (b + std::copysign(sqrtD, b));
      // q == 0 only when b == 0 and D == 0, i.e. c == 0: double root at x = 0 (c / q would be 0/0)
      if (q == Real(0.0)) {
        x1 = x2 = Complex(0);
        return 2;
      }
      x1 = q / a;
      x2 = c / q;
      PolynomialRootDetail::RequireFiniteRoots({x1, x2});
      return 2;
    } else {
      Complex sqrtD = std::sqrt(Complex(D));
      x1 = (-b + sqrtD) / (2 * a);
      x2 = (-b - sqrtD) / (2 * a);
      PolynomialRootDetail::RequireFiniteRoots({x1, x2});
      return 0;
    }
  }

  /// Solve quadratic equation with complex coefficients: a*x^2 + b*x + c = 0
  inline void SolveQuadratic(const Complex &a, const Complex &b, const Complex &c,
                             Complex &x1, Complex &x2) {
    std::array<Complex, 3> coefficients{a, b, c};
    PolynomialRootDetail::NormalizeCoefficients(coefficients);
    const Complex A = coefficients[0], B = coefficients[1], C = coefficients[2];
    // Degenerate: a=0 reduces to linear equation b*x + c = 0
    if (A == Complex{}) {
      x1 = (B == Complex{}) ? Complex(0) : -C / B;
      x2 = Complex(0);
      PolynomialRootDetail::RequireFiniteRoots({x1, x2});
      return;
    }

    Complex D = B * B - Real(4.0) * A * C;
    Complex sqrtD = std::sqrt(D);
    if (std::abs(B + sqrtD) < std::abs(B - sqrtD)) sqrtD = -sqrtD;
    const Complex q = Real(-0.5) * (B + sqrtD);
    if (q == Complex{}) {
      x1 = x2 = Complex{};
    } else {
      x1 = q / A;
      x2 = C / q;
    }
    PolynomialRootDetail::RequireFiniteRoots({x1, x2});
  }

  /// Solve cubic equation: a*x^3 + b*x^2 + c*x + d = 0 (Cardano's formula)
  /// @return Number of real roots (1 or 3); all roots returned via x1, x2, x3.
  ///         Repeated real roots (D == 0 within rounding) count as 3 real roots, with x2 == x3.
  inline int SolveCubic(Real a, Real b, Real c, Real d, Complex &x1, Complex &x2,
                        Complex &x3) {
    std::array<Real, 4> coefficients{a, b, c, d};
    PolynomialRootDetail::NormalizeCoefficients(coefficients);
    a = coefficients[0]; b = coefficients[1]; c = coefficients[2]; d = coefficients[3];
    // Degenerate: a=0 reduces to quadratic b*x^2 + c*x + d = 0
    if (a == 0) {
      int n = SolveQuadratic(b, c, d, x1, x2);
      x3 = Complex(0);
      return n;
    }

    // Normalize the coefficients
    Real A = b / a;
    Real B = c / a;
    Real C = d / a;

    // Calculate the discriminant (sign convention: Q = -Q_NR, R = -R_NR, D = R_NR^2 - Q_NR^3)
    Real Q = (Real(3.0) * B - POW2(A)) / Real(9.0);
    Real R =
        (Real(9.0) * A * B - Real(27.0) * C - Real(2.0) * POW3(A)) / Real(54.0);
    // Evaluate the discriminant in root-scaled units: R^2 may overflow
    // even though cbrt(R), and hence all roots, are representable.
    const Real rootScale = std::max(std::sqrt(std::abs(Q)), std::cbrt(std::abs(R)));
    const Real scaledQ = rootScale == 0 ? Real(0) : (Q / rootScale) / rootScale;
    const Real scaledR = rootScale == 0 ? Real(0) : ((R / rootScale) / rootScale) / rootScale;
    Real D = POW3(scaledQ) + POW2(scaledR); // Discriminant / rootScale^6

    // D is a difference of two rounded quantities; treat |D| below their rounding noise as zero,
    // otherwise a triple root like (x-1)^3 lands in the "one real root" branch by accident.
    const Real scaleD = std::abs(POW3(scaledQ)) + POW2(scaledR);
    const Real tolD = Real(64.0) * std::numeric_limits<Real>::epsilon() * scaleD;

    // Roots of very different size also make D small; a repeated root must satisfy the equation.
    const auto isRoot = [&](Real x) {
      const Real terms = std::abs(d) + std::abs(x) * (std::abs(c) + std::abs(x) * (std::abs(b) + std::abs(x) * std::abs(a)));
      return std::abs(d + x * (c + x * (b + x * a))) <= Precision::RoundoffZeroThreshold * terms;
    };
    // The closed form loses the digits of the small roots when the sizes differ much. Find one root
    // accurately, and the other two from the remaining quadratic equation.
    const auto refineFrom = [&](Real root) {
      root = PolynomialRootDetail::RefineRoot({d, c, b, a}, Complex(root)).real();
      if (root == 0) return false;
      const auto quotient = PolynomialRootDetail::DeflateCubic(a, b, c, d, root);
      Complex y1, y2;
      const int realRoots = SolveQuadratic(quotient[0], quotient[1], quotient[2], y1, y2);
      if (D < 0) {
        if (realRoots != 2) return false;
        std::array<Real, 3> sorted{root, y1.real(), y2.real()};
        std::sort(sorted.begin(), sorted.end());
        x1 = sorted[2]; x2 = sorted[0]; x3 = sorted[1];
      } else {
        if (realRoots != 0) return false;
        if (y1.imag() < 0) std::swap(y1, y2);
        x1 = root; x2 = y1; x3 = y2;
      }
      return true;
    };

    const Real repeatedS = rootScale * std::cbrt(scaledR);
    const Real repeatedRoot = -A / Real(3.0) - repeatedS;
    if (std::abs(D) <= tolD && isRoot(repeatedRoot)) // Repeated real roots: x1 = -A/3 + 2S, x2 = x3 = -A/3 - S
    {
      x1 = -A / Real(3.0) + Real(2.0) * repeatedS;
      x2 = x3 = Complex(repeatedRoot);
      PolynomialRootDetail::RequireFiniteRoots({x1, x2, x3});
      return 3;
    }
    if (std::abs(D) <= tolD) {
      // Nearly repeated on the scale of the largest root only: its quadratic decides about the others.
      const Real root = PolynomialRootDetail::RefineRoot({d, c, b, a}, Complex(-A / Real(3.0) + Real(2.0) * repeatedS)).real();
      const auto quotient = PolynomialRootDetail::DeflateCubic(a, b, c, d, root);
      Complex y1, y2;
      D = SolveQuadratic(quotient[0], quotient[1], quotient[2], y1, y2) == 2 ? -tolD : tolD;
      if (refineFrom(root)) {
        PolynomialRootDetail::RequireFiniteRoots({x1, x2, x3});
        return D < 0 ? 3 : 1;
      }
    }

    if (D > 0) // One real root and a complex conjugate pair
    {
      // Stable Cardano: take the cube root with no cancellation, get the other from S*T = -Q
      // (Numerical Recipes §5.6; S + T would otherwise lose digits when |R| ≈ sqrt(D)).
      Real sqrtD = std::sqrt(D);
      Real big = rootScale * std::copysign(std::cbrt(std::abs(scaledR) + sqrtD), R);
      Real small = (big != Real(0.0)) ? -Q / big : Real(0.0);
      Real S = (R >= Real(0.0)) ? big : small;
      Real T = (R >= Real(0.0)) ? small : big;

      x1 = -A / Real(3.0) + (S + T); // Real root
      x2 = -A / Real(3.0) - (S + T) / Real(2.0) +
           Complex(0, std::sqrt(Real(3.0)) * (S - T) / Real(2.0)); // Complex root
      x3 = -A / Real(3.0) - (S + T) / Real(2.0) -
           Complex(0, std::sqrt(Real(3.0)) * (S - T) / Real(2.0)); // Complex root
      refineFrom(x1.real());
      PolynomialRootDetail::RequireFiniteRoots({x1, x2, x3});

      return 1;
    } else // Three distinct real roots (trigonometric form)
    {
      // R / sqrt(-Q^3) is ±1 up to rounding at the boundary; clamp so acos never returns NaN
      Real ratio = std::clamp(scaledR / std::sqrt(-POW3(scaledQ)), Real(-1.0), Real(1.0));
      Real theta = std::acos(ratio);
      x1 =
          Real(2.0) * std::sqrt(-Q) * std::cos(theta / Real(3.0)) - A / Real(3.0);
      x2 = Real(2.0) * std::sqrt(-Q) *
               std::cos((theta + Real(2.0) * Constants::PI) / Real(3.0)) -
           A / Real(3.0);
      x3 = Real(2.0) * std::sqrt(-Q) *
               std::cos((theta + Real(4.0) * Constants::PI) / Real(3.0)) -
           A / Real(3.0);
      refineFrom(std::abs(x1) >= std::abs(x2) ? x1.real() : x2.real());
      PolynomialRootDetail::RequireFiniteRoots({x1, x2, x3});

      return 3;
    }
  }

  /// Solve quartic equation: a*x^4 + b*x^3 + c*x^2 + d*x + e = 0 (Ferrari's method)
  /// All roots returned via x1, x2, x3, x4
  inline void SolveQuartic(Real a, Real b, Real c, Real d, Real e, Complex &x1,
                           Complex &x2, Complex &x3, Complex &x4) {
    std::array<Real, 5> coefficients{a, b, c, d, e};
    PolynomialRootDetail::NormalizeCoefficients(coefficients);
    a = coefficients[0]; b = coefficients[1]; c = coefficients[2]; d = coefficients[3]; e = coefficients[4];
    // Degenerate: reduce to cubic
    if (a == 0) {
      SolveCubic(b, c, d, e, x1, x2, x3);
      x4 = Complex(0);
      return;
    }

    // Normalize coefficients
    Real A = b / a;
    Real B = c / a;
    Real C = d / a;
    Real D = e / a;

    // Depressed quartic y = x + A/4: y^4 + P y^2 + Q y + R = 0
    Real AA = A * A;
    Real P = B - Real(3.0) * AA / Real(8.0);
    Real Q = C - Real(0.5) * A * B + AA * A / Real(8.0);
    Real R = D - Real(0.25) * A * C + AA * B / Real(16.0) -
             Real(3.0) * AA * AA / Real(256.0);

    // The closed form has a rounding error on the scale of the largest root
    const auto refineRoots = [&] {
      const std::vector<Real> ascending{e, d, c, b, a};
      for (Complex* root : {&x1, &x2, &x3, &x4})
        *root = PolynomialRootDetail::RefineRoot(ascending, *root);
      PolynomialRootDetail::RequireFiniteRoots({x1, x2, x3, x4});
    };

    // Special case: biquadratic (Q is zero up to the rounding of its terms)
    // -> solve t^2 + P t + R = 0 where t = y^2
    const Real termsQ = std::abs(C) + Real(0.5) * std::abs(A * B) + std::abs(AA * A) / Real(8.0);
    if (std::abs(Q) <= Precision::FewRoundingErrors * termsQ) {
      Complex t1, t2;
      SolveQuadratic(Complex(Real(1.0)), Complex(P), Complex(R), t1, t2);

      x1 = std::sqrt(t1) - A / Real(4.0);
      x2 = -std::sqrt(t1) - A / Real(4.0);
      x3 = std::sqrt(t2) - A / Real(4.0);
      x4 = -std::sqrt(t2) - A / Real(4.0);
      refineRoots();
      return;
    }

    // General case (Ferrari)
    Complex z1, z2, z3;
    SolveCubic(Real(1.0), -P / Real(2.0), -R,
               R * P / Real(2.0) - Q * Q / Real(8.0), z1, z2, z3);

    auto U_from = [P](const Complex &z) {
      return std::sqrt(Complex(Real(2.0)) * z - P);
    };

    // Choose z to maximize |U| to avoid division by small numbers
    Complex candidates[3] = {z1, z2, z3};
    Complex z = candidates[0];
    Complex U = U_from(z);
    for (int i = 1; i < 3; ++i) {
      Complex Ui = U_from(candidates[i]);
      if (std::abs(Ui) > std::abs(U)) {
        z = candidates[i];
        U = Ui;
      }
    }

    Complex W = Q / (Complex(Real(2.0)) * U);

    // Solve two quadratics in y
    Complex y1, y2, y3, y4;
    SolveQuadratic(Complex(Real(1.0)), U, z - W, y1, y2);
    SolveQuadratic(Complex(Real(1.0)), -U, z + W, y3, y4);

    // Back-substitute x = y - A/4
    x1 = y1 - A / Real(4.0);
    x2 = y2 - A / Real(4.0);
    x3 = y3 - A / Real(4.0);
    x4 = y4 - A / Real(4.0);
    refineRoots();
  }

	namespace RootFinding {
		enum class PolynomialRootMethod {
			Laguerre,
			CompanionMatrix,
			Bairstow
		};

		inline const char* ToString(PolynomialRootMethod method) {
			switch (method) {
				case PolynomialRootMethod::Laguerre: return "Laguerre";
				case PolynomialRootMethod::CompanionMatrix: return "CompanionMatrix";
				case PolynomialRootMethod::Bairstow: return "Bairstow";
			}
			return "Unknown";
		}

		struct PolynomialRootConfig {
			PolynomialRootMethod method = PolynomialRootMethod::Laguerre;
			Real tolerance = Precision::PolynomialRootTolerance;
			int max_iterations = 100;
			bool polish = true;
			int polishing_iterations = 8;
			Real multiplicity_tolerance = 0.0;
		};

		struct PolynomialRootResult {
			Complex root = Complex(0.0, 0.0);
			Real residual = std::numeric_limits<Real>::infinity();
			Real relative_residual = std::numeric_limits<Real>::infinity();
			int estimated_multiplicity = 1;
			int polishing_iterations = 0;
			bool polished = false;
			bool converged = false;
			AlgorithmStatus status = AlgorithmStatus::Success;
			std::string message;
		};

		struct PolynomialRootSetResult : public EvaluationResultBase {
			std::vector<PolynomialRootResult> roots;
			PolynomialRootMethod method = PolynomialRootMethod::Laguerre;
			int polynomial_degree = 0;
			bool deflation_used = false;
			bool polishing_applied = false;
			bool converged = false;
			Real max_residual = NoEstimate;
			Real max_relative_residual = NoEstimate;
		};

		namespace Detail {
			inline void EvaluatePolynomialAndDerivative(const PolynomReal& polynomial,
				Complex x, Complex& value, Complex& derivative) {
				const int degree = polynomial.degree();
				value = Complex(polynomial[degree], 0.0);
				derivative = Complex(0.0, 0.0);
				for (int coefficient = degree - 1; coefficient >= 0; --coefficient) {
					derivative = derivative * x + value;
					value = value * x + Complex(polynomial[coefficient], 0.0);
				}
			}

			inline Real PolynomialScale(const PolynomReal& polynomial, Complex x) {
				Real scale = std::abs(polynomial[polynomial.degree()]);
				const Real magnitude = std::abs(x);
				for (int coefficient = polynomial.degree() - 1; coefficient >= 0; --coefficient)
					scale = scale * magnitude + std::abs(polynomial[coefficient]);
				return scale;
			}

			inline Real RelativePolynomialResidual(Complex value, Real scale) {
				const Real residual = std::abs(value);
				if (!std::isfinite(residual) || !std::isfinite(scale))
					return std::numeric_limits<Real>::infinity();
				if (scale == 0)
					return residual == 0 ? Real(0) : std::numeric_limits<Real>::infinity();
				return residual / scale;
			}
		} // namespace Detail

		/***************************************************************************************************
    * POLYNOMIAL ROOT FINDING METHODS (General Degree)
    ***************************************************************************************************/

		/// Find all roots of a polynomial using Laguerre's method.
		///
		/// Laguerre's method is a globally convergent iterative method for polynomial root finding.
		/// Complexity: O(n² × maxIter) — n roots found by deflation, each requiring up to
		///            maxIter iterations with O(n) polynomial evaluation per iteration.
		///
		/// @param poly      Polynomial with real coefficients
		/// @param tol       Convergence tolerance for the relative change of a root (default: 1e-10)
		/// @param maxIter   Maximum iterations per root (default: 100)
		/// @return Vector of all complex roots
		static Vector<Complex> LaguerreRoots(const PolynomReal& poly, Real tol = Precision::PolynomialRootTolerance, int maxIter = 100) {
			if (!std::isfinite(tol) || tol <= 0 || maxIter <= 0)
				throw ArgumentError("LaguerreRoots: tolerance and iteration budget must be positive");
			const auto scaled = PolynomialRootDetail::ScaleRoots(poly);
			const int degree = static_cast<int>(scaled.coefficients.size()) - 1;
			Vector<Complex> roots;
			std::vector<Complex> scaledRoots;
			std::vector<Complex> work(scaled.coefficients.begin(), scaled.coefficients.end());
			const Real eps = std::numeric_limits<Real>::epsilon();

			// Find roots one by one with deflation
			for (int currentDegree = degree; currentDegree >= 1; currentDegree--) {
				// Starting from 0 favors the smallest remaining root, for which the deflation is stable
				Complex x(0);
				bool converged = false;
				for (int iter = 1; iter <= maxIter; iter++) {
					// Evaluate polynomial, derivatives and the size of the terms using Horner's method
					Complex p = work[currentDegree];
					Complex dp(0), halfD2p(0);
					const Real magnitude = std::abs(x);
					Real terms = std::abs(p);
					for (int j = currentDegree - 1; j >= 0; j--) {
						halfD2p = halfD2p * x + dp;
						dp = dp * x + p;
						p = p * x + work[j];
						terms = terms * magnitude + std::abs(work[j]);
					}

					if (std::abs(p) <= eps * terms) {
						converged = true;
						break;
					}

					// Laguerre's formula
					const Real n = Real(currentDegree);
					const Complex G = dp / p;
					const Complex H = G * G - Real(2.0) * halfD2p / p;
					const Complex sq = std::sqrt((n - Real(1.0)) * (n * H - G * G));
					const Complex denom1 = G + sq;
					const Complex denom2 = G - sq;
					const Complex denom = (std::abs(denom1) > std::abs(denom2)) ? denom1 : denom2;

					// G and H are both zero for y^n + c at y = 0, and rare limit cycles exist:
					// leave such points (Numerical Recipes, laguer)
					Complex dx = denom != Complex(0) ? n / denom : std::polar(Real(1.0) + magnitude, Real(iter));
					if (iter % 10 == 0)
						dx *= Real(0.62);
					x -= dx;

					if (std::abs(dx) <= tol * std::abs(x)) {
						converged = true;
						break;
					}
				}

				if (!converged || !std::isfinite(std::abs(x)))
					throw RootFindingError("Laguerre's method failed to converge");
				scaledRoots.push_back(x);

				// Deflate polynomial
				Complex b = work[currentDegree];
				for (int j = currentDegree - 1; j >= 0; j--) {
					const Complex temp = work[j];
					work[j] = b;
					b = temp + x * b;
				}
			}

			PolynomialRootDetail::AppendRoots(scaled, scaledRoots, roots);
			return roots;
		}

		/// Find all roots using eigenvalue method (companion matrix).
		/// Complexity: O(n³) — constructs n×n companion matrix then solves eigenvalue problem.
		///            Most robust but most expensive method for large polynomials.
		///
		/// @param poly  Polynomial with real coefficients
		/// @param maxIter Maximum total companion QR iterations
		/// @return Vector of all complex roots
		static Vector<Complex> EigenvalueRoots(const PolynomReal& poly, int maxIter) {
			if (maxIter <= 0)
				throw ArgumentError("EigenvalueRoots: iteration budget must be positive");
			const auto scaled = PolynomialRootDetail::ScaleRoots(poly);
			const auto& normalized = scaled.coefficients;
			const int degree = static_cast<int>(normalized.size()) - 1;
			Vector<Complex> roots;
			std::vector<Complex> scaledRoots;

			if (degree <= 1) {
				if (degree == 1)
					scaledRoots.push_back(Complex(-normalized[0] / normalized[1]));
				PolynomialRootDetail::AppendRoots(scaled, scaledRoots, roots);
				return roots;
			}

			// Construct companion matrix
			Matrix<Real> companion(degree, degree);
			for (int i = 0; i < degree; i++)
				for (int j = 0; j < degree; j++)
					companion[i][j] = 0.0;

			// Superdiagonal of ones
			for (int i = 0; i < degree - 1; i++)
				companion[i][i + 1] = 1.0;

			// Last row: -a_0/a_n, -a_1/a_n, ..., -a_{n-1}/a_n
			Real leadingCoef = normalized[degree];

			for (int i = 0; i < degree; i++) {
				companion[degree - 1][i] = -normalized[i] / leadingCoef;
				if (!std::isfinite(companion[degree - 1][i]))
					throw RootFindingError("Companion matrix coefficient ratio is not representable");
			}

			// Solve eigenvalue problem
			// A companion eigenvalue is subsequently verified as a polynomial
			// root. Its QR request must not be looser than the root contract;
			// allow for the degree terms in the polynomial residual.
			const Real rootTolerance = std::min(Precision::EigenSolverConvergenceTolerance,
				Precision::PolynomialRootTolerance / degree);
			auto eigenResult = EigenSolver::Solve(companion, rootTolerance, maxIter);

			if (!eigenResult.converged || eigenResult.status != AlgorithmStatus::Success)
				throw RootFindingError("Companion eigenvalue solver failed: " + eigenResult.error_message);

			// Extract eigenvalues as roots
			for (const auto& eval : eigenResult.eigenvalues)
				scaledRoots.push_back(Complex(eval.real, eval.imag));
			PolynomialRootDetail::AppendRoots(scaled, scaledRoots, roots);
			return roots;
		}

		/// Compatibility overload preserving the historical 1000-iteration budget.
		static inline Vector<Complex> EigenvalueRoots(const PolynomReal& poly) {
			return EigenvalueRoots(poly, 1000);
		}

		/// Find/refine polynomial roots using Bairstow's method.
		/// Complexity: O(n² × maxIter) — extracts n/2 quadratic factors, each requiring
		///            up to maxIter iterations with O(n) synthetic division per iteration.
		///
		/// @param poly          Polynomial with real coefficients
		/// @param initialRoots  Initial root estimates (optional)
		/// @param tol           Convergence tolerance (default: 1e-10)
		/// @param maxIter       Maximum iterations per quadratic (default: 100)
		/// @return Vector of complex roots
		static Vector<Complex> BairstowRoots(const PolynomReal& poly, const Vector<Complex>& initialRoots = Vector<Complex>(),
														 Real tol = Precision::PolynomialRootTolerance, int maxIter = 100) {
			if (!std::isfinite(tol) || tol <= 0 || maxIter <= 0)
				throw ArgumentError("BairstowRoots: tolerance and iteration budget must be positive");
			const auto scaled = PolynomialRootDetail::ScaleRoots(poly);
			const int degree = static_cast<int>(scaled.coefficients.size()) - 1;
			Vector<Complex> roots;
			std::vector<Complex> scaledRoots;
			int n = degree;

			// Work with coefficient array a[0..n] where poly = a[0] + a[1]x + ... + a[n]x^n
			Vector<Real> a(n + 1);
			for (int i = 0; i <= n; i++)
				a[i] = scaled.coefficients[i];

			while (n >= 2) {
				// Initial guess for quadratic factor x² + u*x + v
				// Start with a simple guess - these values tend to work for many polynomials
				Real u = 0.0;
				Real v = 1.0;

				// Use initial roots if provided
				if (initialRoots.size() >= 2 && n == degree) {
					const Real unit = std::scalbn(Real(1), -scaled.exponent);
					const Complex r1 = initialRoots[0] * unit;
					const Complex r2 = initialRoots[1] * unit;
					u = -(r1 + r2).real();
					v = (r1 * r2).real();
				}

				// Bairstow's method iteration
				// Division: P(x) = (x² + ux + v) * Q(x) + (cx + d)
				// where Q(x) = sum_{i=0}^{n-2} b[i] x^i

				Vector<Real> b(n + 1, 0.0); // Quotient coefficients + work space
				Vector<Real> f(n + 1, 0.0); // Second division for Jacobian

				bool converged = false;
				for (int iter = 0; iter < maxIter; iter++) {
					// First synthetic division: compute b[i]
					// b[n] = b[n-1] = 0 (implied by initialization)
					// b[i] = a[i+2] - u*b[i+1] - v*b[i+2] for i = n-2, ..., 0
					b[n] = 0.0;
					b[n - 1] = 0.0;
					for (int i = n - 2; i >= 0; i--)
						b[i] = a[i + 2] - u * b[i + 1] - v * b[i + 2];

					// Remainder: c*x + d
					Real c = a[1] - u * b[0] - v * b[1];
					Real d = a[0] - v * b[0];

					// Check convergence
					if (std::abs(c) < tol && std::abs(d) < tol) {
						converged = true;
						break;
					}

					// Second synthetic division on Q(x) to get partial derivatives
					// f[n] = f[n-1] = 0 (implied)
					// f[i] = b[i+2] - u*f[i+1] - v*f[i+2] for i = n-2, ..., 0
					f[n] = 0.0;
					f[n - 1] = 0.0;
					for (int i = n - 2; i >= 0; i--)
						f[i] = b[i + 2] - u * f[i + 1] - v * f[i + 2];

					// g and h for Jacobian: g*x + h is remainder of Q(x) / (x² + ux + v)
					Real g = b[1] - u * f[0] - v * f[1];
					Real h = b[0] - v * f[0];

					// Newton update: [u,v]_new = [u,v] - J^{-1} * [c,d]
					// det(J) = v*g² + h*(h - u*g)
					Real det = v * g * g + h * (h - u * g);

					if (std::abs(det) < PrecisionValues<Real>::DeterminantZeroThreshold) {
						// Singular Jacobian - perturb and continue
						u += MML::Real(0.1);
						v += MML::Real(0.1);
						continue;
					}

					// Update from Wikipedia formula: [u,v] = [u,v] - J^{-1} * [c,d]
					Real du = (-h * c + g * d) / det;
					Real dv = (-g * v * c + (g * u - h) * d) / det;

					u -= du;
					v -= dv;

					if (std::abs(du) < tol && std::abs(dv) < tol) {
						converged = true;
						break;
					}
				}

				if (!converged)
					throw RootFindingError("BairstowRoots: failed to converge for quadratic factor");

				// Extract roots from quadratic x² + ux + v = 0
				// x = (-u ± sqrt(u² - 4v)) / 2
				Complex first, second;
				SolveQuadratic(Real(1), u, v, first, second);
				scaledRoots.push_back(first);
				scaledRoots.push_back(second);

				// Deflate: new polynomial is Q(x) with coefficients b[0], b[1], ..., b[n-2]
				if (n > 2) {
					Vector<Real> newA(n - 1);
					for (int i = 0; i <= n - 2; i++)
						newA[i] = b[i];
					a = newA;
				}
				n -= 2;
			}

			// Handle remaining linear term: a[0] + a[1]*x = 0
			if (n == 1) {
				if (a[1] == 0)
					throw RootFindingError("Bairstow deflation lost the linear leading coefficient");
				scaledRoots.push_back(Complex(-a[0] / a[1]));
			}

			PolynomialRootDetail::AppendRoots(scaled, scaledRoots, roots);
			return roots;
		} // BairstowRoots

		inline bool IsValidConfig(const PolynomialRootConfig& config) {
			return std::isfinite(config.tolerance) && config.tolerance > 0.0
				&& config.max_iterations > 0
				&& config.polishing_iterations >= 0
				&& std::isfinite(config.multiplicity_tolerance)
				&& config.multiplicity_tolerance >= 0.0;
		}

		inline PolynomialRootSetResult PolishPolynomialRoots(const PolynomReal& polynomial,
			const Vector<Complex>& initialRoots, const PolynomialRootConfig& config = {}) {
			AlgorithmTimer timer;
			PolynomialRootSetResult result;
			result.algorithm_name = "PolynomialRootPolishing";
			result.method = config.method;
			result.polynomial_degree = polynomial.degree();
			result.polishing_applied = config.polish && config.polishing_iterations > 0;
			if (!IsValidConfig(config) || polynomial.degree() < 0
				|| initialRoots.size() != polynomial.degree()) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = "PolishPolynomialRoots: invalid configuration, polynomial, or root count";
				result.elapsed_time_ms = timer.elapsed_ms();
				return result;
			}
			std::pair<PolynomReal, int> working;
			try {
				working = PolynomialRootDetail::NormalizePolynomial(polynomial);
			} catch (const ArgumentError& error) {
				result.status = AlgorithmStatus::InvalidInput;
				result.error_message = error.what();
				result.elapsed_time_ms = timer.elapsed_ms();
				return result;
			} catch (const RootFindingError& error) {
				result.status = AlgorithmStatus::NumericalInstability;
				result.error_message = error.what();
				result.elapsed_time_ms = timer.elapsed_ms();
				return result;
			}
			const auto& normalized = working.first;
			if (polynomial.degree() == 0) {
				if (polynomial[0] == 0) {
					result.status = AlgorithmStatus::InvalidInput;
					result.error_message = "PolishPolynomialRoots: zero polynomial has infinitely many roots";
					result.elapsed_time_ms = timer.elapsed_ms();
					return result;
				}
				// Non-zero constant: no roots, nothing was iterated or checked (RESULT_POLICY: Completed)
				result.status = AlgorithmStatus::Completed;
				result.converged = false;
				result.max_residual = NoEstimate;
				result.max_relative_residual = NoEstimate;
				result.elapsed_time_ms = timer.elapsed_ms();
				return result;
			}
			const Real baseMultiplicityTolerance = config.multiplicity_tolerance > 0.0
				? config.multiplicity_tolerance : std::sqrt(config.tolerance);
			std::vector<int> multiplicities(initialRoots.size(), 1);
			for (int rootIndex = 0; rootIndex < initialRoots.size(); ++rootIndex) {
				for (int otherIndex = rootIndex + 1; otherIndex < initialRoots.size(); ++otherIndex) {
					const Real scale = std::max(std::abs(initialRoots[rootIndex]),
						std::abs(initialRoots[otherIndex]));
					if (std::abs(initialRoots[rootIndex] - initialRoots[otherIndex])
						<= baseMultiplicityTolerance * scale) {
						++multiplicities[rootIndex];
						++multiplicities[otherIndex];
					}
				}
			}

			result.roots.reserve(initialRoots.size());
			result.max_residual = 0.0;
			result.max_relative_residual = 0.0;
			for (int rootIndex = 0; rootIndex < initialRoots.size(); ++rootIndex) {
				PolynomialRootResult rootResult;
				rootResult.root = initialRoots[rootIndex];
				rootResult.estimated_multiplicity = multiplicities[rootIndex];
				Complex value;
				Complex derivative;
				Detail::EvaluatePolynomialAndDerivative(normalized, rootResult.root, value, derivative);
				++result.function_evaluations;

				if (result.polishing_applied) {
					for (int iteration = 0; iteration < config.polishing_iterations; ++iteration) {
						const Real relativeResidual = Detail::RelativePolynomialResidual(
							value, Detail::PolynomialScale(normalized, rootResult.root));
						if (!std::isfinite(relativeResidual)) {
							rootResult.status = AlgorithmStatus::NumericalInstability;
							rootResult.message = "Non-finite original-polynomial residual verification";
							break;
						}
						if (relativeResidual <= config.tolerance) break;
						const Real derivativeThreshold = std::numeric_limits<Real>::epsilon()
							* Detail::PolynomialScale(normalized, rootResult.root);
						if (!std::isfinite(std::abs(derivative))
							|| std::abs(derivative) <= derivativeThreshold) {
							rootResult.status = AlgorithmStatus::Stalled;
							rootResult.message = "Original-polynomial derivative is too small for polishing";
							break;
						}
						const Complex step = Real(rootResult.estimated_multiplicity) * value / derivative;
						if (!std::isfinite(std::abs(step))) {
							rootResult.status = AlgorithmStatus::NumericalInstability;
							rootResult.message = "Non-finite polynomial polishing step";
							break;
						}
						rootResult.root -= step;
						rootResult.polished = true;
						rootResult.polishing_iterations = iteration + 1;
						Detail::EvaluatePolynomialAndDerivative(normalized, rootResult.root, value, derivative);
						++result.function_evaluations;
					}
				}

				const Real normalizedResidual = std::abs(value);
				rootResult.residual = std::isfinite(normalizedResidual)
					? std::scalbn(normalizedResidual, working.second) : std::numeric_limits<Real>::infinity();
				rootResult.relative_residual = Detail::RelativePolynomialResidual(
					value, Detail::PolynomialScale(normalized, rootResult.root));
				rootResult.converged = std::isfinite(rootResult.relative_residual)
					&& rootResult.relative_residual <= config.tolerance;
				if (rootResult.converged) {
					rootResult.status = AlgorithmStatus::Success;
					rootResult.message.clear();
				} else if (!std::isfinite(rootResult.relative_residual)) {
					rootResult.status = AlgorithmStatus::NumericalInstability;
					rootResult.message = "Non-finite original-polynomial residual verification";
				} else if (rootResult.status == AlgorithmStatus::Success) {
					rootResult.status = AlgorithmStatus::ToleranceUnachievable;
					rootResult.message = "Root residual exceeds requested tolerance";
				}
				result.max_residual = std::max(result.max_residual, rootResult.residual);
				result.max_relative_residual = std::max(result.max_relative_residual,
					rootResult.relative_residual);
				result.roots.push_back(rootResult);
			}

			result.converged = std::all_of(result.roots.begin(), result.roots.end(),
				[](const PolynomialRootResult& root) { return root.converged; });
			result.status = result.converged
				? AlgorithmStatus::Success : AlgorithmStatus::ToleranceUnachievable;
			if (std::any_of(result.roots.begin(), result.roots.end(),
				[](const PolynomialRootResult& root) { return root.status == AlgorithmStatus::NumericalInstability; }))
				result.status = AlgorithmStatus::NumericalInstability;
			if (!result.converged)
				result.error_message = "One or more polynomial roots failed residual verification";
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}

		inline PolynomialRootSetResult FindPolynomialRootsDetailed(const PolynomReal& polynomial,
			const PolynomialRootConfig& config = {}) {
			AlgorithmTimer timer;
			PolynomialRootSetResult failure;
			failure.algorithm_name = "FindPolynomialRootsDetailed";
			failure.method = config.method;
			failure.polynomial_degree = polynomial.degree();
			if (!IsValidConfig(config)) {
				failure.status = AlgorithmStatus::InvalidInput;
				failure.error_message = "FindPolynomialRootsDetailed: invalid configuration";
				failure.elapsed_time_ms = timer.elapsed_ms();
				return failure;
			}
			if (polynomial.degree() == 0 && polynomial[0] == 0) {
				failure.status = AlgorithmStatus::InvalidInput;
				failure.error_message = "FindPolynomialRootsDetailed: zero polynomial has infinitely many roots";
				failure.elapsed_time_ms = timer.elapsed_ms();
				return failure;
			}

			Vector<Complex> roots;
			try {
				PolynomialRootDetail::ValidatePolynomial(polynomial);
				switch (config.method) {
					case PolynomialRootMethod::Laguerre:
						roots = LaguerreRoots(polynomial, config.tolerance, config.max_iterations);
						break;
					case PolynomialRootMethod::CompanionMatrix:
						roots = EigenvalueRoots(polynomial, config.max_iterations);
						break;
					case PolynomialRootMethod::Bairstow:
						roots = BairstowRoots(polynomial, {}, config.tolerance, config.max_iterations);
						break;
				}
			} catch (const ArgumentError& error) {
				failure.status = AlgorithmStatus::InvalidInput;
				failure.error_message = error.what();
				failure.elapsed_time_ms = timer.elapsed_ms();
				return failure;
			} catch (const RootFindingError& error) {
				failure.status = AlgorithmStatus::AlgorithmSpecificFailure;
				failure.error_message = error.what();
				failure.elapsed_time_ms = timer.elapsed_ms();
				return failure;
			} catch (const MatrixNumericalError& error) {
				failure.status = AlgorithmStatus::NumericalInstability;
				failure.error_message = error.what();
				failure.elapsed_time_ms = timer.elapsed_ms();
				return failure;
			}

			PolynomialRootSetResult result = PolishPolynomialRoots(polynomial, roots, config);
			result.algorithm_name = std::string("PolynomialRoots") + ToString(config.method);
			result.method = config.method;
			result.deflation_used = config.method == PolynomialRootMethod::Laguerre
				|| config.method == PolynomialRootMethod::Bairstow;
			result.elapsed_time_ms = timer.elapsed_ms();
			return result;
		}
	} // namespace RootFinding
} // namespace MML

#endif // MML_ROOTFINDING_POLYNOMS_H
