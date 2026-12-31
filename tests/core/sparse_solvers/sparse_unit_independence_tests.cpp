// The results of the sparse solvers must not depend on the units of the matrix and of the right-hand side.

#include <catch2/catch_all.hpp>
#include "../../TestPrecision.h"

#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/core/SparseSolvers/IterativeSolvers.h>
#endif

#include <limits>
#include <vector>

namespace MML::Tests::Core::SparseUnitIndependence
{
	using namespace SparseSolvers;
	using Matrix = SparseMatrix::SparseMatrixCSR<double>;

	Matrix Dense2(double a, double b, double c, double d)
	{
		return {2, 2, {a, b, c, d}, {0, 1, 0, 1}, {0, 2, 4}};
	}

	// Convection-diffusion on a line; row i is multiplied by 10^(exponent * i / (n - 1))
	Matrix Convection(int n, double velocity, double exponent = 0)
	{
		SparseMatrix::SparseMatrixCOO<double> coo(n, n);
		for (int i = 0; i < n; ++i) {
			const double scale = std::pow(10.0, exponent * i / (n - 1));
			coo.addEntry(i, i, 2.1 * scale);
			if (i > 0) coo.addEntry(i, i - 1, (-1 - velocity) * scale);
			if (i < n - 1) coo.addEntry(i, i + 1, (-1 + velocity) * scale);
		}
		return Matrix(coo);
	}

	Vector<double> Known(int n)
	{
		Vector<double> x(n);
		for (int i = 0; i < n; ++i) x[i] = 1 + std::sin(double(i));
		return x;
	}

	double RelativeError(const Vector<double>& x, const Vector<double>& exact)
	{
		return SparseMatrix::norm2(x - exact) / SparseMatrix::norm2(exact);
	}

	template<class Prec>
	std::shared_ptr<Preconditioner<double>> Setup(const Matrix& A)
	{
		auto preconditioner = std::make_shared<Prec>();
		preconditioner->setup(A);
		return preconditioner;
	}

	TEST_CASE("Sparse solvers do not return zero for a small right-hand side", "[SparseSolvers][units]")
	{
		const auto A = SparseMatrix::Laplacian2D<double>(12, 12);
		for (double unit : {1e-200, 1e-15, 1.0, 1e200}) {
			CAPTURE(unit);
			const Vector<double> exact = Known(A.rows()) * unit;
			const Vector<double> b = A * exact;
			for (int method = 0; method < 3; ++method) {
				CAPTURE(method);
				Vector<double> x(b.size(), 0.0);
				const auto result = method == 0 ? solveCG(A, b, x) : method == 1 ? solveBiCGSTAB(A, b, x) : solveGMRES(A, b, x);
				INFO(result.error_message);
				REQUIRE(result.converged);
				CHECK(result.iterations_used > 5);
				CHECK(RelativeError(x, exact) < 1e-7);
			}
		}
	}

	TEST_CASE("Sparse symmetry is relative to the matrix", "[sparse][units]")
	{
		for (double unit : {1e-100, 1e-11, 1.0, 1e12}) {
			CAPTURE(unit);
			CHECK(Dense2(2 * unit, -unit, -unit, 2 * unit).IsSymmetric());
			CHECK(Dense2(2 * unit, -unit, -unit * (1 + 1e-14), 2 * unit).IsSymmetric());
			CHECK_FALSE(Dense2(2 * unit, -unit, 0, 2 * unit).IsSymmetric());
			CHECK_FALSE(Dense2(2 * unit, -unit, -1.001 * unit, 2 * unit).IsSymmetric());

			const auto A = Convection(30, 0.3);
			Matrix scaled = A;
			scaled.scale(unit);
			const Vector<double> b = scaled * Known(30);
			Vector<double> x(30, 0.0);
			REQUIRE(autoSolve(scaled, b, x).converged);
			CHECK(RelativeError(x, Known(30)) < 1e-7);

			SolverConfig<double> config;
			config.setValidateSPD(true);
			CHECK(solveCG(scaled, b, x, config).status == AlgorithmStatus::InvalidInput);
		}
		CHECK_FALSE(Dense2(1, std::numeric_limits<double>::quiet_NaN(), 3, 1).IsSymmetric());
	}

	TEST_CASE("SPD validation accepts rows in different units", "[SparseSolvers][CG][units]")
	{
		const auto A = SparseMatrix::DiagonalCSR(std::vector<double>{1.0, 1e-20});
		const Vector<double> b{1.0, 0.0};
		Vector<double> x(2, 0.0);
		SolverConfig<double> config;
		config.setValidateSPD(true);
		CHECK(solveCG(A, b, x, config).converged);
	}

	TEST_CASE("Jacobi and ILU(0) divide by small pivots", "[SparseSolvers][Preconditioner][units]")
	{
		const std::vector<double> diagonal{1e-20, 1.0, 1e-15, 1e20};
		const auto A = SparseMatrix::DiagonalCSR(diagonal);
		const Vector<double> r(diagonal);
		for (const auto& preconditioner : {Setup<JacobiPreconditioner<double>>(A), Setup<ILU0Preconditioner<double>>(A)}) {
			Vector<double> z;
			preconditioner->apply(r, z);
			for (int i = 0; i < z.size(); ++i)
				CHECK(std::abs(z[i] - 1) < 1e-14);
		}
	}

	TEST_CASE("GMRES stops by the residual of the system, not of the preconditioned one", "[SparseSolvers][GMRES][units]")
	{
		for (double exponent : {-8.0, 0.0, 8.0}) {
			CAPTURE(exponent);
			const auto A = Convection(100, 0.2, exponent);
			const Vector<double> b(100, 1.0);
			for (const auto& preconditioner : {Setup<JacobiPreconditioner<double>>(A), Setup<SSORPreconditioner<double>>(A),
					 Setup<ILU0Preconditioner<double>>(A), Setup<BlockJacobiPreconditioner<double>>(A)}) {
				Vector<double> x(100, 0.0);
				const auto result = solveGMRES(A, b, x, preconditioner, 100);
				INFO(result.error_message);
				CHECK(result.converged);
				CHECK(result.iterations_used <= 100);
			}
		}
	}

	TEST_CASE("GMRES keeps a bounded iterate for a singular matrix", "[SparseSolvers][GMRES]")
	{
		const Matrix A(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9}, {0, 1, 2, 0, 1, 2, 0, 1, 2}, {0, 3, 6, 9});
		Vector<double> x(3, 0.0);
		const auto result = solveGMRES(A, Vector<double>{1, 0, 0}, x);
		CHECK(result.status == AlgorithmStatus::NumericalInstability);
		CHECK(result.relativeResidual < 1);
		CHECK(SparseMatrix::norm2(x) < 10);

		std::fill(x.begin(), x.end(), 0.0);
		CHECK(solveGMRES(A, Vector<double>{6, 15, 24}, x).converged);
	}

	TEST_CASE("CG removes the rounding errors of a distant initial guess", "[SparseSolvers][CG]")
	{
		const auto A = SparseMatrix::Laplacian2D<double>(15, 15);
		const Vector<double> exact = Known(A.rows());
		const Vector<double> b = A * exact;
		Vector<double> x = exact * 1e9;
		const auto result = solveCG(A, b, x);
		INFO(result.error_message);
		REQUIRE(result.converged);
		CHECK(RelativeError(x, exact) < 1e-7);

		// A tolerance below the rounding level still ends, without a claim of success
		SolverConfig<double> config;
		config.setTolerance(1e-17).setMaxIterations(5000);
		const auto impossible = solveCG(A, b, x, config);
		CHECK_FALSE(impossible.converged);
		CHECK(impossible.relativeResidual < 1e-12);
	}

	TEST_CASE("solvePoisson2D uses the spacing of each direction", "[SparseSolvers][Poisson]")
	{
		const int nx = 41, ny = 21;
		Vector<double> f, exact;
		for (int j = 1; j < ny - 1; ++j)
			for (int i = 1; i < nx - 1; ++i) {
				const double u = std::sin(Constants::PI * i / (nx - 1)) * std::sin(2 * Constants::PI * j / (ny - 1));
				exact.push_back(u);
				f.push_back(5 * Constants::PI * Constants::PI * u);
			}
		CHECK(RelativeError(solvePoisson2D<double>(nx, ny, f), exact) < 0.01);
		CHECK_THROWS_AS(solvePoisson2D<double>(2, 5, f), ArgumentError);
	}

	TEST_CASE("Diagonal dominance is not decided by rounding", "[SparseSolvers][AutoSolver]")
	{
		for (int k = 1; k < 200; ++k) {
			const double hx = 0.013 * k;
			auto A = SparseMatrix::Laplacian2D<double>(6, 6, hx, 1.7 * hx);
			REQUIRE(AutoSolver<double>::isDiagonallyDominantWithPositiveDiagonal(A));
			// Free boundary: every row sums to zero, so the matrix is singular
			for (int i = 0; i < A.rows(); ++i) {
				double sum = 0;
				for (int m = A.rowPointers()[i]; m < A.rowPointers()[i + 1]; ++m)
					if (A.colIndices()[m] != i) sum -= A.values()[m];
				A.set(i, i, sum);
			}
			REQUIRE_FALSE(AutoSolver<double>::isDiagonallyDominantWithPositiveDiagonal(A));
		}
	}

	TEST_CASE("CSC checks indices and keeps stored zeros; norms report NaN", "[sparse][csc]")
	{
		const SparseMatrix::SparseMatrixCSC<double> A(2, 3, {0, 1, 2}, {0, 1, 1}, {0, 2, 2, 3});
		auto csr = A.toCSR();
		CHECK(csr.nnz() == 3);
		CHECK(csr(1, 0) == 1);
		CHECK(csr(1, 2) == 2);
		CHECK_NOTHROW(csr.set(0, 0, 5));
		CHECK_THROWS_AS(A(2, 0), MatrixAccessBoundsError);
		CHECK_THROWS_AS(A(0, 3), MatrixAccessBoundsError);
		CHECK_THROWS_AS(A(-1, 0), MatrixAccessBoundsError);
		CHECK_THROWS_AS(csr.diagonal(2), MatrixAccessBoundsError);

		const auto bad = Dense2(1, std::numeric_limits<double>::quiet_NaN(), 3, 1);
		CHECK(std::isnan(bad.NormInf()));
		CHECK(std::isnan(bad.Norm1()));
	}
}
