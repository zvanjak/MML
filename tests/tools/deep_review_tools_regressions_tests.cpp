// Regressions for the bugs of saving, loading and printing found by the review for Release 2.1.
#include "../TestPrecision.h"
#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/base/Function.h>
#include <mml/tools/ConsolePrinter.h>
#include <mml/tools/DataLoader.h>
#include <mml/tools/Persistence.h>
#include <mml/tools/Serializer.h>
#endif
#include <catch2/catch_all.hpp>
#include <limits>
#include <sstream>

using namespace MML;
using namespace MML::Persistence;

TEST_CASE("Review21 - Text matrices keep nan and infinity", "[persistence][review21]") {
	const Real nan = std::numeric_limits<Real>::quiet_NaN(), inf = std::numeric_limits<Real>::infinity();
	for (auto format : {Format::Text, Format::CSV}) {
		const Matrix<Real> saved(2, 2, {nan, -inf, Real(1.5), inf});
		Matrix<Real> loaded;
		std::stringstream stream;
		REQUIRE(Save(stream, saved, format).success);
		REQUIRE(Load(stream, loaded, format).success);
		REQUIRE(loaded.rows() == 2);
		CHECK(std::isnan(loaded(0, 0)));
		CHECK(loaded(0, 1) == -inf);
		CHECK(loaded(1, 0) == Real(1.5));
		CHECK(loaded(1, 1) == inf);
	}
}

TEST_CASE("Review21 - A matrix that cannot be read leaves the target unchanged", "[persistence][review21]") {
	auto rejected = [](const char* text, Format format) {
		std::stringstream stream(text);
		Matrix<Real> target(1, 1, {7});
		const bool failed = !Load(stream, target, format).success;
		return failed && target.rows() == 1 && target.cols() == 1 && target(0, 0) == 7;
	};
	CHECK(rejected("1.5abc,2\n", Format::CSV));
	CHECK(rejected("1 2\n1.5abc 2\n", Format::Text));
	CHECK(rejected("100000 100000\n1 2", Format::Text)); // the header promises far more than the file holds
}

TEST_CASE("Review21 - Byte order mark, blank lines and many rows", "[persistence][review21]") {
	std::stringstream csv(std::string("\xEF\xBB\xBF") + "1,2\r\n\r\n3,4\r\n\n");
	Matrix<Real> small;
	REQUIRE(Load(csv, small, Format::CSV).success);
	REQUIRE(small.rows() == 2);
	CHECK(small(0, 0) == 1);
	CHECK(small(1, 1) == 4);

	Matrix<Real> tall(100001, 1), loaded;
	tall(100000, 0) = 5;
	std::stringstream text;
	REQUIRE(Save(text, tall, Format::Text).success);
	REQUIRE(Load(text, loaded, Format::Text).success);
	REQUIRE(loaded.rows() == 100001);
	CHECK(loaded(100000, 0) == 5);
}

TEST_CASE("Review21 - Loaded numbers turn into text without loss", "[dataloader][review21]") {
	const auto data = Data::LoadFromCSVString("x\n1234567.5\n0.125\n");
	CHECK(std::stod(data.columns[0].GetAsString(0)) == 1234567.5);
	CHECK(std::stod(data.columns[0].GetAsString(1)) == 0.125);
}

TEST_CASE("Review21 - Table export quotes separators and line breaks", "[console-printer][review21]") {
	TablePrinter<std::string, std::string> table("name", {"value"});
	table.addRow("x\ty", {"1\n2"});
	std::ostringstream tsv, markdown;
	table.exportTo(tsv, ExportFormat::TSV);
	CHECK(tsv.str().find("\"x\ty\"") != std::string::npos);
	table.exportTo(markdown, ExportFormat::Markdown);
	CHECK(markdown.str().find("1<br>2") != std::string::npos);
}

TEST_CASE("Review21 - Serializer restores the format of the caller's stream", "[serializer][review21]") {
	std::ostringstream stream;
	stream.precision(3);
	const RealFunction f([](Real x) { return x / 3; });
	REQUIRE(Serializer::SaveRealFunc(stream, f, "third", 0, 1, 3).success);
	CHECK(stream.precision() == 3);
}

TEST_CASE("Review21 - A row of empty fields is kept in tab-separated data", "[dataloader][review21]") {
	const auto data = Data::LoadFromCSVString("a\tb\n1\t2\n\t\n3\t4\n\n", '\t');
	REQUIRE(data.NumRows() == 3);
	CHECK(data["a"].GetAsString(0) == "1");
	CHECK(data["a"].IsMissing(1));
	CHECK(data["b"].IsMissing(1));
	CHECK(data["b"].GetAsString(2) == "4");
}

TEST_CASE("Review21 - Very long numbers do not overflow the stack", "[dataloader][review21]") {
	const std::string digits(200000, '1');
	const auto data = Data::LoadFromCSVString("x,t\n0." + digits + ",12:30:00." + digits + "\n");
	CHECK(data["x"].type == Data::ColumnType::REAL);
	CHECK(data["t"].type == Data::ColumnType::STRING);

	for (const char* number : {"1", "-1.", "+.5", "1.5", "1e5", "-2.5E-3"})
		CHECK((Data::Detail::IsRealToken(number)));
	for (const char* text : {"", "+", ".", "1e", "1e+", "e5", ".e5", "1.5x", "1.2.3", "--1", "inf"})
		CHECK_FALSE(Data::Detail::IsRealToken(text));
}

TEST_CASE("Review21 - Sampled functions are evaluated up to the end of the range, not past it", "[persistence][review21]") {
	const Real first = Real(0.1), last = Real(0.7);
	const RealFunctionFromStdFunc f([last](Real x) { return std::sqrt(last - x); }); // NaN for x > last
	for (int count = 2; count < 2000; ++count) {
		std::stringstream stream;
		SampledRealFunctionData loaded;
		const bool saved = SaveSampledFunction(stream, f, "f", SampleGrid{first, last, count}).success;
		const bool ends = saved && LoadSampledFunctionData(stream, loaded).success
			&& loaded.nodes[0] == first && loaded.nodes[count - 1] == last;
		if (!ends) FAIL("Wrong samples for " << count << " points");
	}
}

TEST_CASE("Review21 - An empty matrix saved as text can be loaded", "[persistence][review21]") {
	const Matrix<Real> empty(0, 0);
	Matrix<Real> loaded(1, 1, {7});
	std::stringstream stream;
	REQUIRE(Save(stream, empty, Format::Text).success);
	REQUIRE(Load(stream, loaded, Format::Text).success);
	CHECK(loaded.rows() == 0);
	CHECK(loaded.cols() == 0);
}

TEST_CASE("Review21 - A vector is unchanged by a binary load that fails", "[persistence][review21]") {
	std::stringstream realStream, complexStream;
	REQUIRE(SaveBinary(realStream, Vector<Real>{1, 2, 3}).success);
	REQUIRE(SaveBinary(complexStream, std::vector<std::complex<double>>{{1, 2}, {3, 4}}).success);
	const std::string real = realStream.str(), complex = complexStream.str();

	std::istringstream shortReal(real.substr(0, real.size() - 1)), shortComplex(complex.substr(0, complex.size() - 1));
	Vector<Real> realTarget{7};
	std::vector<std::complex<double>> complexTarget{{7, 8}};
	CHECK_FALSE(LoadBinary(shortReal, realTarget).success);
	REQUIRE(realTarget.size() == 1);
	CHECK(realTarget[0] == 7);
	CHECK_FALSE(LoadBinary(shortComplex, complexTarget).success);
	REQUIRE(complexTarget.size() == 1);
	CHECK(complexTarget[0] == std::complex<double>(7, 8));
}
