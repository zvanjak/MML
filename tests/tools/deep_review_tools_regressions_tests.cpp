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
