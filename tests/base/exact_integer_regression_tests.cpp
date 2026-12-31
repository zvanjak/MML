#include <mml/base/ExactInteger.h>

#include <catch2/catch_test_macros.hpp>
#include <climits>
#include <cstdint>
#include <limits>
#include <vector>

namespace MML::Tests::Base::ExactIntegerRegression {

TEST_CASE("Exact shared preoperation signed arithmetic boundaries", "[exact-integer]") {
	using namespace ExactInteger;
	REQUIRE(Add(LLONG_MIN, 0) == LLONG_MIN);
	REQUIRE(Add(LLONG_MIN, LLONG_MAX) == -1);
	REQUIRE(Add(LLONG_MAX - 1, 1) == LLONG_MAX);
	REQUIRE_THROWS_AS(Add(LLONG_MAX, 1), DomainError);
	REQUIRE_THROWS_AS(Add(LLONG_MIN, -1), DomainError);
	REQUIRE(Subtract(LLONG_MIN, LLONG_MIN) == 0);
	REQUIRE(Subtract(-1, LLONG_MIN) == LLONG_MAX);
	REQUIRE_THROWS_AS(Subtract(0, LLONG_MIN), DomainError);
	REQUIRE_THROWS_AS(Subtract(LLONG_MIN, 1), DomainError);
	REQUIRE(Multiply(LLONG_MIN, 1) == LLONG_MIN);
	REQUIRE(Multiply(LLONG_MIN, 0) == 0);
	REQUIRE(Multiply(-LLONG_MAX, -1) == LLONG_MAX);
	REQUIRE(Multiply(LLONG_MIN / 2, 2) == LLONG_MIN);
	REQUIRE_THROWS_AS(Multiply(LLONG_MIN, -1), DomainError);
	REQUIRE_THROWS_AS(Multiply(LLONG_MIN, 2), DomainError);
	REQUIRE_THROWS_AS(Multiply(LLONG_MAX, -2), DomainError);
	REQUIRE_THROWS_AS(Multiply(-LLONG_MAX, -2), DomainError);
}

#if defined(__SIZEOF_INT128__)
TEST_CASE("Exact portable two limb arithmetic agrees with native int128", "[exact-integer][int128]") {
	using U128 = unsigned __int128;
	std::uint64_t state = 0x7349a2b8c117d053ULL;
	auto next = [&]() {
		state ^= state << 13; state ^= state >> 7; state ^= state << 17;
		return state;
	};
	for (int i = 0; i < 2000; ++i) {
		const auto a = next(), b = next(), d = next() | std::uint64_t{1};
		const auto expected = static_cast<U128>(a) * b;
		const auto actual = ExactInteger::WideUnsigned::Product(a, b);
		REQUIRE(actual.high == static_cast<std::uint64_t>(expected >> 64));
		REQUIRE(actual.low == static_cast<std::uint64_t>(expected));
		std::uint64_t remainder;
		const auto quotient = actual.Divide(d, remainder);
		REQUIRE(quotient.high == static_cast<std::uint64_t>((expected / d) >> 64));
		REQUIRE(quotient.low == static_cast<std::uint64_t>(expected / d));
		REQUIRE(remainder == static_cast<std::uint64_t>(expected % d));
		// Advance the original oracle stream for the two extension-only denominators.
		(void)next(); (void)next();
	}
}
#endif

} // namespace MML::Tests::Base::ExactIntegerRegression
