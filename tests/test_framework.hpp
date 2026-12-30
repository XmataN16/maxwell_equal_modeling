#pragma once

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace test {

struct Case {
    std::string name;
    void (*function)();
};

class Failure : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

std::vector<Case>& registry();

struct Registrar {
    Registrar(const char* name, void (*function)()) {
        registry().push_back(Case{name, function});
    }
};

template <typename T>
std::string to_text(const T& value) {
    std::ostringstream out;
    out << value;
    return out.str();
}

}  // namespace test

#define TEST_CASE(name)                                                  \
    static void name();                                                  \
    static ::test::Registrar registrar_##name(#name, &name);             \
    static void name()

#define CHECK(expression)                                                                     \
    do {                                                                                      \
        if (!(expression)) {                                                                  \
            throw ::test::Failure(std::string(__FILE__) + ":" + std::to_string(__LINE__) +    \
                                  ": CHECK(" #expression ") failed");                         \
        }                                                                                     \
    } while (false)

#define CHECK_EQ(actual, expected)                                                            \
    do {                                                                                      \
        const auto& actual_value = (actual);                                                  \
        const auto& expected_value = (expected);                                              \
        if (!(actual_value == expected_value)) {                                              \
            throw ::test::Failure(std::string(__FILE__) + ":" + std::to_string(__LINE__) +    \
                                  ": CHECK_EQ(" #actual ", " #expected ") failed: " +         \
                                  ::test::to_text(actual_value) + " != " +                    \
                                  ::test::to_text(expected_value));                           \
        }                                                                                     \
    } while (false)

#define CHECK_NEAR(actual, expected, tolerance)                                               \
    do {                                                                                      \
        const double actual_value = static_cast<double>(actual);                              \
        const double expected_value = static_cast<double>(expected);                          \
        const double tolerance_value = static_cast<double>(tolerance);                        \
        if (!(std::abs(actual_value - expected_value) <= tolerance_value)) {                  \
            throw ::test::Failure(std::string(__FILE__) + ":" + std::to_string(__LINE__) +    \
                                  ": CHECK_NEAR(" #actual ", " #expected ") failed: " +       \
                                  ::test::to_text(actual_value) + " vs " +                    \
                                  ::test::to_text(expected_value) + " (tolerance " +          \
                                  ::test::to_text(tolerance_value) + ")");                    \
        }                                                                                     \
    } while (false)

#define CHECK_THROWS_AS(expression, ExceptionType)                                            \
    do {                                                                                      \
        bool caught = false;                                                                  \
        try {                                                                                 \
            (void)(expression);                                                               \
        } catch (const ExceptionType&) {                                                      \
            caught = true;                                                                    \
        } catch (...) {                                                                       \
        }                                                                                     \
        if (!caught) {                                                                        \
            throw ::test::Failure(std::string(__FILE__) + ":" + std::to_string(__LINE__) +    \
                                  ": expected " #ExceptionType " from " #expression);         \
        }                                                                                     \
    } while (false)

#define CHECK_THROWS(expression)                                                              \
    do {                                                                                      \
        bool caught = false;                                                                  \
        try {                                                                                 \
            (void)(expression);                                                               \
        } catch (...) {                                                                       \
            caught = true;                                                                    \
        }                                                                                     \
        if (!caught) {                                                                        \
            throw ::test::Failure(std::string(__FILE__) + ":" + std::to_string(__LINE__) +    \
                                  ": expected an exception from " #expression);               \
        }                                                                                     \
    } while (false)
