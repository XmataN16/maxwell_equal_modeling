#include <exception>
#include <iostream>

#include "test_framework.hpp"

namespace test {

std::vector<Case>& registry() {
    static std::vector<Case> cases;
    return cases;
}

}  // namespace test

int main() {
    std::size_t passed = 0;
    std::size_t failed = 0;

    for (const test::Case& test_case : test::registry()) {
        try {
            test_case.function();
            std::cout << "[PASS] " << test_case.name << '\n';
            ++passed;
        } catch (const std::exception& error) {
            std::cerr << "[FAIL] " << test_case.name << ": " << error.what() << '\n';
            ++failed;
        } catch (...) {
            std::cerr << "[FAIL] " << test_case.name << ": unknown exception\n";
            ++failed;
        }
    }

    std::cout << "\n" << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
