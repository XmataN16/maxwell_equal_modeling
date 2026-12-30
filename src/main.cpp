#include <iomanip>
#include <iostream>

int main()
{
    // Диэлектрическая проницаемость вакуума (электрическая постоянная), Ф/м.
    // CODATA 2022: eps_0 = 8.8541878188(14) * 10^-12 Ф/м.
    constexpr double epsilon_0 = 8.8541878188e-12;

    std::cout << "Hello, World!\n";
    std::cout << "epsilon_0 = " << std::setprecision(11) << epsilon_0 << " F/m\n";

    return 0;
}
