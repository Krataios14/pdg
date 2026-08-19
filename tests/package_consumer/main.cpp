#include <pdg/linalg.hpp>

#include <cmath>

int main()
{
    const double values[] = {3.0, 4.0};
    return std::abs(pdg::norm2(values, 2) - 5.0) < 1e-12 ? 0 : 1;
}
