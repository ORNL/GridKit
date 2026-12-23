#include "IpoptTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::IpoptTests     test;

  result += test.reference();
  result += test.solve();
  result += test.multipliers();
  result += test.marginalPrices();
  result += test.steadyState();

  return result.summary();
}
