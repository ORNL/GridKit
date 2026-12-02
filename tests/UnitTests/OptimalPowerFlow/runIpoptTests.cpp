#include "IpoptTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::IpoptTests     test;

  result += test.reference();
  result += test.multipliers();
  result += test.genrou();
  result += test.controllers();
  result += test.valveLimit();
  result += test.machines();
  result += test.plant();

  return result.summary();
}
