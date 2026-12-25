/**
 * @file runGovernorTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT governor tests.
 */

#include "GovernorTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::GovernorTests  test;

  result += test.tgov1();
  result += test.gastPti();
  result += test.hygov();
  result += test.ieeeg1();
  result += test.ggov1();

  return result.summary();
}
