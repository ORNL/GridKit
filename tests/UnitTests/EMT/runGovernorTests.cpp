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

  return result.summary();
}
