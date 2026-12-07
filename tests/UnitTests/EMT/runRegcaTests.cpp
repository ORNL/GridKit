/**
 * @file runRegcaTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT renewable energy generator/converter tests.
 */

#include "RegcaTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::RegcaTests     test;

  result += test.residual();
  result += test.sinusoidalState();

  return result.summary();
}
