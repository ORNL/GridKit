/**
 * @file runMmcTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT modular multilevel converter tests.
 */

#include "MmcTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::MmcTests       test;

  result += test.sinusoidalState();
  result += test.cells();
  result += test.grouped();
  result += test.invalidData();

  return result.summary();
}
