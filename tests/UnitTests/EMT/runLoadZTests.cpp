/**
 * @file runLoadZTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT impedance load tests.
 */

#include "LoadZTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::LoadZTests     test;

  result += test.residual();

  return result.summary();
}
