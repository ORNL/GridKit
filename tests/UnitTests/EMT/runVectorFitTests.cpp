/**
 * @file runVectorFitTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT VectorFit operator tests.
 */

#include "VectorFitTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::VectorFitTests test;

  result += test.conjugatePoles();
  result += test.invalidData();
  result += test.operatorDevice();

  return result.summary();
}
