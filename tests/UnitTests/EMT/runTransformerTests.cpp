/**
 * @file runTransformerTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT transformer tests.
 */

#include "TransformerTests.hpp"

int main()
{
  GridKit::Testing::TestingResults   result;
  GridKit::Testing::TransformerTests test;

  result += test.residual();
  result += test.sinusoidalState();
  result += test.deadState();

  return result.summary();
}
