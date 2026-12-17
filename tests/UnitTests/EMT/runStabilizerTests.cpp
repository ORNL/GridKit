/**
 * @file runStabilizerTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT power system stabilizer tests.
 */

#include "StabilizerTests.hpp"

int main()
{
  GridKit::Testing::TestingResults  result;
  GridKit::Testing::StabilizerTests test;

  result += test.ieeest();

  return result.summary();
}
