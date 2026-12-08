/**
 * @file runEnzymeGpuTests.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include "EnzymeGpuTests.hpp"

int main()
{
  GridKit::Testing::TestingResults                 result;
  GridKit::Testing::EnzymeGpuTests<double, size_t> test;

  result += test.scalarFunction();

  return result.summary();
}
