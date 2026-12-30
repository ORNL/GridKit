#include "ComponentRegistryTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;

  GridKit::Testing::ComponentRegistryTests<double, size_t> test;

  result += test.library();
  result += test.conversion();
  result += test.addModel();

  return result.summary();
}
