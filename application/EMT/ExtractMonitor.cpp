/**
 * @file ExtractMonitor.cpp
 * @brief Stream selected columns from a rank-local binary monitor as wide CSV.
 */
#include <bit>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char** argv)
{
  try
  {
    if (argc < 2)
    {
      throw std::invalid_argument("ExtractMonitor samples.bin [column ...]");
    }
    std::ifstream input(argv[1], std::ios::binary);
    std::string   header;
    if (!std::getline(input, header) || header != "GKMON1" || !std::getline(input, header) || input.eof())
    {
      throw std::invalid_argument("Missing binary monitor header");
    }

    std::set<std::string> requested(argv + 2, argv + argc);
    const bool            all = requested.empty();
    std::istringstream    names(header);
    std::vector<bool>     selected;
    std::string           name;
    std::string           columns;
    while (std::getline(names, name, ','))
    {
      if (name.empty() || (selected.empty() && name != "t"))
      {
        throw std::invalid_argument("Invalid monitor column");
      }
      const bool keep = requested.erase(name) > 0 || selected.empty() || all;
      if (keep)
      {
        if (!columns.empty())
        {
          columns += ',';
        }
        columns += name;
      }
      selected.push_back(keep);
    }
    if (selected.empty() || !requested.empty())
    {
      throw std::invalid_argument("Empty header or unknown monitor column");
    }

    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    std::cout << columns << '\n'
              << std::scientific << std::setprecision(std::numeric_limits<double>::digits10 + 1);
    std::vector<uint64_t> previous(selected.size());
    input.exceptions(std::ios::badbit | std::ios::failbit);
    while (input.peek() != std::char_traits<char>::eof())
    {
      for (size_t k = 0; k < previous.size(); ++k)
      {
        const int bytes = input.get();
        if (bytes < 0 || bytes > 8)
        {
          throw std::runtime_error("Invalid binary monitor record");
        }
        for (int i = 0; i < bytes; ++i)
        {
          previous[k] ^= static_cast<uint64_t>(input.get()) << (8 * i);
        }
        if (selected[k])
        {
          if (k)
          {
            std::cout << ',';
          }
          std::cout << std::bit_cast<double>(previous[k]);
        }
      }
      std::cout << '\n';
    }
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
