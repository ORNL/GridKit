
/**
 * @file FileIO.hpp
 * @author Slaven Peles <slaven.peles@pnnl.gov>
 *
 * Utilities for reading tabulated data.
 *
 */
#pragma once

#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/String.hpp>

namespace GridKit
{
  namespace Utilities
  {
    using CSVData = std::map<std::string, std::vector<double>>;

    /// Read numeric columns by name from a CSV with an unquoted header.
    inline CSVData readCSV(std::istream& stream, const std::string& name = "CSV")
    {
      std::string line;
      std::getline(stream, line);
      line = strip(line);
      if (line.empty() || line.back() == ',')
      {
        throw std::invalid_argument(name + " requires named columns");
      }

      CSVData                            data;
      std::vector<CSVData::mapped_type*> columns;
      std::istringstream                 header(line);
      for (std::string field; std::getline(header, field, ',');)
      {
        field = strip(field);
        if (field.empty() || data.contains(field))
        {
          throw std::invalid_argument(std::format("{} has invalid or repeated column '{}'", name, field));
        }
        columns.push_back(&data[field]);
      }

      std::size_t row = 1;
      while (std::getline(stream, line))
      {
        ++row;
        std::istringstream fields(line);
        for (auto* column : columns)
        {
          double value;
          if (!(fields >> value) || !std::isfinite(value))
          {
            throw std::invalid_argument(std::format("{} row {} requires finite numeric fields", name, row));
          }
          column->push_back(value);
          fields >> std::ws;
          if (column != columns.back() && fields.get() != ',')
          {
            throw std::invalid_argument(std::format("{} row {} requires {} fields", name, row, columns.size()));
          }
        }
        if (!fields.eof())
        {
          throw std::invalid_argument(std::format("{} row {} has extra fields", name, row));
        }
      }
      if (stream.bad() || row == 1)
      {
        throw std::invalid_argument(name + " requires numeric data");
      }
      return data;
    }

    inline CSVData readCSV(const std::filesystem::path& path)
    {
      std::ifstream file(path);
      if (!file)
      {
        throw std::runtime_error("Cannot open CSV file " + path.string());
      }
      return readCSV(file, path.string());
    }
  } // namespace Utilities

  /**
   * @brief Reads in an input stream of tabulated data
   *
   * @todo needs to return int for file error codes
   *
   * @tparam ScalarT
   * @param[out] table object in memory where the data from the input stream is
   * @param[in] idata input stream containing space- and newline-separated data
   * @param[out] ti initial time returned
   * @param[out] tf final time returned
   *
   * @pre Input stream should read space separated data. Rows are separated
   * by new line. Each row od data must have the same number of entries. The
   * first column of the data represents time and other columns time dependent
   * variables.
   */
  template <typename ScalarT>
  void setLookupTable(std::vector<std::vector<ScalarT>>& table,
                      std::istream&                      idata,
                      ScalarT&                           ti,
                      ScalarT&                           tf)
  {
    std::string line;
    int         oldwordcount = -1;
    while (std::getline(idata, line))
    {
      std::istringstream  iss(line);
      double              word;
      int                 wordcount = 0;
      std::vector<double> row;
      while (iss >> word)
      {
        row.push_back(word);
        ++wordcount;
      }
      table.push_back(std::move(row));
      if (oldwordcount != -1)
      {
        if (oldwordcount != wordcount)
        {
          ::GridKit::Utilities::Logger::error() << "Corrupted input data!\n";
          return;
        }
      }
      else
      {
        oldwordcount = wordcount;
      }
    }

    size_t N = table.size();
    if (N == 0)
    {
      // do nothing
    }
    else if (N == 1)
    {
      ti = table[0][0];
      tf = table[0][0];
    }
    else
    {
      ti = table[0][0];
      tf = table[N - 1][0];
    }
  }

  template <typename ScalarT>
  void printLookupTable(std::vector<std::vector<ScalarT>> const& table)
  {
    for (size_t i = 0; i < table.size(); ++i)
    {
      for (size_t j = 0; j < table[i].size(); ++j)
      {
        std::cout << table[i][j] << " ";
      }
      std::cout << "\n";
    }
  }
} // namespace GridKit
