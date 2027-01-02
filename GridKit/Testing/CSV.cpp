#include <algorithm>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

#include <GridKit/Testing/CSV.hpp>
#include <GridKit/Testing/OutputAtTime.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Testing
  {

    using Log = ::GridKit::Utilities::Logger;

    std::ifstream checkOpenFile(const std::string& f)
    {
      if (!std::filesystem::exists(f))
      {
        Log::error() << "\n\tFile \"" << f << "\" does not exist." << std::endl;
        throw std::runtime_error("file not found");
      }
      std::ifstream ifs(f);
      if (!ifs)
      {
        Log::error() << "\n\tCould not open file \"" << f
                     << "\" for input." << std::endl;
        throw std::runtime_error("Failed to open file");
      }
      return ifs;
    }

    std::unique_ptr<ErrorSet> compareCSV(const std::string&      f_test,
                                         const std::string&      f_ref,
                                         ErrorType               error_type,
                                         double                  abs_threshold,
                                         std::span<const double> transition_times)
    {
      // Open files and read labels
      auto ifs_test = checkOpenFile(f_test);
      auto ifs_ref  = checkOpenFile(f_ref);

      std::string line_test;
      std::getline(ifs_test, line_test);
      auto labels_a = Tokenizer<>(line_test, ',')();

      std::string line_ref;
      std::getline(ifs_ref, line_ref);
      auto labels_b = Tokenizer<>(line_ref, ',')();

      if (labels_a.size() < 2 || labels_a.size() != labels_b.size())
      {
        throw std::runtime_error(std::format(
            "Expected matching CSV columns in {} and {}", f_test, f_ref));
      }

      // Create error set
      auto var_labels = std::span{next(begin(labels_a)), end(labels_a)};
      auto err        = makeErrorSet(error_type, var_labels, abs_threshold);

      const auto read = [columns = labels_a.size()](std::istream& file)
          -> std::optional<OutputAtTime>
      {
        std::string line;
        if (!std::getline(file, line))
        {
          return std::nullopt;
        }
        const Tokenizer<double> row(line, ',');
        if (row().size() != columns)
        {
          throw std::runtime_error("CSV row does not match the header");
        }
        return OutputAtTime{row()};
      };

      auto test = read(ifs_test);
      auto ref  = read(ifs_ref);
      while (test && ref)
      {
        const auto d_test = std::move(*test);
        const auto d_ref  = std::move(*ref);
        if (!isEqual(d_test.t, d_ref.t, 1.0e-6))
        {
          throw std::runtime_error(std::format(
              "CSV sample times differ at {} and {}", d_test.t, d_ref.t));
        }

        test = read(ifs_test);
        ref  = read(ifs_ref);

        // Skip a reference jump only when the test has a single sample there.
        if (ref && ref->t == d_ref.t && (!test || test->t != d_test.t)
            && std::ranges::find(transition_times, d_test.t) != transition_times.end())
        {
          ref = read(ifs_ref);
          continue;
        }

        err->push(d_test, d_ref);
      }
      if (test || ref)
      {
        throw std::runtime_error(std::format(
            "Files {} and {} have different lengths", f_test, f_ref));
      }

      err->wrap();

      return err;
    }

  } // namespace Testing
} // namespace GridKit
