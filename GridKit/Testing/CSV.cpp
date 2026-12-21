#include <cassert>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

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

    std::unique_ptr<ErrorSet> compareCSV(const std::string& f_test,
                                         const std::string& f_ref,
                                         ErrorType          error_type,
                                         double             abs_threshold)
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

      if (labels_a.size() != labels_b.size())
      {
        Log::error() << "Files \"" << f_test << "\" and \"" << f_ref
                     << "\" have different number of variables." << std::endl;
      }

      // Create error set
      auto var_labels = std::span{next(begin(labels_a)), end(labels_a)};
      auto err        = makeErrorSet(error_type, var_labels, abs_threshold);

      // A repeated reference time has no unique value to compare against.
      std::unordered_map<double, std::size_t> reference_counts;
      const auto                              data_start = ifs_ref.tellg();
      for (double time; ifs_ref >> time;)
      {
        ++reference_counts[time];
        ifs_ref.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      }
      ifs_ref.clear();
      ifs_ref.seekg(data_start);

      // The two files can have different numbers of samples at a discontinuity.
      auto nextSample = [&](std::ifstream& file) -> std::optional<OutputAtTime>
      {
        std::string line;
        while (std::getline(file, line))
        {
          OutputAtTime sample(Tokenizer<double>(line, ',')());
          const auto   count = reference_counts.find(sample.t);
          if (count == reference_counts.end() || count->second == 1)
          {
            return sample;
          }
        }
        return std::nullopt;
      };

      while (true)
      {
        const auto d_test = nextSample(ifs_test);
        const auto d_ref  = nextSample(ifs_ref);
        if (!d_test || !d_ref)
        {
          if (d_test || d_ref)
          {
            Log::error() << "Files \"" << f_test << "\" and \"" << f_ref
                         << "\" have different lengths." << std::endl;
          }
          break;
        }

        err->push(*d_test, *d_ref);
      }

      err->wrap();

      return err;
    }

  } // namespace Testing
} // namespace GridKit
