/**
 * @file StateData.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT operating points from JSON state files.
 */

#include "StateData.hpp"

#include <fstream>
#include <stdexcept>

#include "StateJSONParser.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Read an operating point in the JSON state format.
     * @param[in,out] stream State file contents.
     * @return Initial values by bus number and device ID.
     * @throws std::invalid_argument for a malformed entry.
     */
    StateData<> parseState(std::istream& stream)
    {
      return json::parse(stream).get<StateData<>>();
    }

    /**
     * @brief Read an operating point from a state file.
     * @param[in] file Path of the state file.
     * @return Initial values by bus number and device ID.
     * @throws std::runtime_error if the file cannot be opened.
     */
    StateData<> parseState(const std::filesystem::path& file)
    {
      std::ifstream stream(file);
      if (!stream)
      {
        throw std::runtime_error("Could not open file " + file.string());
      }
      return parseState(stream);
    }
  } // namespace EMT
} // namespace GridKit
