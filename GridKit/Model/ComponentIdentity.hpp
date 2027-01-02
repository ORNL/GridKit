/**
 * @file ComponentIdentity.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Class and case ID of a device.
 */

#pragma once

#include <string>

namespace GridKit
{
  namespace Model
  {
    /// Identifies a device or bus of a case. State files use the ID alone.
    struct ComponentIdentity
    {
      std::string device_class;          ///< Name given by the manifest
      std::string disambiguation_string; ///< ID of the device or number of the bus

      /// Device class and ID, such as "LoadZ_LD1", for component lookups
      std::string label() const
      {
        return device_class + "_" + disambiguation_string;
      }
    };
  } // namespace Model
} // namespace GridKit
