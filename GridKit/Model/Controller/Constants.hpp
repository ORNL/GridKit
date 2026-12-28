/**
 * @file Constants.hpp
 * @brief Constants shared by controller models.
 */

#pragma once

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Lower bound in seconds for time constants of active lag blocks.
      template <typename real_type>
      inline constexpr real_type TIME_CONSTANT_MINIMUM = 1.0e-3;
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
