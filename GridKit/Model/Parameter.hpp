/**
 * @file Parameter.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Parameter of model data.
 */

#pragma once

namespace GridKit
{
  namespace Model
  {
    /// Parameter `key` of the model data, and its member
    template <typename KeyT, typename DataT, typename MemberT>
    struct Parameter
    {
      KeyT    key;
      MemberT DataT::* member;
    };

    /// Clang 16 has no aggregate deduction
    template <typename KeyT, typename DataT, typename MemberT>
    Parameter(KeyT, MemberT DataT::*) -> Parameter<KeyT, DataT, MemberT>;
  } // namespace Model
} // namespace GridKit
