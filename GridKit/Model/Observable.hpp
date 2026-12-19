#pragma once

#include <functional>
#include <string_view>
#include <vector>

namespace GridKit
{
  namespace Model
  {
    /// A source of named quantities that can be sampled at solver output times.
    class Observable
    {
    public:
      using GetterT = std::function<double()>;

      /// Names and getters borrow from the model and remain valid while it is alive.
      struct Entry
      {
        std::string_view device_class;
        std::string_view id;
        std::string_view variable;
        GetterT          value;
      };

      virtual ~Observable() = default;

      virtual bool empty() const = 0;

      /// Collect the selected getters in output order without sampling them.
      virtual void collectEntries(std::vector<Entry>& entries) const = 0;
    };
  } // namespace Model
} // namespace GridKit
