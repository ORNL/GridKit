/**
 * @file Delay.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT transport delay.
 */

#pragma once

#include <deque>
#include <limits>
#include <span>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief One transport delay of the entries of a vector.
     *
     * The operator has no variables. It keeps the input at the accepted steps
     * back to the oldest value that a later step can read. A step longer than
     * the delay reads its own trial value, so the delay does not limit the step.
     */
    template <typename real_type, typename index_type>
    class Delay
    {
      using RealT = real_type;
      using IdxT  = index_type;

    public:
      Delay(RealT tau, IdxT size);

      InitialValue<RealT> initialize(const InitialValue<RealT>& u);

      void  accept(RealT t, bool restart, std::span<const RealT> value, std::span<const RealT> slope);
      RealT read(RealT t, std::span<RealT> known) const;

      RealT nextArrival() const;
      bool  applyArrival(RealT t);

    private:
      /// Input at an accepted step
      struct Knot
      {
        RealT              t{ZERO<RealT>};
        bool               corner{false}; ///< Whether the slope is not that of the solution
        std::vector<RealT> value;
        std::vector<RealT> slope;
      };

      /// Time at which the output jumps or turns
      struct Arrival
      {
        RealT time;
        bool  jump;
        RealT start; ///< Time from which the steps follow the turn
      };

      static RealT roundoff(RealT t);

      void interpolate(const Knot& a, const Knot& b, RealT t, std::span<RealT> known) const;

      RealT               tau_{ZERO<RealT>}; ///< Delay [s]
      InitialValue<RealT> u_;                ///< Input before the initial time
      std::deque<Knot>    knots_;
      std::deque<Arrival> arrivals_;
      RealT               right_{-std::numeric_limits<RealT>::infinity()}; ///< Time of the last applied arrival, read after its jump
    };
  } // namespace EMT
} // namespace GridKit
