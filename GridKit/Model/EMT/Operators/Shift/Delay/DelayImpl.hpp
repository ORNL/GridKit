/**
 * @file DelayImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT transport delay.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a delay whose input is zero until it is initialized.
     *
     * @param[in] tau Delay [s].
     * @param[in] size Number of entries of the input.
     */
    template <typename real_type, typename index_type>
    Delay<real_type, index_type>::Delay(RealT tau, IdxT size)
      : tau_(tau)
    {
      initialize({ZERO<RealT>, std::vector<std::complex<RealT>>(size)});
    }

    /// Difference below which two times are equal
    template <typename real_type, typename index_type>
    typename Delay<real_type, index_type>::RealT Delay<real_type, index_type>::roundoff(RealT t)
    {
      constexpr RealT ULPS = 100.0;
      return ULPS * std::numeric_limits<RealT>::epsilon() * std::abs(t);
    }

    /**
     * @brief Start the history at time zero from the input before it.
     *
     * @param[in] u Input up to the initial time.
     * @return Output at the initial time.
     */
    template <typename real_type, typename index_type>
    InitialValue<real_type> Delay<real_type, index_type>::initialize(const InitialValue<RealT>& u)
    {
      u_     = u;
      right_ = -std::numeric_limits<RealT>::infinity();
      arrivals_.clear();
      knots_.assign(1, Knot{});

      Knot& first = knots_.front();
      auto  y     = u;
      for (auto& value : y.values)
      {
        first.value.push_back(value.real());
        first.slope.push_back(-u.omega * value.imag());
        value *= std::polar(ONE<RealT>, -u.omega * tau_);
      }
      return y;
    }

    /// Next time at which the output jumps or turns, infinity if there is none
    template <typename real_type, typename index_type>
    typename Delay<real_type, index_type>::RealT Delay<real_type, index_type>::nextArrival() const
    {
      if (arrivals_.empty())
      {
        return std::numeric_limits<RealT>::infinity();
      }
      return arrivals_.front().time;
    }

    /**
     * @brief Read the output after its jump from here on.
     *
     * @param[in] t Time of the arrival.
     * @return Whether the output jumps.
     */
    template <typename real_type, typename index_type>
    bool Delay<real_type, index_type>::applyArrival(RealT t)
    {
      bool jump = false;
      right_    = t;
      while (nextArrival() <= t + roundoff(t))
      {
        jump = jump || arrivals_.front().jump;
        arrivals_.pop_front();
      }
      return jump;
    }

    /**
     * @brief Add the input at an accepted step.
     *
     * A restart at the last accepted time adds the input after its jump. An
     * input that turns within a delay adds an arrival, since a later step
     * could pass over the whole pulse.
     *
     * @param[in] t Time of the step.
     * @param[in] restart Whether the integration restarts at `t`.
     * @param[in] value,slope Input and its derivative.
     *
     * @throws std::logic_error if `t` does not follow the last step.
     */
    template <typename real_type, typename index_type>
    void Delay<real_type, index_type>::accept(RealT t, bool restart, std::span<const RealT> value, std::span<const RealT> slope)
    {
      if (knots_.empty() || (restart && t != knots_.back().t) || (!restart && t <= knots_.back().t))
      {
        throw std::logic_error("Delay: an accepted step must follow the last one");
      }

      // Keep the two knots around the oldest value that a step can read, and reuse the storage of the others
      Knot next;
      while (knots_.size() > 1 && knots_[1].t + tau_ < t - roundoff(t))
      {
        next = std::move(knots_.front());
        knots_.pop_front();
      }
      next.t      = t;
      next.corner = restart;
      next.value.assign(value.begin(), value.end());
      next.slope.assign(slope.begin(), slope.end());
      knots_.push_back(std::move(next));

      // The error test sees a turn once a step has reached its flank
      while (!arrivals_.empty() && !arrivals_.front().jump && arrivals_.front().start <= t)
      {
        arrivals_.pop_front();
      }

      const size_t size = knots_.size();
      const Knot&  b    = knots_[size - 1];
      Knot&        a    = knots_[size - 2];
      const auto   same = [](RealT x, RealT y)
      {
        return std::abs(y - x) <= INITIAL_STATE_TOLERANCE<RealT> * std::max({ONE<RealT>, std::abs(x), std::abs(y)});
      };

      if (restart)
      {
        if (!std::ranges::equal(a.value, b.value, same))
        {
          arrivals_.push_back({t + tau_, true, t});
        }
        return;
      }

      if (a.corner)
      {
        // A restart gives no derivative of an algebraic input, so the first step sets the slope of its parabola
        for (size_t entry = 0; entry < a.value.size(); ++entry)
        {
          a.slope[entry] = TWO<RealT> * (b.value[entry] - a.value[entry]) / (t - a.t) - b.slope[entry];
        }
        return;
      }

      constexpr size_t TURN = 4; // Knots that a turn and its flanks span
      if (size < TURN || knots_[size - TURN].t + tau_ <= t + roundoff(t))
      {
        return;
      }
      const Knot& before = knots_[size - 3];
      for (size_t entry = 0; entry < a.value.size(); ++entry)
      {
        const RealT rise  = a.value[entry] - before.value[entry];
        const RealT fall  = a.value[entry] - b.value[entry];
        const bool  turns = (rise > ZERO<RealT> && fall >= ZERO<RealT>) || (rise < ZERO<RealT> && fall <= ZERO<RealT>);
        if (turns && !(same(a.value[entry], before.value[entry]) && same(a.value[entry], b.value[entry])))
        {
          arrivals_.push_back({a.t + tau_, false, knots_[size - TURN].t + tau_});
          return;
        }
      }
    }

    /**
     * @brief Output at time `t`, the sum of a known part and a weight times
     *        the input at `t`.
     *
     * @param[in] t Time of the residual.
     * @param[out] known Known part of the output.
     * @return The weight, zero unless the step to `t` is longer than the delay.
     *
     * @throws std::logic_error if `t - tau` is before the oldest knot.
     */
    template <typename real_type, typename index_type>
    typename Delay<real_type, index_type>::RealT Delay<real_type, index_type>::read(RealT t, std::span<RealT> known) const
    {
      const RealT eps = roundoff(t);
      if (t < tau_ - eps)
      {
        const auto shift = std::polar(ONE<RealT>, u_.omega * (t - tau_));
        for (size_t entry = 0; entry < known.size(); ++entry)
        {
          known[entry] = (u_.values[entry] * shift).real();
        }
        return ZERO<RealT>;
      }

      const Knot& last = knots_.back();
      if (t > last.t + tau_ + eps)
      {
        // The parabola of the last value and slope and of the trial value, or their line after a corner
        const RealT h      = t - last.t;
        const RealT r      = ONE<RealT> - tau_ / h;
        RealT       weight = r * r;
        if (last.corner)
        {
          weight = r;
        }
        for (size_t entry = 0; entry < known.size(); ++entry)
        {
          known[entry] = (ONE<RealT> - weight) * last.value[entry] + h * (r - weight) * last.slope[entry];
        }
        return weight;
      }

      // Modes of equal delay can differ by roundoff, so an arrival is before its jump until it is applied
      const bool after = t <= right_ + eps;
      const auto next  = std::ranges::partition_point(knots_, [&](const Knot& knot)
                                                     {
                                                       const RealT arrival = knot.t + tau_;
                                                       return arrival < t - eps || (after && arrival <= t + eps); });

      auto knot = next;
      if (after && next != knots_.begin())
      {
        --knot;
      }
      if (knot != knots_.end() && std::abs(knot->t + tau_ - t) <= eps)
      {
        std::ranges::copy(knot->value, known.begin());
        return ZERO<RealT>;
      }
      if (next == knots_.begin() || next == knots_.end())
      {
        throw std::logic_error("Delay: time before the oldest knot");
      }
      interpolate(*std::prev(next), *next, t, known);
      return ZERO<RealT>;
    }

    /**
     * @brief Output between the arrivals of two knots.
     *
     * @param[in] a,b Consecutive knots.
     * @param[in] t Time of the output.
     * @param[out] known Output.
     */
    template <typename real_type, typename index_type>
    void Delay<real_type, index_type>::interpolate(const Knot& a, const Knot& b, RealT t, std::span<RealT> known) const
    {
      const RealT h = b.t - a.t;
      const RealT r = std::clamp((t - tau_ - a.t) / h, ZERO<RealT>, ONE<RealT>);
      for (size_t entry = 0; entry < known.size(); ++entry)
      {
        const RealT x  = a.value[entry];
        const RealT d  = b.value[entry] - x;
        const RealT pa = h * a.slope[entry];
        const RealT pb = h * b.slope[entry];
        if (h <= tau_)
        {
          known[entry] = x + r * (pa + r * (THREE<RealT> * d - TWO<RealT> * pa - pb + r * (pa + pb - TWO<RealT> * d)));
        }
        else if (a.corner)
        {
          known[entry] = x + r * d;
        }
        else
        {
          // The parabola that the step to `b` solved
          known[entry] = x + r * (pa + r * (d - pa));
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
