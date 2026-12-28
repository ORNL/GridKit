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
      initialize({ZERO<RealT>, std::vector<Pair<RealT>>(size)});
    }

    /// Difference below which two times are equal
    template <typename real_type, typename index_type>
    typename Delay<real_type, index_type>::RealT Delay<real_type, index_type>::roundoff(RealT t)
    {
      constexpr RealT ULPS = 100.0;
      return ULPS * std::numeric_limits<RealT>::epsilon() * std::abs(t);
    }

    /**
     * @brief Set the change of the input that counts as a jump or a turn.
     *
     * @param[in] relative Tolerance relative to the input.
     * @param[in] absolute Tolerance in the units of the input.
     */
    template <typename real_type, typename index_type>
    void Delay<real_type, index_type>::setTolerance(RealT relative, RealT absolute)
    {
      relative_ = relative;
      absolute_ = absolute;
    }

    /// Whether two values of the input differ by no more than the tolerance
    template <typename real_type, typename index_type>
    bool Delay<real_type, index_type>::same(RealT x, RealT y) const
    {
      return std::abs(y - x) <= absolute_ + relative_ * std::max(std::abs(x), std::abs(y));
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

      const RealT c     = std::cos(u.omega * tau_);
      const RealT s     = std::sin(u.omega * tau_);
      Knot&       first = knots_.front();
      auto        y     = u;
      for (auto& [re, im] : y.values)
      {
        first.value.push_back(re);
        const RealT rotated = c * re + s * im;
        im                  = c * im - s * re;
        re                  = rotated;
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
     * @param[in] value Input.
     *
     * @throws std::logic_error if `t` does not follow the last step.
     */
    template <typename real_type, typename index_type>
    void Delay<real_type, index_type>::accept(RealT t, bool restart, std::span<const RealT> value)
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
      next.t = t;
      next.value.assign(value.begin(), value.end());
      knots_.push_back(std::move(next));

      // The error test sees a turn once a step has reached its flank
      while (!arrivals_.empty() && !arrivals_.front().jump && arrivals_.front().start <= t)
      {
        arrivals_.pop_front();
      }

      const size_t size = knots_.size();
      const Knot&  b    = knots_[size - 1];
      const Knot&  a    = knots_[size - 2];

      if (restart)
      {
        if (!std::ranges::equal(a.value, b.value, [this](RealT x, RealT y)
                                { return same(x, y); }))
        {
          arrivals_.push_back({t + tau_, true, t});
        }
        return;
      }

      constexpr size_t TURN = 4; // Knots that a turn and its flanks span
      if (size < TURN || knots_[size - TURN].t + tau_ <= t + roundoff(t))
      {
        return;
      }
      const Knot& before = knots_[size - 3];
      if (before.t == a.t)
      {
        // A restart at `a`, whose jump has its own arrival
        return;
      }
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

    /// Whether the delayed input depends on this trial step.
    template <typename real_type, typename index_type>
    bool Delay<real_type, index_type>::implicit(RealT t) const
    {
      return t > knots_.back().t + tau_ + roundoff(t);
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
        const RealT c = std::cos(u_.omega * (t - tau_));
        const RealT s = std::sin(u_.omega * (t - tau_));
        for (size_t entry = 0; entry < known.size(); ++entry)
        {
          known[entry] = c * u_.values[entry][0] - s * u_.values[entry][1];
        }
        return ZERO<RealT>;
      }

      const Knot& last = knots_.back();
      if (implicit(t))
      {
        // Between the last value and the trial value
        const RealT h               = t - last.t;
        const auto [before, weight] = weights(h - tau_, h);
        for (size_t entry = 0; entry < known.size(); ++entry)
        {
          known[entry] = before * last.value[entry];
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
      const Knot& a              = *std::prev(next);
      const Knot& b              = *next;
      const auto [before, later] = weights(t - tau_ - a.t, b.t - a.t);
      for (size_t entry = 0; entry < known.size(); ++entry)
      {
        known[entry] = before * a.value[entry] + later * b.value[entry];
      }
      return ZERO<RealT>;
    }

    /**
     * @brief Weights of two values of the input for its value between them.
     *
     * They are exact for the sinusoid that the delay starts from. A polynomial
     * through more values or slopes amplifies some sinusoids, which then grow
     * in a line without losses.
     *
     * @param[in] x Time after the first value.
     * @param[in] h Time between the values.
     * @return The weights of the first and of the second value.
     */
    template <typename real_type, typename index_type>
    std::pair<real_type, real_type> Delay<real_type, index_type>::weights(RealT x, RealT h) const
    {
      constexpr RealT LONGEST_ANGLE = 0.5; // The weights of longer steps are those of a line

      x                 = std::clamp(x, ZERO<RealT>, h);
      const RealT angle = u_.omega * h;
      if (angle > ZERO<RealT> && angle < LONGEST_ANGLE)
      {
        const RealT sine = std::sin(angle);
        return {std::sin(u_.omega * (h - x)) / sine, std::sin(u_.omega * x) / sine};
      }
      return {ONE<RealT> - x / h, x / h};
    }
  } // namespace EMT
} // namespace GridKit
